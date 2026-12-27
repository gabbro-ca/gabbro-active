/* fbtomo's inversion: regularized Gauss-Newton in ln slowness, each step by LSQR.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: implements a published method, see docs/specs/first-arrival-tomography-v1.md
 * Algorithm: Paige and Saunders (1982), LSQR; Huber (1964), weights by iterative reweighting.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "fbtomo.h"

#define LSQR_IT  300
#define LSQR_TOL 1e-4
#define STEP_MAX 0.5            /* the largest change of ln slowness in a step */

int fbt_problem_init(fbt_problem *q, const fbt_grid *g, const fbt_picks *p, double hratio)
{
    int ncell = g->nz * g->nx, c, u;

    memset(q, 0, sizeof *q);
    q->g    = g;
    q->p    = p;
    q->cell = malloc((size_t)ncell * sizeof *q->cell);
    q->unk  = malloc((size_t)ncell * sizeof *q->unk);
    q->pa   = malloc(2 * (size_t)ncell * sizeof *q->pa);
    q->pb   = malloc(2 * (size_t)ncell * sizeof *q->pb);
    q->pw   = malloc(2 * (size_t)ncell * sizeof *q->pw);
    if (!q->cell || !q->unk || !q->pa || !q->pb || !q->pw) return -1;
    for (c = 0; c < ncell; c++) {
        q->unk[c] = -1;
        if (!g->ground[c]) continue;
        q->unk[c]       = q->nu;
        q->cell[q->nu++] = c;
    }
    for (u = 0; u < q->nu; u++) {
        int iz;

        c  = q->cell[u];
        iz = c % g->nz;
        if (iz + 1 < g->nz && g->ground[c + 1]) {
            q->pa[q->npair] = u;
            q->pb[q->npair] = q->unk[c + 1];
            q->pw[q->npair++] = 1.0;
        }
        if (c + g->nz < ncell && g->ground[c + g->nz]) {
            q->pa[q->npair] = u;
            q->pb[q->npair] = q->unk[c + g->nz];
            q->pw[q->npair++] = hratio;
        }
    }
    return 0;
}

void fbt_problem_free(fbt_problem *q)
{
    free(q->cell);
    free(q->unk);
    free(q->pa);
    free(q->pb);
    free(q->pw);
}

int fbt_fit_init(fbt_fit *f, const fbt_problem *q)
{
    memset(f, 0, sizeof *f);
    f->m    = malloc((size_t)q->nu * sizeof *f->m);
    f->tp   = malloc((size_t)q->p->n * sizeof *f->tp);
    f->hits = calloc((size_t)q->g->nz * (size_t)q->g->nx, sizeof *f->hits);
    return f->m && f->tp && f->hits ? 0 : -1;
}

void fbt_fit_free(fbt_fit *f)
{
    free(f->m);
    free(f->tp);
    free(f->hits);
}

/* the slowness of every cell from the unknowns */
static void slowness_of(const fbt_problem *q, const double *m, double *s)
{
    int c, ncell = q->g->nz * q->g->nx;

    for (c = 0; c < ncell; c++) s[c] = q->unk[c] < 0 ? 0.0 : exp(m[q->unk[c]]);
}

/* the data term of Huber's loss, twice rho of r / sigma */
static double loss(const fbt_problem *q, const double *tp)
{
    double s = 0.0, c = q->huber;
    int    i;

    for (i = 0; i < q->p->n; i++) {
        double u = fabs(q->p->t[i] - tp[i]) / q->sigma;

        s += u <= c ? u * u : 2.0 * c * u - c * c;
    }
    return s;
}

static double rough2(const fbt_problem *q, const double *m, const double *m0)
{
    double s = 0.0;
    int    k;

    for (k = 0; k < q->npair; k++) {
        double d = q->pw[k] * ((m[q->pb[k]] - m0[q->pb[k]]) - (m[q->pa[k]] - m0[q->pa[k]]));

        s += d * d;
    }
    return s;
}

static double objective(const fbt_problem *q, const double *tp, const double *m, const double *m0, double lambda)
{
    double s = 0.0;
    int    u;

    for (u = 0; u < q->nu; u++) s += (m[u] - m0[u]) * (m[u] - m0[u]);
    return loss(q, tp) + lambda * lambda * rough2(q, m, m0) + q->mu * q->mu * s;
}

/* the system of one step: rows of the picks, the differences, the damping */
typedef struct {
    const fbt_problem *q;
    const fbt_rays    *r;
    const double      *w;       /* per pick */
    double             lambda, mu;
} system_;

static void apply(const system_ *a, const double *x, double *y)
{
    const fbt_problem *q = a->q;
    int                i, k, n = q->p->n;
    int64_t            e;

    for (i = 0; i < n; i++) {
        double s = 0.0;

        for (e = a->r->start[i]; e < a->r->end[i]; e++) s += a->r->val[e] * x[q->unk[a->r->col[e]]];
        y[i] += a->w[i] * s;
    }
    for (k = 0; k < q->npair; k++) y[n + k] += a->lambda * q->pw[k] * (x[q->pb[k]] - x[q->pa[k]]);
    for (k = 0; k < q->nu; k++) y[n + q->npair + k] += a->mu * x[k];
}

static void apply_t(const system_ *a, const double *y, double *x)
{
    const fbt_problem *q = a->q;
    int                i, k, n = q->p->n;
    int64_t            e;

    for (i = 0; i < n; i++) {
        double s = a->w[i] * y[i];

        for (e = a->r->start[i]; e < a->r->end[i]; e++) x[q->unk[a->r->col[e]]] += a->r->val[e] * s;
    }
    for (k = 0; k < q->npair; k++) {
        double s = a->lambda * q->pw[k] * y[n + k];

        x[q->pb[k]] += s;
        x[q->pa[k]] -= s;
    }
    for (k = 0; k < q->nu; k++) x[k] += a->mu * y[n + q->npair + k];
}

static double norm(const double *v, int n)
{
    double s = 0.0;
    int    i;

    for (i = 0; i < n; i++) s += v[i] * v[i];
    return sqrt(s);
}

static void scale(double *v, int n, double c)
{
    int i;

    for (i = 0; i < n; i++) v[i] *= c;
}

/* min ||A x - b||; u holds b on entry and is overwritten */
static int lsqr(const system_ *a, double *u, int nrow, double *x, int ncol)
{
    double *v = calloc((size_t)ncol, sizeof *v), *w = malloc((size_t)ncol * sizeof *w);
    double  alpha, beta, phibar, rhobar, anorm = 0.0;
    int     i, it;

    if (!v || !w) {
        free(v);
        free(w);
        return -1;
    }
    memset(x, 0, (size_t)ncol * sizeof *x);
    beta = norm(u, nrow);
    if (beta > 0.0) {
        scale(u, nrow, 1.0 / beta);
        apply_t(a, u, v);
    }
    alpha = norm(v, ncol);
    if (alpha > 0.0) scale(v, ncol, 1.0 / alpha);
    memcpy(w, v, (size_t)ncol * sizeof *w);
    phibar = beta;
    rhobar = alpha;
    for (it = 0; it < LSQR_IT && alpha > 0.0 && beta > 0.0; it++) {
        double rho, c, s, theta, phi;

        scale(u, nrow, -alpha);
        apply(a, v, u);
        beta = norm(u, nrow);
        if (beta > 0.0) scale(u, nrow, 1.0 / beta);
        anorm = sqrt(anorm * anorm + alpha * alpha + beta * beta);
        scale(v, ncol, -beta);
        apply_t(a, u, v);
        alpha = norm(v, ncol);
        if (alpha > 0.0) scale(v, ncol, 1.0 / alpha);
        rho    = sqrt(rhobar * rhobar + beta * beta);
        c      = rhobar / rho;
        s      = beta / rho;
        theta  = s * alpha;
        rhobar = -c * alpha;
        phi    = c * phibar;
        phibar = s * phibar;
        for (i = 0; i < ncol; i++) {
            x[i] += (phi / rho) * w[i];
            w[i]  = v[i] - (theta / rho) * w[i];
        }
        if (alpha * fabs(c) <= LSQR_TOL * anorm) break;
    }
    free(v);
    free(w);
    return 0;
}

double fbt_lambda_unit(const fbt_problem *q, const double *m0)
{
    double  *s = malloc((size_t)q->g->nz * (size_t)q->g->nx * sizeof *s);
    double  *tp = malloc((size_t)q->p->n * sizeof *tp);
    fbt_rays r;
    double   a = 0.0, d = 0.0, out = -1.0;
    int64_t  e;
    int      k, bad;

    memset(&r, 0, sizeof r);
    if (s && tp) {
        slowness_of(q, m0, s);
        if (fbt_forward(q->g, s, q->p, tp, &r, &bad) == 0) {
            for (e = 0; e < r.nnz; e++) a += r.val[e] * r.val[e] / (q->sigma * q->sigma);
            for (k = 0; k < q->npair; k++) d += 2.0 * q->pw[k] * q->pw[k];
            out = d > 0.0 ? sqrt(a / d) : 1.0;
        }
    }
    fbt_rays_free(&r);
    free(s);
    free(tp);
    return out;
}

int fbt_invert(const fbt_problem *q, const double *m0, double lambda, fbt_fit *f)
{
    int      n = q->p->n, nu = q->nu, ncell = q->g->nz * q->g->nx, nrow = n + q->npair + nu;
    double   lo = -log(q->vmax), hi = -log(q->vmin), obj;
    double  *s = malloc((size_t)ncell * sizeof *s), *w = malloc((size_t)n * sizeof *w);
    double  *b = malloc((size_t)nrow * sizeof *b), *dm = malloc((size_t)nu * sizeof *dm);
    double  *mt = malloc((size_t)nu * sizeof *mt), *tt = malloc((size_t)n * sizeof *tt);
    fbt_rays rays, trial;
    int      it, i, k, u, bad, rc = -1;
    int64_t  e;

    memset(&rays, 0, sizeof rays);
    memset(&trial, 0, sizeof trial);
    f->lambda = lambda;
    f->iter   = 0;
    if (!s || !w || !b || !dm || !mt || !tt) goto done;
    slowness_of(q, f->m, s);
    if (fbt_forward(q->g, s, q->p, f->tp, &rays, &bad) != 0) goto done;
    obj = objective(q, f->tp, f->m, m0, lambda);
    for (it = 0; it < q->niter; it++) {
        system_ a;
        double  big = 0.0, step = 1.0, best = obj;
        int     half, took = 0;

        for (i = 0; i < n; i++) {
            double r = q->p->t[i] - f->tp[i], x = fabs(r) / q->sigma;

            w[i] = sqrt(x > q->huber ? q->huber / x : 1.0) / q->sigma;
            b[i] = w[i] * r;
        }
        for (k = 0; k < q->npair; k++)
            b[n + k] = -lambda * q->pw[k] *
                       ((f->m[q->pb[k]] - m0[q->pb[k]]) - (f->m[q->pa[k]] - m0[q->pa[k]]));
        for (u = 0; u < nu; u++) b[n + q->npair + u] = -q->mu * (f->m[u] - m0[u]);
        a.q      = q;
        a.r      = &rays;
        a.w      = w;
        a.lambda = lambda;
        a.mu     = q->mu;
        if (lsqr(&a, b, nrow, dm, nu) != 0) goto done;
        for (u = 0; u < nu; u++)
            if (fabs(dm[u]) > big) big = fabs(dm[u]);
        if (big > STEP_MAX) step = STEP_MAX / big;
        for (half = 0; half < 5; half++, step *= 0.5) {
            double v;

            for (u = 0; u < nu; u++) {
                double x = f->m[u] + step * dm[u];

                mt[u] = x < lo ? lo : x > hi ? hi : x;
            }
            slowness_of(q, mt, s);
            if (fbt_forward(q->g, s, q->p, tt, &trial, &bad) != 0) goto done;
            v = objective(q, tt, mt, m0, lambda);
            if (v < obj) {
                best = v;
                took = 1;
                break;
            }
        }
        if (!took) break;
        memcpy(f->m, mt, (size_t)nu * sizeof *mt);
        memcpy(f->tp, tt, (size_t)n * sizeof *tt);
        {
            fbt_rays keep = rays;

            rays  = trial;
            trial = keep;
        }
        f->iter = it + 1;
        if (obj - best < 1e-3 * obj) {
            obj = best;
            break;
        }
        obj = best;
    }
    memset(f->hits, 0, (size_t)ncell * sizeof *f->hits);
    for (i = 0; i < n; i++)
        for (e = rays.start[i]; e < rays.end[i]; e++) f->hits[rays.col[e]]++;
    {
        double rr = 0.0;

        for (i = 0; i < n; i++) rr += (q->p->t[i] - f->tp[i]) * (q->p->t[i] - f->tp[i]);
        f->rms    = sqrt(rr / n);
        f->chi2   = rr / n / (q->sigma * q->sigma);
        f->misfit = sqrt(loss(q, f->tp));
        f->rough  = sqrt(rough2(q, f->m, m0));
    }
    rc = 0;
done:
    fbt_rays_free(&rays);
    fbt_rays_free(&trial);
    free(s);
    free(w);
    free(b);
    free(dm);
    free(mt);
    free(tt);
    return rc;
}
