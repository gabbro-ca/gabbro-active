/* the inversion of first-arrival tomography: the inversion grid and its map to the solver's grid, the start model, the objective and its minimization.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: regularized first-arrival tomography after Zelt and Barton
 *     (1998), Journal of Geophysical Research 103(B4):7187-7210,
 *     doi:10.1029/97JB03536, the smoothing relaxed from strong to weak;
 *     CGLS on the augmented system after the core's raytomo, the solver
 *     after Paige and Saunders (1982), ACM Transactions on Mathematical
 *     Software 8(1):43-71, doi:10.1145/355984.355989; the weights of
 *     outlying picks after Huber (1964), Annals of Mathematical
 *     Statistics 35:73-101; rays widened to their Fresnel volumes after
 *     Schuster and Quintus-Bosz (1993), Geophysics 58(9):1314-1323,
 *     doi:10.1190/1.1443514, and Watanabe, Matsuoka and Ashida (1999),
 *     SEG Technical Program Expanded Abstracts 1999, 1402-1405,
 *     doi:10.1190/1.1820777; the gradient by the adjoint state of the
 *     march after Leung and Qian (2006), Communications in
 *     Mathematical Sciences 4(1):249-266, doi:10.4310/CMS.2006.v4.n1.a10,
 *     and Taillandier, Noble, Chauris and Calandra (2009), Geophysics
 *     74(6):WCB1-WCB10, doi:10.1190/1.3250266, minimized by a
 *     quasi-Newton method of limited memory, the two-loop recursion of
 *     Nocedal (1980), Mathematics of Computation 35(151):773-782,
 *     doi:10.1090/S0025-5718-1980-0572855-7, and Liu and Nocedal
 *     (1989), Mathematical Programming 45(1-3):503-528,
 *     doi:10.1007/BF01589116, with the line search of sufficient
 *     decrease of Armijo (1966), Pacific Journal of Mathematics
 *     16(1):1-3, doi:10.2140/pjm.1966.16.1; the start's top layer
 *     taken as shown by the criterion of Schwarz (1978), The Annals
 *     of Statistics 6(2):461-464, doi:10.1214/aos/1176344136; the
 *     weight at the L-curve's corner after Hansen (1992), SIAM
 *     Review 34(4):561-580, doi:10.1137/1034115, its rule and the
 *     fill of the refractor's nodes ported from this repository's
 *     earlier fbtomo, PR #17.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "inv.h"
#include "../fbtime/fa_paths.h"
#include "../fbtime/fa_picks.h"

#define FI_CGITER 200     /* CGLS's iterations at most */
#define FI_CGTOL  1e-6    /* CGLS's relative residual */
#define FI_NSCAN  24      /* the values of g the start's fit scans */
#define FI_MB     1048576 /* [bytes] a MB of the memory estimate (sect. 6) */
#define FI_PI     3.14159265358979323846

/* ---- the map ---------------------------------------------------------- */

/* the coarse nodes fine node (iz, ix) takes a share of, and their
 * bilinear weights, those above zero: 1, 2 or 4 of them. */
static int shares(const fi_map *m, int64_t iz, int64_t ix, int64_t c[4], double w[4])
{
    int64_t jz = iz / m->ncell, jx = ix / m->ncell, base = jx * m->ncz + jz;
    double  fz = (double)(iz % m->ncell) / (double)m->ncell;
    double  fx = (double)(ix % m->ncell) / (double)m->ncell;
    int     k  = 0;

    c[k]   = base;
    w[k++] = (1.0 - fz) * (1.0 - fx);
    if (fz > 0.0) {
        c[k]   = base + 1;
        w[k++] = fz * (1.0 - fx);
    }
    if (fx > 0.0) {
        c[k]   = base + m->ncz;
        w[k++] = (1.0 - fz) * fx;
        if (fz > 0.0) {
            c[k]   = base + m->ncz + 1;
            w[k++] = fz * fx;
        }
    }
    return k;
}

int fi_map_make(const fa_grid *fine, const unsigned char *gnd, const fa_surf *sf, int64_t ncell,
                fi_map *m, gb_error *e)
{
    int64_t nz, nx, ix, iz, ng = 0;

    memset(m, 0, sizeof *m);
    if (fine == NULL || fine->nz < 2 || fine->nx < 2 || fine->nz > INT64_MAX / fine->nx ||
        !(fine->dz > 0.0) || !(fine->dx > 0.0) || !isfinite(fine->dz) || !isfinite(fine->dx) ||
        !isfinite(fine->oz) || !isfinite(fine->ox))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    if (ncell < 1)
        return gb_error_set(e, GB_E_USAGE, "the inversion grid's ncell is 1 or more, not %lld",
                            (long long)ncell);
    nz        = fine->nz;
    nx        = fine->nx;
    m->fine   = *fine;
    m->ncell  = ncell;
    m->ncz    = (nz - 1 + ncell - 1) / ncell + 1;
    m->ncx    = (nx - 1 + ncell - 1) / ncell + 1;
    m->active = calloc((size_t)(m->ncz * m->ncx), 1);
    m->gnd    = malloc((size_t)(nz * nx));
    m->zs     = malloc((size_t)nx * sizeof *m->zs);
    m->px     = malloc((size_t)(sf->np > 0 ? sf->np : 1) * sizeof *m->px);
    m->pe     = malloc((size_t)(sf->np > 0 ? sf->np : 1) * sizeof *m->pe);
    if (m->active == NULL || m->gnd == NULL || m->zs == NULL || m->px == NULL || m->pe == NULL) {
        fi_map_free(m);
        return gb_error_set(e, GB_E_NOMEM, "out of memory making the inversion grid");
    }
    memcpy(m->gnd, gnd, (size_t)(nz * nx));
    memcpy(m->zs, sf->zs, (size_t)nx * sizeof *m->zs);
    if (sf->np > 0) {
        memcpy(m->px, sf->px, (size_t)sf->np * sizeof *m->px);
        memcpy(m->pe, sf->pe, (size_t)sf->np * sizeof *m->pe);
    }
    m->surf.zs = m->zs;
    m->surf.px = sf->np > 0 ? m->px : NULL;
    m->surf.pe = sf->np > 0 ? m->pe : NULL;
    m->surf.np = sf->np;
    for (ix = 0; ix < nx; ix++)
        for (iz = 0; iz < nz; iz++) {
            int64_t c[4];
            double  w[4];
            int     k, q;

            if (!gnd[ix * nz + iz]) continue;
            ng++;
            k = shares(m, iz, ix, c, w);
            for (q = 0; q < k; q++) m->active[c[q]] = 1;
        }
    if (ng == 0) {
        fi_map_free(m);
        return gb_error_set(e, GB_E_FORMAT, "the grid has no ground");
    }
    return 0;
}

void fi_map_free(fi_map *m)
{
    if (m == NULL) return;
    free(m->active);
    free(m->gnd);
    free(m->zs);
    free(m->px);
    free(m->pe);
    m->active = NULL;
    m->gnd    = NULL;
    m->zs     = NULL;
    m->px     = NULL;
    m->pe     = NULL;
    memset(&m->surf, 0, sizeof m->surf);
}

void fi_to_fine(const fi_map *m, const double *sc, double *sf)
{
    int64_t nz = m->fine.nz, nx = m->fine.nx, ix;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (ix = 0; ix < nx; ix++) {
        int64_t iz;

        for (iz = 0; iz < nz; iz++) {
            int64_t c[4];
            double  w[4], s = 0.0;
            int     k = shares(m, iz, ix, c, w), q;

            for (q = 0; q < k; q++) s += w[q] * sc[c[q]];
            sf[ix * nz + iz] = s;
        }
    }
}

void fi_to_coarse(const fi_map *m, const double *gf, double *gc)
{
    int64_t nz = m->fine.nz, nx = m->fine.nx, ix, iz;

    memset(gc, 0, (size_t)(m->ncz * m->ncx) * sizeof *gc);
    for (ix = 0; ix < nx; ix++)
        for (iz = 0; iz < nz; iz++) {
            int64_t c[4];
            double  w[4], g = gf[ix * nz + iz];
            int     k, q;

            if (g == 0.0) continue;
            k = shares(m, iz, ix, c, w);
            for (q = 0; q < k; q++) gc[c[q]] += w[q] * g;
        }
}

/* ---- the start's gradient ---------------------------------------------- */

/* t(d) = (2 / g) asinh(g d / 2 v0) with q = g^2, and its partials by
 * v0 and q. with b = d / 2 v0 and a = g b, dt/dv0 = -d / (v0^2
 * sqrt(1 + a^2)) and dt/dq = b^3 (a / sqrt(1 + a^2) - asinh a) / a^3,
 * whose series near a = 0, where both forms lose digits, is
 * b^3 (-1/3 + 3 a^2 / 10); dt/dq is not 0 at g = 0, where dt/dg is. */
static void grad_time(double d, double v0, double q, double *f, double *fv, double *fq)
{
    double b  = 0.5 * d / v0, g = sqrt(q), a = g * b, a2 = a * a, r = sqrt(1.0 + a2);

    *fv = -d / (v0 * v0 * r);
    if (a < 1e-3) {
        *f  = 2.0 * b * (1.0 - a2 / 6.0 + 3.0 * a2 * a2 / 40.0);
        *fq = b * b * b * (-1.0 / 3.0 + 0.3 * a2);
    } else {
        double as = asinh(a);

        *f  = 2.0 * as / g;
        *fq = b * b * b * (a / r - as) / (a2 * a);
    }
}

/* the sum of squared residuals at (v0, q) */
static double fit_cost(const double *d, const double *t, int64_t n, double v0, double q)
{
    double  s = 0.0, f, fv, fq;
    int64_t k;

    for (k = 0; k < n; k++) {
        grad_time(d[k], v0, q, &f, &fv, &fq);
        s += (f - t[k]) * (f - t[k]);
    }
    return s;
}

static double held(double v, double lo, double hi)
{
    return v < lo ? lo : v > hi ? hi : v;
}

/* the best v0 at a fixed q: Gauss-Newton in v0 from v, each step
 * halved until the cost falls, v0 held to [vmin, vmax]. */
static double best_v0(const double *d, const double *t, int64_t n, double q, double v,
                      double vmin, double vmax, double *cost)
{
    double  c = fit_cost(d, t, n, v, q);
    int     it, h;

    for (it = 0; it < 40; it++) {
        double  jj = 0.0, jr = 0.0, f, fv, fq, step, vn = v, cn = c;
        int64_t k;

        for (k = 0; k < n; k++) {
            grad_time(d[k], v, q, &f, &fv, &fq);
            jj += fv * fv;
            jr += fv * (f - t[k]);
        }
        if (!(jj > 0.0)) break;
        step = -jr / jj;
        for (h = 0; h < 40; h++, step *= 0.5) {
            vn = held(v + step, vmin, vmax);
            cn = fit_cost(d, t, n, vn, q);
            if (cn < c) break;
        }
        if (!(cn < c)) break;
        if (fabs(vn - v) <= 1e-14 * v) {
            v = vn;
            c = cn;
            break;
        }
        v = vn;
        c = cn;
    }
    *cost = c;
    return v;
}

int fi_start_gradient(const double *d, const double *t, int64_t n, double vmin, double vmax,
                      double *v0, double *g, gb_error *e)
{
    double  sdt = 0.0, sdd = 0.0, dmax = 0.0, vlin, v, q, c, mu = 1e-3, qs;
    int64_t k;
    int     it;

    if (n < 2)
        return gb_error_set(e, GB_E_USAGE, "the start's fit needs two picks or more, not %lld",
                            (long long)n);
    if (!(vmin > 0.0) || !(vmax >= vmin) || !isfinite(vmax))
        return gb_error_set(e, GB_E_USAGE, "the start's bounds are 0 < vmin <= vmax, not %g "
                            "and %g", vmin, vmax);
    for (k = 0; k < n; k++) {
        if (!isfinite(d[k]) || !isfinite(t[k]) || !(d[k] > 0.0))
            return gb_error_set(e, GB_E_RANGE, "the start's fit takes distances above zero and "
                                "finite times, not d = %g m and t = %g s", d[k], t[k]);
        sdt += d[k] * t[k];
        sdd += d[k] * d[k];
        if (d[k] > dmax) dmax = d[k];
    }

    /* the straight line through the origin, then a scan of g from a =
     * g dmax / 2 v0 of 0.01 to 10, the best v0 for each */
    vlin = sdt > 0.0 ? held(sdd / sdt, vmin, vmax) : vmax;
    v    = best_v0(d, t, n, 0.0, vlin, vmin, vmax, &c);
    q    = 0.0;
    for (k = 0; k < FI_NSCAN; k++) {
        double a  = pow(10.0, -2.0 + 3.0 * (double)k / (double)(FI_NSCAN - 1));
        double gk = 2.0 * vlin * a / dmax, ck;
        double vk = best_v0(d, t, n, gk * gk, vlin, vmin, vmax, &ck);

        if (ck < c) {
            c = ck;
            v = vk;
            q = gk * gk;
        }
    }

    /* Levenberg-Marquardt in (v0, q), a bound held where the step
     * would cross it, until no step lowers the cost or a step is below
     * 1e-13 of its value */
    for (it = 0; it < 500; it++) {
        double a11 = 0.0, a12 = 0.0, a22 = 0.0, g1 = 0.0, g2 = 0.0, vn = v, qn = q, cn = c;
        int    ok = 0, tries;

        for (k = 0; k < n; k++) {
            double f, fv, fq, r;

            grad_time(d[k], v, q, &f, &fv, &fq);
            r    = f - t[k];
            a11 += fv * fv;
            a12 += fv * fq;
            a22 += fq * fq;
            g1  += fv * r;
            g2  += fq * r;
        }
        for (tries = 0; tries < 60; tries++, mu *= 4.0) {
            int    fv_ = !((v <= vmin && g1 > 0.0) || (v >= vmax && g1 < 0.0));
            int    fq_ = !(q <= 0.0 && g2 > 0.0);
            double b11 = a11 * (1.0 + mu), b22 = a22 * (1.0 + mu), dv = 0.0, dq = 0.0, det;

            if (fv_ && fq_) {
                det = b11 * b22 - a12 * a12;
                if (!(det > 0.0)) continue;
                dv = (-g1 * b22 + g2 * a12) / det;
                dq = (-g2 * b11 + g1 * a12) / det;
            } else if (fv_ && b11 > 0.0) {
                dv = -g1 / b11;
            } else if (fq_ && b22 > 0.0) {
                dq = -g2 / b22;
            } else {
                break;
            }
            vn = held(v + dv, vmin, vmax);
            qn = q + dq > 0.0 ? q + dq : 0.0;
            cn = fit_cost(d, t, n, vn, qn);
            if (cn < c) {
                ok = 1;
                mu = mu / 3.0 > 1e-12 ? mu / 3.0 : 1e-12;
                break;
            }
        }
        if (!ok) break;
        qs = v / dmax;
        if (fabs(vn - v) <= 1e-13 * v && fabs(qn - q) <= 1e-13 * (q + qs * qs)) {
            v = vn;
            q = qn;
            break;
        }
        v = vn;
        q = qn;
        c = cn;
    }
    *v0 = v;
    *g  = sqrt(q);
    return 0;
}

/* ---- the start's surface speed from the direct waves -------------------- */

typedef struct {
    double  d, t;
    int64_t k;
} dpick;

static int by_distance(const void *pa, const void *pb)
{
    const dpick *a = pa, *b = pb;

    if (a->d != b->d) return a->d < b->d ? -1 : 1;
    return a->k < b->k ? -1 : a->k > b->k;
}

/* the picks sorted by distance, then index; NULL for no memory */
static dpick *sorted_picks(const double *d, const double *t, int64_t n)
{
    dpick  *s = malloc((size_t)n * sizeof *s);
    int64_t k;

    if (s == NULL) return NULL;
    for (k = 0; k < n; k++) {
        s[k].d = d[k];
        s[k].t = t[k];
        s[k].k = k;
    }
    qsort(s, (size_t)n, sizeof *s, by_distance);
    return s;
}

int fi_direct_lines(const double *d, const double *t, int64_t n, double vmin, double vmax,
                    fi_direct *dl, gb_error *e)
{
    dpick   *s;
    double  *ad, *at, *add, *att, *adt, sdd = 0.0, sdt = 0.0, stt = 0.0, tmax = 0.0;
    double   best = HUGE_VAL;
    int64_t *gend, ng = 0, k, j;

    memset(dl, 0, sizeof *dl);
    for (k = 0; k < n; k++) {
        if (!isfinite(d[k]) || !isfinite(t[k]) || !(d[k] > 0.0))
            return gb_error_set(e, GB_E_RANGE, "the two-line fit takes distances above zero and "
                                "finite times, not d = %g m and t = %g s", d[k], t[k]);
        if (t[k] > tmax) tmax = t[k];
    }
    if (n < 6) return 0;
    s    = sorted_picks(d, t, n);
    gend = malloc((size_t)n * sizeof *gend);
    ad   = malloc((size_t)(5 * n) * sizeof *ad);
    if (s == NULL || gend == NULL || ad == NULL) {
        free(s);
        free(gend);
        free(ad);
        return gb_error_set(e, GB_E_NOMEM, "out of memory in the start's two-line fit");
    }

    /* the groups of one distance, each's end; then, from the last pick
     * back, the picks above each group's end: their means of d and t,
     * and their centered sums of squares and products, updated pick by
     * pick */
    for (k = 0; k < n; k++)
        if (k == n - 1 || s[k + 1].d != s[k].d) gend[ng++] = k + 1;
    at  = ad + ng;
    add = at + ng;
    att = add + ng;
    adt = att + ng;
    {
        double  m = 0.0, md = 0.0, mt = 0.0, mdd = 0.0, mtt = 0.0, mdt = 0.0;
        int64_t gk = ng - 1;

        for (k = n - 1; k >= 0; k--) {
            double rd, rt;

            while (gk >= 0 && gend[gk] == k + 1) {
                ad[gk]  = md;
                at[gk]  = mt;
                add[gk] = mdd;
                att[gk] = mtt;
                adt[gk] = mdt;
                gk--;
            }
            m   += 1.0;
            rd   = s[k].d - md;
            rt   = s[k].t - mt;
            md  += rd / m;
            mt  += rt / m;
            mdd += rd * (s[k].d - md);
            mtt += rt * (s[k].t - mt);
            mdt += rd * (s[k].t - mt);
        }
    }

    /* each break after group j, 3 groups or more on each side, the
     * distances below it spanning FI_SPAN of their largest: the line
     * through the origin below, the line above, in break order */
    for (j = 0, k = 0; j < ng; j++) {
        double p1, p2, ti, ssr, dlo;

        for (; k < gend[j]; k++) {
            sdd += s[k].d * s[k].d;
            sdt += s[k].d * s[k].t;
            stt += s[k].t * s[k].t;
        }
        if (j < 2 || ng - 1 - j < 3) continue;
        dlo = s[gend[j] - 1].d;
        if (!(dlo - s[0].d >= FI_SPAN * dlo)) continue;
        p1  = sdt / sdd;
        p2  = adt[j] / add[j];
        ti  = at[j] - p2 * ad[j];
        ssr = (stt - sdt * p1) + (att[j] - adt[j] * p2);
        if (!(p1 > 0.0) || !(p2 > 0.0) || !(p2 < p1) || !(ti > FI_DTI * tmax) || !(ssr < best))
            continue;
        best      = ssr;
        dl->found = 1;
        dl->nseg  = gend[j];
        dl->xc    = s[gend[j] - 1].d;
        dl->ti    = ti;
        dl->v1    = 1.0 / p1;
        dl->v2    = 1.0 / p2;
        dl->ssr   = ssr;
    }
    free(s);
    free(gend);
    free(ad);

    /* a distinct top layer: the two lines fit every pick better than
     * one gradient by more than their two more parameters explain
     * (Schwarz, 1978), each fit's residuals summed pick by pick */
    if (!dl->found) return 0;
    if (fi_start_gradient(d, t, n, vmin, vmax, &dl->v0j, &dl->gj, e) != 0) return -1;
    dl->ssr = 0.0;
    for (k = 0; k < n; k++) {
        double r = d[k] <= dl->xc ? t[k] - d[k] / dl->v1 : t[k] - dl->ti - d[k] / dl->v2;

        dl->ssr += r * r;
    }
    dl->ssrj  = fit_cost(d, t, n, dl->v0j, dl->gj * dl->gj);
    dl->stat  = dl->ssr > 0.0 ? (double)n * log(dl->ssrj / dl->ssr)
                              : dl->ssrj > 0.0 ? HUGE_VAL : 0.0;
    dl->thr   = 2.0 * log((double)n);
    dl->layer = dl->stat > dl->thr;
    return 0;
}

int fi_direct_nest(const double *d, const double *t, int64_t n, double vmin, double vmax,
                   fi_direct *dl, gb_error *e)
{
    double   *sd, *st, *xo;
    int64_t   k, j;
    fi_direct lv;

    if (fi_direct_lines(d, t, n, vmin, vmax, dl, e) != 0) return -1;
    if (!dl->found || !dl->layer) return 0;

    /* the fit again on the segment, the picks at or below x_c in their
     * order, while it shows a layer: each level its own n, joint fit,
     * largest time and threshold, the segment kept in place */
    sd = malloc((size_t)(2 * dl->nseg) * sizeof *sd);
    if (sd == NULL) return gb_error_set(e, GB_E_NOMEM, "out of memory in the start's fit");
    st = sd + dl->nseg;
    for (k = 0, j = 0; k < n; k++) {
        if (!(d[k] <= dl->xc)) continue;
        sd[j]   = d[k];
        st[j++] = t[k];
    }
    dl->nbrk = 1;
    for (;;) {
        if (fi_direct_lines(sd, st, dl->nseg, vmin, vmax, &lv, e) != 0) {
            free(sd);
            return -1;
        }
        if (!lv.found || !lv.layer) break;
        xo = realloc(dl->xo, (size_t)dl->nbrk * sizeof *xo);
        if (xo == NULL) {
            free(sd);
            return gb_error_set(e, GB_E_NOMEM, "out of memory in the start's fit");
        }
        xo[dl->nbrk - 1] = dl->xc;
        for (k = 0, j = 0; k < dl->nseg; k++) {
            if (!(sd[k] <= lv.xc)) continue;
            sd[j]   = sd[k];
            st[j++] = st[k];
        }
        dl->xo   = xo;
        dl->nbrk++;
        dl->nseg = j;
        dl->xc   = lv.xc;
        dl->ti   = lv.ti;
        dl->v1   = lv.v1;
        dl->v2   = lv.v2;
        dl->ssr  = lv.ssr;
        dl->ssrj = lv.ssrj;
        dl->stat = lv.stat;
        dl->thr  = lv.thr;
    }
    free(sd);
    return 0;
}

int fi_start_direct(const double *d, const double *t, int64_t n, double vmin, double vmax,
                    int direct, double *v0, double *g, fi_direct *dl, gb_error *e)
{
    double  *sd, *st, v, gs;
    int64_t  k, j;

    if (fi_direct_nest(d, t, n, vmin, vmax, dl, e) != 0) return -1;
    if (!dl->found) return fi_start_gradient(d, t, n, vmin, vmax, v0, g, e);
    *v0 = dl->v0j;
    *g  = dl->gj;
    if (!direct || !dl->layer) return 0;

    /* the segment, the picks at or below x_c in their order */
    sd = malloc((size_t)(2 * dl->nseg) * sizeof *sd);
    if (sd == NULL) return gb_error_set(e, GB_E_NOMEM, "out of memory in the start's fit");
    st = sd + dl->nseg;
    for (k = 0, j = 0; k < n; k++) {
        if (!(d[k] <= dl->xc)) continue;
        sd[j]   = d[k];
        st[j++] = t[k];
    }
    if (fi_start_gradient(sd, st, dl->nseg, vmin, vmax, &v, &gs, e) != 0) {
        free(sd);
        return -1;
    }
    free(sd);
    dl->v0s = v;
    dl->gs  = gs;
    *v0     = v;
    *g      = gs;
    return 0;
}

int fi_start_pair(const fi_direct *dl, double reach, double *v0, double *g, double *v0b,
                  double *gb, double *zx, int *seg)
{
    /* the one slower at the surface first, of lesser g on a tie */
    *seg = !(dl->v0j < dl->v0s || (dl->v0j == dl->v0s && dl->gj < dl->gs));
    *v0  = *seg ? dl->v0s : dl->v0j;
    *g   = *seg ? dl->gs : dl->gj;
    *v0b = *seg ? dl->v0j : dl->v0s;
    *gb  = *seg ? dl->gj : dl->gs;
    *zx  = *g > *gb ? (*v0b - *v0) / (*g - *gb) : HUGE_VAL;
    return *zx > 0.0 && *zx < reach ? 2 : 1;
}

/* ---- the inversion ------------------------------------------------------ */

/* a pick's row on the active coarse nodes, columns ascending */
typedef struct {
    int64_t  n, cap;
    int32_t *col;
    double  *val;
} crow;

/* a thread's arrays: its marcher, or with the paths their work, and
 * field, the ray's fine row, and the dense sums that put the row on
 * the coarse nodes */
typedef struct {
    fa_work       *w;
    fa_pwork      *pw;
    double        *t;
    fa_row         row;
    double        *acc;
    unsigned char *mark;
    int64_t       *touch;
} fi_thr;

/* the augmented system's operator: the picks' rows scaled by wk, the
 * first differences between active neighbours along x and z scaled by
 * cx and cz, and the damping by ce, on the na active nodes. the rows'
 * columns are kept as a column list too (cbeg, cpick, cval), so that
 * A^T y is a sum per node in pick order, the same at any thread count.
 * xl[j] is the x pair whose second node is j, xr[j] the one whose first
 * is j, -1 for none; zu and zd so along z. */
typedef struct {
    int64_t       np, na, nxp, nzp;
    const crow   *rows;
    const double *wk;
    int64_t      *cbeg, *cpick;
    double       *cval;
    int64_t      *xa, *xb, *za, *zb;
    int64_t      *xl, *xr, *zu, *zd;
    double        cx, cz, ce;
} fi_op;

static int64_t op_rows(const fi_op *op)
{
    return op->np + op->nxp + op->nzp + (op->ce > 0.0 ? op->na : 0);
}

static void op_apply(const fi_op *op, const double *x, double *y)
{
    int64_t k, off = op->np;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (k = 0; k < op->np; k++) {
        const crow *r = &op->rows[k];
        double      s = 0.0;
        int64_t     q;

        for (q = 0; q < r->n; q++) s += r->val[q] * x[r->col[q]];
        y[k] = op->wk[k] * s;
    }
    for (k = 0; k < op->nxp; k++) y[off + k] = op->cx * (x[op->xb[k]] - x[op->xa[k]]);
    off += op->nxp;
    for (k = 0; k < op->nzp; k++) y[off + k] = op->cz * (x[op->zb[k]] - x[op->za[k]]);
    off += op->nzp;
    if (op->ce > 0.0)
        for (k = 0; k < op->na; k++) y[off + k] = op->ce * x[k];
}

static void op_adjoint(const fi_op *op, const double *y, double *x)
{
    const double *yx = y + op->np, *yz = yx + op->nxp, *ye = yz + op->nzp;
    int64_t       j;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (j = 0; j < op->na; j++) {
        double  s = 0.0;
        int64_t q;

        for (q = op->cbeg[j]; q < op->cbeg[j + 1]; q++)
            s += op->cval[q] * op->wk[op->cpick[q]] * y[op->cpick[q]];
        if (op->xl[j] >= 0) s += op->cx * yx[op->xl[j]];
        if (op->xr[j] >= 0) s -= op->cx * yx[op->xr[j]];
        if (op->zu[j] >= 0) s += op->cz * yz[op->zu[j]];
        if (op->zd[j] >= 0) s -= op->cz * yz[op->zd[j]];
        if (op->ce > 0.0) s += op->ce * ye[j];
        x[j] = s;
    }
}

static double dot(const double *a, const double *b, int64_t n)
{
    double  s = 0.0;
    int64_t k;

    for (k = 0; k < n; k++) s += a[k] * b[k];
    return s;
}

/* CGLS for min |A x - b|, x from zero, the core's raytomo's in C: it
 * stops when |A^T r| has fallen by FI_CGTOL or |r| has, or after
 * FI_CGITER iterations. w holds 2 ny + 2 na doubles of scratch. */
static void cgls(const fi_op *op, const double *b, double *x, double *w)
{
    int64_t ny = op_rows(op), na = op->na, k;
    double *r  = w, *q = r + ny, *s = q + ny, *p = s + na;
    double  gamma, gamma0, bnorm;
    int     it;

    memset(x, 0, (size_t)na * sizeof *x);
    memcpy(r, b, (size_t)ny * sizeof *r);
    op_adjoint(op, r, s);
    memcpy(p, s, (size_t)na * sizeof *p);
    gamma  = dot(s, s, na);
    gamma0 = gamma;
    bnorm  = sqrt(dot(b, b, ny));
    if (bnorm == 0.0 || gamma == 0.0) return;
    for (it = 1; it <= FI_CGITER; it++) {
        double qq, alpha, gnew;

        op_apply(op, p, q);
        qq = dot(q, q, ny);
        if (qq == 0.0) break;
        alpha = gamma / qq;
        for (k = 0; k < na; k++) x[k] += alpha * p[k];
        for (k = 0; k < ny; k++) r[k] -= alpha * q[k];
        op_adjoint(op, r, s);
        gnew = dot(s, s, na);
        if (gnew <= FI_CGTOL * FI_CGTOL * gamma0 || sqrt(dot(r, r, ny)) <= FI_CGTOL * bnorm) break;
        for (k = 0; k < na; k++) p[k] = s[k] + (gnew / gamma) * p[k];
        gamma = gnew;
    }
}

static int by_index(const void *pa, const void *pb)
{
    int64_t a = *(const int64_t *)pa;
    int64_t b = *(const int64_t *)pb;

    return (a > b) - (a < b);
}

/* a ray's fine row put on the coarse nodes, G_c = G_f P, into cr:
 * each fine share spread by the bilinear weights of its node, summed
 * in the row's order, the columns ascending. */
static int fold_row(const fi_map *m, const int64_t *aidx, const fa_row *fr, fi_thr *th,
                    crow *cr)
{
    int64_t nz = m->fine.nz, nt = 0, k;

    for (k = 0; k < fr->n; k++) {
        int64_t c[4], i = fr->node[k];
        double  w[4];
        int     nc = shares(m, i % nz, i / nz, c, w), q;

        for (q = 0; q < nc; q++) {
            if (!th->mark[c[q]]) {
                th->mark[c[q]]  = 1;
                th->touch[nt++] = c[q];
            }
            th->acc[c[q]] += fr->w[k] * w[q];
        }
    }
    if (nt > 1) qsort(th->touch, (size_t)nt, sizeof *th->touch, by_index);
    if (nt > cr->cap) {
        int32_t *pc = realloc(cr->col, (size_t)nt * sizeof *pc);
        double  *pv;

        if (pc == NULL) return -1;
        cr->col = pc;
        pv      = realloc(cr->val, (size_t)nt * sizeof *pv);
        if (pv == NULL) return -1;
        cr->val = pv;
        cr->cap = nt;
    }
    cr->n = 0;
    for (k = 0; k < nt; k++) {
        int64_t c = th->touch[k];

        if (aidx[c] >= 0) {
            cr->col[cr->n] = (int32_t)aidx[c];
            cr->val[cr->n] = th->acc[c];
            cr->n++;
        }
        th->acc[c]  = 0.0;
        th->mark[c] = 0;
    }
    return 0;
}

/* the receivers of the Fresnel rows (sect. 6): nrs distinct receiver
 * stations, numbered in the order of their first pick, kr each pick's,
 * ks each source's when it lies on one (else -1), rrow a pick at each;
 * fld the fields of a chunk of kchunk of them */
typedef struct {
    int64_t  nrs, kchunk;
    int64_t *kr, *ks, *rrow;
    double  *fld;
} fi_fres;

/* a forward with the rows widened to their Fresnel volumes: for each
 * chunk of receivers, their fields marched in parallel, then the
 * sources in parallel, each with its picks whose receiver is in the
 * chunk: the source's field (the chunk's, when it lies on one of its
 * receivers, else marched), each pick's time, its ray, its row widened
 * (fa_fresnel_row) and put on the coarse nodes. each pick's time and
 * row are kept by the pick and computed from the same fields whatever
 * the chunk, so the bytes depend on neither the threads nor the chunks;
 * the first receiver, then the first source, that fails in the first
 * chunk that holds one is named. */
static int fresnel_pass(const fi_map *m, const fi_opts *o, const fi_picks *p, const double *sf,
                        const int64_t *beg, const int64_t *list, const int64_t *aidx,
                        const fi_fres *fr, fi_thr *th, int nthr, double *tcal, crow *rows,
                        unsigned char *rfail, gb_error *e)
{
    const fa_grid *g = &m->fine;
    size_t         n = (size_t)(g->nz * g->nx);
    int64_t        c0;

    for (c0 = 0; c0 < fr->nrs; c0 += fr->kchunk) {
        int64_t  c1 = c0 + fr->kchunk < fr->nrs ? c0 + fr->kchunk : fr->nrs, q, k;
        int64_t  bad = -1;
        gb_error ebad;

        gb_error_clear(&ebad);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nthr)
#endif
        for (q = c0; q < c1; q++) {
            gb_error es;
            int64_t  pk  = fr->rrow[q];
            int      tid = 0;

#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            gb_error_clear(&es);
            if (fa_march(g, sf, m->gnd, &m->surf, p->rx[pk], p->rz[pk], o->order, FI_R0, th[tid].w,
                         fr->fld + (size_t)(q - c0) * n, &es) != 0) {
#ifdef _OPENMP
#pragma omp critical
#endif
                {
                    if (bad < 0 || q < bad) {
                        bad  = q;
                        ebad = es;
                    }
                }
            }
        }
        if (bad >= 0)
            return gb_error_set(e, ebad.code, "the receiver of row %lld: %s",
                                (long long)(p->row[fr->rrow[bad]] + 1), gb_error_msg(&ebad));

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nthr)
#endif
        for (k = 0; k < p->nsrc; k++) {
            gb_error      es;
            fi_thr       *me;
            const double *ts;
            int64_t       j, kk = list[beg[k]];
            int           tid = 0, fail = 0, any = 0;

#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            me = &th[tid];
            gb_error_clear(&es);
            for (j = beg[k]; j < beg[k + 1] && !any; j++)
                any = fr->kr[list[j]] >= c0 && fr->kr[list[j]] < c1;
            if (!any) continue;
            if (fr->ks[k] >= c0 && fr->ks[k] < c1) {
                ts = fr->fld + (size_t)(fr->ks[k] - c0) * n;
            } else {
                ts   = me->t;
                fail = fa_march(g, sf, m->gnd, &m->surf, p->sx[kk], p->sz[kk], o->order, FI_R0, me->w,
                                me->t, &es) != 0;
            }
            for (j = beg[k]; !fail && j < beg[k + 1]; j++) {
                int64_t pk = list[j], rq = fr->kr[pk];

                if (rq < c0 || rq >= c1) continue;
                tcal[pk] = fa_sample(g, ts, p->rx[pk], p->rz[pk]);
                if (fa_ray(g, ts, m->gnd, &m->surf, p->rx[pk], p->rz[pk], p->sx[pk], p->sz[pk], FI_R0,
                           &me->row, &es) != 0 ||
                    fa_fresnel_row(g, ts, fr->fld + (size_t)(rq - c0) * n, m->gnd, p->sx[pk],
                                   p->sz[pk], p->rx[pk], p->rz[pk], tcal[pk], o->fresnel,
                                   me->row.len, &me->row, &es) != 0 ||
                    fold_row(m, aidx, &me->row, me, &rows[pk]) != 0) {
                    if (es.code == GB_OK)
                        gb_error_set(&es, GB_E_NOMEM, "out of memory tracing a ray");
                    fail = 1;
                    break;
                }
                rfail[pk] = (unsigned char)me->row.failed;
            }
            if (fail) {
#ifdef _OPENMP
#pragma omp critical
#endif
                {
                    if (bad < 0 || k < bad) {
                        bad  = k;
                        ebad = es;
                    }
                }
            }
        }
        if (bad >= 0)
            return gb_error_set(e, ebad.code, "the source of row %lld: %s",
                                (long long)(p->row[list[beg[bad]]] + 1), gb_error_msg(&ebad));
    }
    return 0;
}

/* ---- the adjoint method (sect. 7) ----------------------------------------- */

#define FI_QN_M   5       /* the quasi-Newton step's pairs kept */
#define FI_ARMIJO 1e-4    /* the line search's sufficient decrease */
#define FI_TRIALS 10      /* the line search's trials at most, each half the last */

/* a thread's arrays for the adjoint method: its marcher and field, and
 * a source's gradient on the fine nodes and on the coarse ones */
typedef struct {
    fa_work *w;
    double  *t, *gf, *gc;
} fi_athr;

/* what an evaluation of J reads and writes: the map, the options, the
 * picks and their lists by source (lrx, lrz and the adjoint's weights
 * lwt by place in the list), each pick's Huber weight om, the active
 * nodes; sc every coarse node's slowness, sf the fine nodes', gsrc each
 * source's gradient on the active nodes, nsrc rows of na */
typedef struct {
    const fi_map   *m;
    const fi_opts  *o;
    const fi_picks *p;
    const int64_t  *anode, *beg, *list;
    int64_t         na;
    double         *sc, *sf, *lrx, *lrz, *lwt, *om, *gsrc;
    fi_athr        *th;
    int             nthr;
} fi_adj;

/* the data's part of J at the active values x, phi = 1/2 sum_k om_k
 * (r_k / sig_k)^2, and chi2: every source marched through P s in
 * parallel and its picks sampled into tcal; with gd not null its
 * gradient too, the adjoint of each source's march (fa_adjoint)
 * weighted om_k r_k / sig_k^2 into the thread's fine array, put on the
 * coarse nodes by P^T into the source's row of gsrc. the sums follow,
 * over the picks in pick order and over the sources in source order, so
 * the bytes are the same at any thread count. the first source that
 * fails is named, and no gradient in part leaves. */
static int adj_data(fi_adj *a, const double *x, double *tcal, double *phi, double *chi2,
                    double *gd, gb_error *e)
{
    const fa_grid  *g  = &a->m->fine;
    const fi_picks *p  = a->p;
    size_t          n  = (size_t)(g->nz * g->nx);
    int64_t         na = a->na, k, j, bad = -1;
    double          sw = 0.0, ss = 0.0;
    gb_error        ebad;

    for (j = 0; j < na; j++) a->sc[a->anode[j]] = x[j];
    fi_to_fine(a->m, a->sc, a->sf);
    gb_error_clear(&ebad);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(a->nthr)
#endif
    for (k = 0; k < p->nsrc; k++) {
        gb_error es;
        fi_athr *me;
        int64_t  q, kk = a->list[a->beg[k]];
        int      tid = 0, fail;

#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        me = &a->th[tid];
        gb_error_clear(&es);
        fail = fa_march(g, a->sf, a->m->gnd, &a->m->surf, p->sx[kk], p->sz[kk], a->o->order, FI_R0, me->w,
                        me->t, &es) != 0;
        for (q = a->beg[k]; !fail && q < a->beg[k + 1]; q++) {
            int64_t pk = a->list[q];

            tcal[pk]  = fa_sample(g, me->t, p->rx[pk], p->rz[pk]);
            a->lwt[q] = a->om[pk] * (tcal[pk] - p->t[pk]) / (p->sig[pk] * p->sig[pk]);
        }
        if (!fail && gd != NULL) {
            double *gs = a->gsrc + (size_t)k * (size_t)na;

            memset(me->gf, 0, n * sizeof *me->gf);
            fail = fa_adjoint(g, a->sf, a->m->gnd, me->t, me->w, a->beg[k + 1] - a->beg[k],
                              a->lrx + a->beg[k], a->lrz + a->beg[k], a->lwt + a->beg[k], me->gf,
                              &es) != 0;
            if (!fail) {
                fi_to_coarse(a->m, me->gf, me->gc);
                for (q = 0; q < na; q++) gs[q] = me->gc[a->anode[q]];
            }
        }
        if (fail) {
#ifdef _OPENMP
#pragma omp critical
#endif
            {
                if (bad < 0 || k < bad) {
                    bad  = k;
                    ebad = es;
                }
            }
        }
    }
    if (bad >= 0)
        return gb_error_set(e, ebad.code, "the source of row %lld: %s",
                            (long long)(p->row[a->list[a->beg[bad]]] + 1), gb_error_msg(&ebad));
    for (k = 0; k < p->n; k++) {
        double r = (tcal[k] - p->t[k]) / p->sig[k];

        sw += a->om[k] * r * r;
        ss += r * r;
    }
    *phi  = 0.5 * sw;
    *chi2 = ss / (double)p->n;
    if (gd != NULL) {
        memset(gd, 0, (size_t)na * sizeof *gd);
        for (k = 0; k < p->nsrc; k++) {
            const double *gs = a->gsrc + (size_t)k * (size_t)na;

            for (j = 0; j < na; j++) gd[j] += gs[j];
        }
    }
    return 0;
}

/* the roughness's and the damping's part of J at x, 1/2 |cx D_x x|^2
 * + 1/2 |cz D_z x|^2 + 1/2 |ce (x - x0)|^2, with its gradient added to
 * g, in the order of the pairs and of the nodes */
static double adj_reg(const fi_op *op, const double *x, const double *x0, double *g)
{
    double  sx = 0.0, sz = 0.0, se = 0.0;
    double  cx2 = op->cx * op->cx, cz2 = op->cz * op->cz, ce2 = op->ce * op->ce;
    int64_t k;

    for (k = 0; k < op->nxp; k++) {
        double d = x[op->xb[k]] - x[op->xa[k]];

        sx           += d * d;
        g[op->xb[k]] += cx2 * d;
        g[op->xa[k]] -= cx2 * d;
    }
    for (k = 0; k < op->nzp; k++) {
        double d = x[op->zb[k]] - x[op->za[k]];

        sz           += d * d;
        g[op->zb[k]] += cz2 * d;
        g[op->za[k]] -= cz2 * d;
    }
    if (op->ce > 0.0)
        for (k = 0; k < op->na; k++) {
            double d = x[k] - x0[k];

            se   += d * d;
            g[k] += ce2 * d;
        }
    return 0.5 * (cx2 * sx + cz2 * sz + ce2 * se);
}

/* the quasi-Newton direction d = -H g from the npair pairs (s, y) kept
 * in the ring of FI_QN_M rows from first, oldest first, by the two-loop
 * recursion, H's start the newest pair's s.y / y.y; d = -g with none.
 * a component that would push a value at a bound out of it is 0. */
static void qn_dir(const double *g, const double *x, const double *sv, const double *yv,
                   const double *rho, int npair, int first, int64_t na, double lo, double hi,
                   double *al, double *d)
{
    int64_t j;
    int     i;

    memcpy(d, g, (size_t)na * sizeof *d);
    for (i = npair - 1; i >= 0; i--) {
        const double *s = sv + (size_t)((first + i) % FI_QN_M) * (size_t)na;
        const double *y = yv + (size_t)((first + i) % FI_QN_M) * (size_t)na;

        al[i] = rho[(first + i) % FI_QN_M] * dot(s, d, na);
        for (j = 0; j < na; j++) d[j] -= al[i] * y[j];
    }
    if (npair > 0) {
        const double *s   = sv + (size_t)((first + npair - 1) % FI_QN_M) * (size_t)na;
        const double *y   = yv + (size_t)((first + npair - 1) % FI_QN_M) * (size_t)na;
        double        gam = dot(s, y, na) / dot(y, y, na);

        for (j = 0; j < na; j++) d[j] *= gam;
    }
    for (i = 0; i < npair; i++) {
        const double *s = sv + (size_t)((first + i) % FI_QN_M) * (size_t)na;
        const double *y = yv + (size_t)((first + i) % FI_QN_M) * (size_t)na;
        double        b = rho[(first + i) % FI_QN_M] * dot(y, d, na);

        for (j = 0; j < na; j++) d[j] += (al[i] - b) * s[j];
    }
    for (j = 0; j < na; j++) {
        d[j] = -d[j];
        if ((x[j] <= lo && d[j] < 0.0) || (x[j] >= hi && d[j] > 0.0)) d[j] = 0.0;
    }
}

/* sect. 7's minimization, on the active nodes anode of op's pairs, the
 * picks' lists by source beg and list (fi_invert's): see inv.h */
static int invert_adjoint(const fi_map *m, const fi_opts *o, const fi_picks *p,
                          const double *s0_coarse, const double *from_coarse, double *s_coarse,
                          fi_trace *tr, const int64_t *anode, fi_op *op, const int64_t *beg,
                          const int64_t *list, double sbar, int nthr, gb_error *e)
{
    const fa_grid *g  = &m->fine;
    int64_t        n  = g->nz * g->nx, nc = m->ncz * m->ncx, np = p->n, na = op->na, j, k;
    double         lo = 1.0 / o->vmax, hi = 1.0 / o->vmin, cn = sqrt((double)np / (double)na);
    double        *x = NULL, *x0 = NULL, *gr = NULL, *gd = NULL, *xt = NULL, *gt = NULL;
    double        *gdt = NULL, *dir = NULL, *sv = NULL, *yv = NULL, *tcal = NULL, *tcalt = NULL;
    double         rho[FI_QN_M], al[FI_QN_M], jcur = 0.0, phid = 0.0, chi2 = 0.0, lam;
    fi_adj         a;
    int            rc = 0, nupd = 0, have, want;

    memset(&a, 0, sizeof a);
    a.m    = m;
    a.o    = o;
    a.p    = p;
    a.anode = anode;
    a.beg  = beg;
    a.list = list;
    a.na   = na;
    a.nthr = nthr;
    a.sc   = malloc((size_t)nc * sizeof *a.sc);
    a.sf   = malloc((size_t)n * sizeof *a.sf);
    a.lrx  = malloc((size_t)np * sizeof *a.lrx);
    a.lrz  = malloc((size_t)np * sizeof *a.lrz);
    a.lwt  = malloc((size_t)np * sizeof *a.lwt);
    a.om   = malloc((size_t)np * sizeof *a.om);
    a.gsrc = malloc((size_t)p->nsrc * (size_t)na * sizeof *a.gsrc);
    a.th   = calloc((size_t)nthr, sizeof *a.th);
    x      = malloc((size_t)na * sizeof *x);
    x0     = malloc((size_t)na * sizeof *x0);
    gr     = malloc((size_t)na * sizeof *gr);
    gd     = malloc((size_t)na * sizeof *gd);
    xt     = malloc((size_t)na * sizeof *xt);
    gt     = malloc((size_t)na * sizeof *gt);
    gdt    = malloc((size_t)na * sizeof *gdt);
    dir    = malloc((size_t)na * sizeof *dir);
    sv     = malloc((size_t)FI_QN_M * (size_t)na * sizeof *sv);
    yv     = malloc((size_t)FI_QN_M * (size_t)na * sizeof *yv);
    tcal   = malloc((size_t)np * sizeof *tcal);
    tcalt  = malloc((size_t)np * sizeof *tcalt);
    if (!a.sc || !a.sf || !a.lrx || !a.lrz || !a.lwt || !a.om || !a.gsrc || !a.th || !x || !x0 ||
        !gr || !gd || !xt || !gt || !gdt || !dir || !sv || !yv || !tcal || !tcalt)
        goto nomem;
    for (k = 0; k < nthr; k++) {
        a.th[k].w  = fa_work_new(g);
        a.th[k].t  = malloc((size_t)n * sizeof *a.th[k].t);
        a.th[k].gf = malloc((size_t)n * sizeof *a.th[k].gf);
        a.th[k].gc = malloc((size_t)nc * sizeof *a.th[k].gc);
        if (!a.th[k].w || !a.th[k].t || !a.th[k].gf || !a.th[k].gc) goto nomem;
    }
    memcpy(a.sc, from_coarse, (size_t)nc * sizeof *a.sc);
    for (k = 0; k < np; k++) {
        a.lrx[k] = p->rx[list[k]];
        a.lrz[k] = p->rz[list[k]];
        a.om[k]  = 1.0;
    }
    for (j = 0; j < na; j++) {
        x[j]  = from_coarse[anode[j]];
        x0[j] = s0_coarse[anode[j]];
    }

    /* the start, with its gradient when the next use is at Huber's
     * weights of 1 */
    want = o->huber == 0.0 && (o->niter > 0 || tr->grad != NULL);
    if (adj_data(&a, x, tcal, &phid, &chi2, want ? gd : NULL, e) != 0) goto fail;
    tr->neval++;
    have        = want;
    tr->chi2[0] = chi2;
    tr->nit     = 0;

    /* the updates: each nsub steps at its lambda, from a memory of no
     * pair, Huber's weights those of its first model */
    while ((o->rung || chi2 > 1.0) && nupd < o->niter) {
        int npair = 0, first = 0, it, nst = 0;

        lam    = o->lam0 * pow(o->lamfac, -(double)nupd);
        lam    = lam > o->lammin ? lam : o->lammin;
        op->cx = lam * cn / sbar;
        op->cz = lam * o->hv * cn / sbar;
        op->ce = o->eps * cn / sbar;
        if (o->huber > 0.0) {
            for (k = 0; k < np; k++) {
                double ar = fabs(tcal[k] - p->t[k]);

                a.om[k] = ar > o->huber ? o->huber / ar : 1.0;
            }
            have = 0;
        }
        if (!have) {
            if (adj_data(&a, x, tcal, &phid, &chi2, gd, e) != 0) goto fail;
            tr->neval++;
            have = 1;
        }
        memcpy(gr, gd, (size_t)na * sizeof *gr);
        jcur = phid + adj_reg(op, x, x0, gr);

        for (it = 0; it < o->nsub; it++) {
            double  gp, rmax = 0.0, alpha, jt = 0.0, phit = 0.0, chit = 0.0, sy = 0.0, ss = 0.0;
            double  yy = 0.0, *sw;
            int64_t nclip = 0;
            int     lim = 0, ok = 0, trial;

            /* the direction, and with pairs that give none down J the
             * gradient's from a memory of none */
            qn_dir(gr, x, sv, yv, rho, npair, first, na, lo, hi, al, dir);
            gp = dot(gr, dir, na);
            if (!(gp < 0.0) && npair > 0) {
                npair = 0;
                first = 0;
                qn_dir(gr, x, sv, yv, rho, 0, 0, na, lo, hi, al, dir);
                gp = dot(gr, dir, na);
            }
            for (j = 0; j < na; j++) {
                double r = fabs(dir[j]) / x[j];

                rmax = r > rmax ? r : rmax;
            }

            /* the line search: from the step 1, or with no pair the step
             * whose largest change is maxdv of its node, held to maxdv;
             * halved until J falls by FI_ARMIJO of the fall g.dx predicts */
            if (gp < 0.0 && rmax > 0.0 && isfinite(rmax)) {
                alpha = npair > 0 ? 1.0 : o->maxdv / rmax;
                if (npair > 0 && rmax > o->maxdv) {
                    alpha = o->maxdv / rmax;
                    lim   = 1;
                }
                for (trial = 0; trial < FI_TRIALS && !ok; trial++) {
                    double gs = 0.0;

                    if (trial > 0) {
                        alpha *= 0.5;
                        tr->nhalf++;
                    }
                    nclip = 0;
                    for (j = 0; j < na; j++) {
                        double v = x[j] + alpha * dir[j];

                        if (v < lo) {
                            v = lo;
                            nclip++;
                        } else if (v > hi) {
                            v = hi;
                            nclip++;
                        }
                        xt[j] = v;
                    }
                    if (adj_data(&a, xt, tcalt, &phit, &chit, gdt, e) != 0) goto fail;
                    tr->neval++;
                    memcpy(gt, gdt, (size_t)na * sizeof *gt);
                    jt = phit + adj_reg(op, xt, x0, gt);
                    for (j = 0; j < na; j++) gs += gr[j] * (xt[j] - x[j]);
                    ok = jt < jcur && jt <= jcur + FI_ARMIJO * gs;
                }
            }
            if (!ok) {
                tr->stall   = 1;
                tr->stallup = nupd + 1;
                tr->stallit = it + 1;
                tr->chi2r   = chi2;
                break;
            }

            /* the pair (s, y) kept when its curvature is above zero */
            for (j = 0; j < na; j++) {
                double ds = xt[j] - x[j], dy = gt[j] - gr[j];

                sy += ds * dy;
                ss += ds * ds;
                yy += dy * dy;
            }
            if (sy > 1e-12 * sqrt(ss * yy) && isfinite(sy)) {
                int     slot = (first + npair) % FI_QN_M;
                double *ps   = sv + (size_t)slot * (size_t)na, *py = yv + (size_t)slot * (size_t)na;

                for (j = 0; j < na; j++) {
                    ps[j] = xt[j] - x[j];
                    py[j] = gt[j] - gr[j];
                }
                rho[slot] = 1.0 / sy;
                if (npair < FI_QN_M) npair++;
                else                 first = (first + 1) % FI_QN_M;
            }
            sw    = x;
            x     = xt;
            xt    = sw;
            sw    = gr;
            gr    = gt;
            gt    = sw;
            sw    = gd;
            gd    = gdt;
            gdt   = sw;
            sw    = tcal;
            tcal  = tcalt;
            tcalt = sw;
            jcur  = jt;
            phid  = phit;
            chi2  = chit;
            tr->nstep++;
            tr->nclip += nclip;
            tr->nlim  += lim;
            nst++;
            if (!o->rung && chi2 <= 1.0) break;
        }
        if (nst > 0) {
            nupd++;
            tr->chi2[nupd] = chi2;
            tr->nit        = nupd;
        }
        if (tr->stall) break;
    }

    /* the final model, its residuals, and for tests the gradient there
     * at the next update's lambda and the final residuals' weights */
    memcpy(s_coarse, from_coarse, (size_t)nc * sizeof *s_coarse);
    for (j = 0; j < na; j++) s_coarse[anode[j]] = x[j];
    if (tr->res != NULL)
        for (k = 0; k < np; k++) tr->res[k] = tcal[k] - p->t[k];
    if (tr->grad != NULL) {
        lam    = o->lam0 * pow(o->lamfac, -(double)nupd);
        lam    = lam > o->lammin ? lam : o->lammin;
        op->cx = lam * cn / sbar;
        op->cz = lam * o->hv * cn / sbar;
        op->ce = o->eps * cn / sbar;
        if (o->huber > 0.0) {
            for (k = 0; k < np; k++) {
                double ar = fabs(tcal[k] - p->t[k]);

                a.om[k] = ar > o->huber ? o->huber / ar : 1.0;
            }
            have = 0;
        }
        if (!have) {
            if (adj_data(&a, x, tcalt, &phid, &chi2, gd, e) != 0) goto fail;
            tr->neval++;
        }
        memcpy(gr, gd, (size_t)na * sizeof *gr);
        adj_reg(op, x, x0, gr);
        memset(tr->grad, 0, (size_t)nc * sizeof *tr->grad);
        for (j = 0; j < na; j++) tr->grad[anode[j]] = gr[j];
    }
    goto done;

nomem:
    gb_error_set(e, GB_E_NOMEM, "out of memory");
fail:
    rc = -1;
done:
    if (a.th != NULL)
        for (k = 0; k < nthr; k++) {
            fa_work_free(a.th[k].w);
            free(a.th[k].t);
            free(a.th[k].gf);
            free(a.th[k].gc);
        }
    free(a.th);
    free(a.sc);
    free(a.sf);
    free(a.lrx);
    free(a.lrz);
    free(a.lwt);
    free(a.om);
    free(a.gsrc);
    free(x);
    free(x0);
    free(gr);
    free(gd);
    free(xt);
    free(gt);
    free(gdt);
    free(dir);
    free(sv);
    free(yv);
    free(tcal);
    free(tcalt);
    return rc;
}

/* the roughness R of s on the active nodes (fi_trace's rough), cn
 * sqrt(N / M) and sbar the mean start slowness */
static double roughness(const fi_op *op, const int64_t *anode, const double *s, double cn,
                        double sbar, double hv)
{
    double  r = 0.0, d;
    int64_t k;

    for (k = 0; k < op->nxp; k++) {
        d  = s[anode[op->xb[k]]] - s[anode[op->xa[k]]];
        r += d * d;
    }
    for (k = 0; k < op->nzp; k++) {
        d  = hv * (s[anode[op->zb[k]]] - s[anode[op->za[k]]]);
        r += d * d;
    }
    return cn * sqrt(r) / sbar;
}

int fi_invert(const fi_map *m, const fi_opts *o, const fi_picks *p,
              const double *s0_coarse, double *s_coarse, fi_trace *tr, gb_error *e)
{
    return fi_invert_from(m, o, p, s0_coarse, s0_coarse, s_coarse, tr, e);
}

int fi_invert_from(const fi_map *m, const fi_opts *o, const fi_picks *p,
                   const double *s0_coarse, const double *from_coarse, double *s_coarse,
                   fi_trace *tr, gb_error *e)
{
    const fa_grid *g   = &m->fine;
    int64_t        n   = g->nz * g->nx, nc = m->ncz * m->ncx, np = p->n, nsrc = p->nsrc;
    int64_t        na  = 0, nxp = 0, nzp = 0, k, j, c, nnz_est = 0;
    int64_t       *aidx = NULL, *anode = NULL, *beg = NULL, *list = NULL, *fill = NULL;
    int64_t       *cpos = NULL;
    double        *sf = NULL, *tcal = NULL, *res = NULL, *wk = NULL, *bvec = NULL, *dx = NULL;
    double        *work = NULL, *sprev = NULL, *racc = NULL, sbar = 0.0, hc, mb, cacc = 0.0;
    int64_t        pclip = 0, plim = 0;
    unsigned char *rfail = NULL;
    crow          *rows = NULL;
    fi_thr        *th = NULL;
    fi_op          op;
    fi_fres        fr;
    fa_edgetab     et;
    double         mbt = 0.0;
    int            nthr = 1, nupd = 0, pending = 0, halves = 0, rc = 0, fres;
    int            paths = o->solver == FI_PATHS;

    memset(&op, 0, sizeof op);
    memset(&fr, 0, sizeof fr);
    fa_edgetab_init(&et);
    tr->nit     = 0;
    tr->nclip   = 0;
    tr->nfail   = 0;
    tr->nlim    = 0;
    tr->nhalf   = 0;
    tr->stall   = 0;
    tr->chi2r   = 0.0;
    tr->mb      = 0.0;
    tr->mbfld   = 0.0;
    tr->nrs     = 0;
    tr->nchunk  = 0;
    tr->kchunk  = 0;
    tr->nswitch = -1;
    tr->chi2sw  = 0.0;
    tr->nstep   = 0;
    tr->neval   = 0;
    tr->stallup = 0;
    tr->stallit = 0;
    tr->nedge   = 0;
    tr->sect    = 0;
    tr->rough   = 0.0;
    if (o->method != FI_RAYS && o->method != FI_ADJOINT)
        return gb_error_set(e, GB_E_USAGE, "method %d is not built; the rays (FI_RAYS) and the "
                            "adjoint (FI_ADJOINT) are", o->method);
    if (o->method == FI_ADJOINT && (o->nsub < 1 || o->fresnel != 0.0))
        return gb_error_set(e, GB_E_USAGE, "the adjoint method takes nsub 1 or more and no "
                            "fresnel, not nsub %d and fresnel %g", o->nsub, o->fresnel);
    if (!(o->fresnel >= 0.0) || !isfinite(o->fresnel))
        return gb_error_set(e, GB_E_USAGE, "fresnel is 0, the thin rays, or a frequency above "
                            "zero in Hz, not %g", o->fresnel);
    if (o->solver != FI_MARCH && o->solver != FI_PATHS)
        return gb_error_set(e, GB_E_USAGE, "solver %d is not built; the march (FI_MARCH) and the "
                            "paths (FI_PATHS) are", o->solver);
    if (paths && (o->method != FI_RAYS || o->fresnel != 0.0 || o->star < 1 ||
                  o->star > FA_STAR_MAX))
        return gb_error_set(e, GB_E_USAGE, "the paths take method rays, no fresnel and a star of "
                            "1 to %d, not method %d, fresnel %g and star %d", FA_STAR_MAX,
                            o->method, o->fresnel, o->star);
    fres = o->fresnel > 0.0;
    if (o->niter < 0 || (o->order != 1 && o->order != 2) || !(o->vmin > 0.0) ||
        !(o->vmax > o->vmin) || !isfinite(o->vmax) || !(o->maxdv > 0.0) || !isfinite(o->maxdv) ||
        !(o->lam0 >= 0.0) || !isfinite(o->lam0) || !(o->lamfac >= 1.0) || !isfinite(o->lamfac) ||
        !(o->lammin >= 0.0) || !isfinite(o->lammin) || !(o->hv >= 0.0) || !isfinite(o->hv) ||
        !(o->eps >= 0.0) || !isfinite(o->eps) || !(o->huber >= 0.0) || !isfinite(o->huber) ||
        !(o->mem_mb > 0.0))
        return gb_error_set(e, GB_E_USAGE, "the options are out of range: niter 0 or more, order "
                            "1 or 2, 0 < vmin < vmax, maxdv above 0, lamfac 1 or more, lam0, "
                            "lammin, hv, eps and huber 0 or more, mem above 0");
    if (np < 1 || nsrc < 1)
        return gb_error_set(e, GB_E_USAGE, "no pick to invert");
    for (k = 0; k < np; k++)
        if (p->src[k] < 0 || p->src[k] >= nsrc || !isfinite(p->t[k]) || !(p->sig[k] > 0.0) ||
            !isfinite(p->sig[k]))
            return gb_error_set(e, GB_E_RANGE, "pick %lld has a source number out of range, a "
                                "time not finite or an uncertainty not above zero",
                                (long long)k);

    /* the active coarse nodes, numbered in index order, and the mean
     * start slowness over them */
    aidx  = malloc((size_t)nc * sizeof *aidx);
    anode = malloc((size_t)nc * sizeof *anode);
    if (aidx == NULL || anode == NULL) goto nomem;
    for (c = 0; c < nc; c++) {
        aidx[c] = -1;
        if (!m->active[c]) continue;
        if (!(s0_coarse[c] > 0.0) || !isfinite(s0_coarse[c])) {
            rc = gb_error_set(e, GB_E_RANGE, "the start's slowness at coarse node %lld is %g, not "
                              "finite and above zero", (long long)c, s0_coarse[c]);
            goto done;
        }
        if (!(from_coarse[c] > 0.0) || !isfinite(from_coarse[c])) {
            rc = gb_error_set(e, GB_E_RANGE, "the slowness to start from at coarse node %lld is "
                              "%g, not finite and above zero", (long long)c, from_coarse[c]);
            goto done;
        }
        aidx[c]     = na;
        anode[na++] = c;
        sbar       += s0_coarse[c];
    }
    if (na == 0) {
        rc = gb_error_set(e, GB_E_FORMAT, "the inversion grid has no active node");
        goto done;
    }
    if (na > INT32_MAX) {
        rc = gb_error_set(e, GB_E_RANGE, "%lld active coarse nodes are more than %d",
                          (long long)na, INT32_MAX);
        goto done;
    }
    sbar /= (double)na;

    /* the memory the run holds, estimated before anything large is
     * allocated: a ray's row on coarse nodes is taken as 4 (1.5 d / hc
     * + 2) values, d the straight distance and hc the coarse spacing,
     * each kept twice (rows and columns) at 12 bytes */
#ifdef _OPENMP
    nthr = omp_get_max_threads();
#endif
    if (nthr > nsrc) nthr = (int)nsrc;
    if (nthr < 1) nthr = 1;
    hc = (double)m->ncell * (g->dz > g->dx ? g->dz : g->dx);
    if (o->fresnel > 0.0) {
        /* the receivers numbered in the order of their first pick, and
         * after them the sources, so a source on a receiver's station
         * takes its number; then each row taken as the coarse nodes of
         * its volume at the start's mean slowness, an ellipse of axis
         * d (1 + 1 / (2 f d sbar)) a coarse cell wider each way, no
         * fewer than a thin ray's and no more than the active nodes */
        int64_t  nu = np + nsrc;
        double  *ux = malloc((size_t)nu * sizeof *ux), *uz = malloc((size_t)nu * sizeof *uz);
        int64_t *uid = malloc((size_t)nu * sizeof *uid);

        fr.kr   = malloc((size_t)np * sizeof *fr.kr);
        fr.ks   = malloc((size_t)nsrc * sizeof *fr.ks);
        fr.rrow = malloc((size_t)np * sizeof *fr.rrow);
        if (ux == NULL || uz == NULL || uid == NULL || fr.kr == NULL || fr.ks == NULL ||
            fr.rrow == NULL) {
            free(ux);
            free(uz);
            free(uid);
            goto nomem;
        }
        for (k = 0; k < np; k++) {
            ux[k] = p->rx[k];
            uz[k] = p->rz[k];
        }
        for (k = np - 1; k >= 0; k--) {
            ux[np + p->src[k]] = p->sx[k];
            uz[np + p->src[k]] = p->sz[k];
        }
        if (fa_sources(ux, uz, nu, uid) < 0) {
            free(ux);
            free(uz);
            free(uid);
            goto nomem;
        }
        for (k = 0; k < np; k++) {
            fr.kr[k] = uid[k];
            if (fr.kr[k] == fr.nrs) fr.rrow[fr.nrs++] = k;
        }
        for (k = 0; k < nsrc; k++) fr.ks[k] = uid[np + k] < fr.nrs ? uid[np + k] : -1;
        free(ux);
        free(uz);
        free(uid);
        for (k = 0; k < np; k++) {
            double d  = hypot(p->rx[k] - p->sx[k], p->rz[k] - p->sz[k]);
            double tt = d * sbar, thin = 4.0 * (1.5 * d / hc + 2.0), v = thin;

            if (tt > 0.0) {
                double a = 0.5 * d * (1.0 + 0.5 / (o->fresnel * tt));
                double b = sqrt(a * a - 0.25 * d * d);

                v = FI_PI * (a + hc) * (b + hc) / (hc * hc);
            }
            v        = v < thin ? thin : v > (double)na ? (double)na : v;
            nnz_est += (int64_t)v;
        }
    } else {
        for (k = 0; k < np; k++)
            nnz_est += (int64_t)(4.0 * (1.5 * hypot(p->rx[k] - p->sx[k], p->rz[k] - p->sz[k]) / hc +
                                        2.0));
    }
    mb = ((double)nthr * ((double)n * 41.0 + (double)g->nx * 8.0 + (double)nc * 17.0) +
          (double)n * 9.0 + (double)nc * 24.0 + (double)np * 64.0 + (double)nnz_est * 28.0 +
          (double)na * 120.0) / 1048576.0;
    if (paths) {
        /* with the paths each thread's work is theirs in place of the
         * marcher's 25 bytes a node, and the edge table of the pass's
         * model, kept from pass to pass, is shared (sect. 10) */
        int64_t pb = fa_paths_bytes(g, o->star), wb = fa_pwork_bytes(g, o->star);

        if (pb < 0 || wb < 0) {
            rc = gb_error_set(e, GB_E_RANGE, "a grid of %lld nodes is too large for the paths' "
                              "edges", (long long)n);
            tr->sect = 10;
            goto done;
        }
        mbt = (double)(pb - wb) / FI_MB;
        mb += mbt + (double)nthr * ((double)wb - 25.0 * (double)n) / FI_MB;
    }
    if (o->fresnel > 0.0) {
        /* the rows' shares counted above, 28 bytes each; with the
         * receivers' tables and each thread's widened row on the fine
         * nodes; the fields of as many receivers as fit, held a chunk
         * at a time when not all do */
        double mrest = mb + ((double)nthr * (double)n * 16.0 + (double)np * 16.0 +
                             (double)nsrc * 32.0 + (double)np * 24.0) / FI_MB;
        double mf1   = (double)n * 8.0 / FI_MB;

        tr->nrs   = fr.nrs;
        tr->mbfld = (double)fr.nrs * mf1;
        tr->mb    = mrest + tr->mbfld;
        if (mrest + mf1 > o->mem_mb) {
            rc = gb_error_set(e, GB_E_NOMEM, "the run needs about %.0f MB, more than mem=%g, even "
                              "with the receivers' fields one at a time: %.0f MB of it the picks' "
                              "rows on their Fresnel volumes at %g Hz", mrest + mf1, o->mem_mb,
                              (double)nnz_est * 28.0 / FI_MB, o->fresnel);
            tr->sect = 6;
            goto done;
        }
        if (tr->mb <= o->mem_mb) {
            fr.kchunk = fr.nrs;
        } else {
            int64_t kmax = (int64_t)floor((o->mem_mb - mrest) / mf1), nch;

            kmax      = kmax < 1 ? 1 : kmax;
            nch       = (fr.nrs + kmax - 1) / kmax;
            fr.kchunk = (fr.nrs + nch - 1) / nch;
        }
        tr->kchunk = fr.kchunk;
        tr->nchunk = (fr.nrs + fr.kchunk - 1) / fr.kchunk;
    } else if (o->method == FI_RAYS && mb > o->mem_mb) {
        if (paths) {
            rc = gb_error_set(e, GB_E_NOMEM, "the run needs about %.0f MB, more than mem=%g, %.0f "
                              "MB of it the edge table of solver=paths", mb, o->mem_mb, mbt);
            tr->sect = 10;
        } else {
            rc = gb_error_set(e, GB_E_NOMEM, "the run needs about %.0f MB, more than mem=%g",
                              mb, o->mem_mb);
        }
        goto done;
    }
    if (o->method == FI_ADJOINT) {
        /* the adjoint's (sect. 7), with no rows: each thread's marcher
         * and field, a source's gradient on the fine nodes, the
         * adjoint's own 9 bytes a node, and that gradient on the coarse
         * nodes; each source's gradient on the active nodes; the picks'
         * arrays, the steps' pairs and vectors */
        mb = ((double)nthr * ((double)n * 58.0 + (double)g->nx * 8.0 + (double)nc * 8.0) +
              (double)n * 9.0 + (double)nc * 24.0 + (double)np * 96.0 +
              (double)nsrc * (double)na * 8.0 + (double)na * (2.0 * FI_QN_M + 16.0) * 8.0 +
              (double)na * 120.0) / FI_MB;
        if (mb > o->mem_mb) {
            rc = gb_error_set(e, GB_E_NOMEM, "the run needs about %.0f MB, more than mem=%g",
                              mb, o->mem_mb);
            goto done;
        }
    }

    /* the first differences between active neighbours: along x the
     * nodes ncz apart, along z the next node of a column */
    op.xa = malloc((size_t)na * sizeof *op.xa);
    op.xb = malloc((size_t)na * sizeof *op.xb);
    op.za = malloc((size_t)na * sizeof *op.za);
    op.zb = malloc((size_t)na * sizeof *op.zb);
    op.xl = malloc((size_t)na * sizeof *op.xl);
    op.xr = malloc((size_t)na * sizeof *op.xr);
    op.zu = malloc((size_t)na * sizeof *op.zu);
    op.zd = malloc((size_t)na * sizeof *op.zd);
    if (!op.xa || !op.xb || !op.za || !op.zb || !op.xl || !op.xr || !op.zu || !op.zd) goto nomem;
    for (j = 0; j < na; j++) op.xl[j] = op.xr[j] = op.zu[j] = op.zd[j] = -1;
    for (j = 0; j < na; j++) {
        c = anode[j];
        if (c + m->ncz < nc && aidx[c + m->ncz] >= 0) {
            op.xa[nxp]           = j;
            op.xb[nxp]           = aidx[c + m->ncz];
            op.xr[j]             = nxp;
            op.xl[op.xb[nxp]]    = nxp;
            nxp++;
        }
        if (c % m->ncz < m->ncz - 1 && aidx[c + 1] >= 0) {
            op.za[nzp]           = j;
            op.zb[nzp]           = aidx[c + 1];
            op.zd[j]             = nzp;
            op.zu[op.zb[nzp]]    = nzp;
            nzp++;
        }
    }
    op.np  = np;
    op.na  = na;
    op.nxp = nxp;
    op.nzp = nzp;

    /* each source's picks, in pick order */
    beg  = calloc((size_t)(nsrc + 1), sizeof *beg);
    list = malloc((size_t)np * sizeof *list);
    fill = malloc((size_t)nsrc * sizeof *fill);
    if (beg == NULL || list == NULL || fill == NULL) goto nomem;
    for (k = 0; k < np; k++) beg[p->src[k] + 1]++;
    for (k = 0; k < nsrc; k++) beg[k + 1] += beg[k];
    for (k = 0; k < nsrc; k++) fill[k] = beg[k];
    for (k = 0; k < np; k++) list[fill[p->src[k]]++] = k;
    if (o->method == FI_ADJOINT) {
        rc = invert_adjoint(m, o, p, s0_coarse, from_coarse, s_coarse, tr, anode, &op, beg, list,
                            sbar, nthr, e);
        if (rc == 0)
            tr->rough = roughness(&op, anode, s_coarse, sqrt((double)np / (double)na), sbar, o->hv);
        goto done;
    }

    /* the arrays of the run */
    sf    = malloc((size_t)n * sizeof *sf);
    tcal  = malloc((size_t)np * sizeof *tcal);
    res   = malloc((size_t)np * sizeof *res);
    wk    = malloc((size_t)np * sizeof *wk);
    rfail = calloc((size_t)np, 1);
    rows  = calloc((size_t)np, sizeof *rows);
    th    = calloc((size_t)nthr, sizeof *th);
    dx    = malloc((size_t)na * sizeof *dx);
    cpos  = malloc((size_t)na * sizeof *cpos);
    sprev = malloc((size_t)nc * sizeof *sprev);
    racc  = malloc((size_t)np * sizeof *racc);
    op.cbeg = malloc((size_t)(na + 1) * sizeof *op.cbeg);
    if (!sf || !tcal || !res || !wk || !rfail || !rows || !th || !dx || !cpos || !sprev ||
        !racc || !op.cbeg)
        goto nomem;
    for (k = 0; k < nthr; k++) {
        fa_row_init(&th[k].row);
        if (paths) th[k].pw = fa_pwork_new(g, o->star);
        else       th[k].w  = fa_work_new(g);
        th[k].t     = malloc((size_t)n * sizeof *th[k].t);
        th[k].acc   = calloc((size_t)nc, sizeof *th[k].acc);
        th[k].mark  = calloc((size_t)nc, 1);
        th[k].touch = malloc((size_t)nc * sizeof *th[k].touch);
        if ((paths ? !th[k].pw : !th[k].w) || !th[k].t || !th[k].acc || !th[k].mark ||
            !th[k].touch)
            goto nomem;
    }
    if (o->fresnel > 0.0 &&
        (fr.fld = malloc((size_t)fr.kchunk * (size_t)n * sizeof *fr.fld)) == NULL)
        goto nomem;
    memcpy(s_coarse, from_coarse, (size_t)nc * sizeof *s_coarse);

    /* each pass marches the model in s_coarse: the start, an update, or
     * an update halved toward the model before it (sprev, its chi2
     * cacc and residuals racc) when its chi2 rose. a model is accepted
     * when its chi2 is no higher than the last accepted one's; after
     * six halvings (FI_HALVES) the last accepted model is kept and the
     * run stops */
    for (;;) {
        int     rays = nupd + pending < o->niter;
        int64_t bad = -1, nnz = 0, ny;
        double  chi2 = 0.0, lam, cn;
        gb_error ebad;

        gb_error_clear(&ebad);

        /* the forward: every source marched through P s, its picks
         * sampled and, with an update to come, their rays traced and
         * put on the coarse nodes, each kept by its pick; with fresnel
         * the rays are widened, from the receivers' fields too, until
         * the run switches to thin rays. with the paths, the edges of
         * P s first, into the table's arrays of the pass before, then
         * each source's paths, its picks' times and their paths' rows */
        fi_to_fine(m, s_coarse, sf);
        if (paths) {
            if (fa_edges(g, sf, m->gnd, &m->surf, o->star, &et, e) != 0) {
                rc       = -1;
                tr->sect = 10;
                goto done;
            }
            tr->nedge = et.nedge;
        }
        if (rays && fres) {
            if (fresnel_pass(m, o, p, sf, beg, list, aidx, &fr, th, nthr, tcal, rows, rfail,
                             e) != 0) {
                rc       = -1;
                tr->sect = 6;
                goto done;
            }
        } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nthr)
#endif
            for (k = 0; k < nsrc; k++) {
                gb_error es;
                fi_thr  *me;
                int64_t  q, kk;
                int      tid = 0, fail;

#ifdef _OPENMP
                tid = omp_get_thread_num();
#endif
                me = &th[tid];
                gb_error_clear(&es);
                kk   = list[beg[k]];
                if (paths)
                    fail = fa_paths(g, &et, p->sx[kk], p->sz[kk], me->pw, me->t, &es) != 0;
                else
                    fail = fa_march(g, sf, m->gnd, &m->surf, p->sx[kk], p->sz[kk], o->order, FI_R0, me->w, me->t,
                                    &es) != 0;
                for (q = beg[k]; !fail && q < beg[k + 1]; q++) {
                    int64_t pk = list[q];

                    tcal[pk] = paths ? fa_path_time(g, &et, me->pw, p->rx[pk], p->rz[pk])
                                     : fa_sample(g, me->t, p->rx[pk], p->rz[pk]);
                    if (!rays) continue;
                    if ((paths ? fa_path_ray(g, &et, me->pw, p->rx[pk], p->rz[pk], &me->row, &es)
                               : fa_ray(g, me->t, m->gnd, &m->surf, p->rx[pk], p->rz[pk], p->sx[pk],
                                        p->sz[pk], FI_R0, &me->row, &es)) != 0 ||
                        fold_row(m, aidx, &me->row, me, &rows[pk]) != 0) {
                        if (es.code == GB_OK)
                            gb_error_set(&es, GB_E_NOMEM, "out of memory tracing a ray");
                        fail = 1;
                        break;
                    }
                    rfail[pk] = (unsigned char)me->row.failed;
                }
                if (fail) {
#ifdef _OPENMP
#pragma omp critical
#endif
                    {
                        if (bad < 0 || k < bad) {
                            bad  = k;
                            ebad = es;
                        }
                    }
                }
            }
            if (bad >= 0) {
                int64_t kk = list[beg[bad]];

                rc = gb_error_set(e, ebad.code, "the source of row %lld: %s",
                                  (long long)(p->row[kk] + 1), gb_error_msg(&ebad));
                tr->sect = paths ? 10 : 0;
                goto done;
            }
        }

        /* the misfit, in pick order */
        for (k = 0; k < np; k++) {
            double r = (tcal[k] - p->t[k]) / p->sig[k];

            res[k] = tcal[k] - p->t[k];
            chi2  += r * r;
        }
        chi2 /= (double)np;

        /* the step control: an update whose chi2 rose is halved toward
         * the model before it, six times at most, then dropped. with
         * Fresnel rows the run then goes on from that model with thin
         * rays for good, the update made again from their rows; with
         * thin rays it stops (sect. 5 and 6) */
        if (pending && !(chi2 <= cacc)) {
            if (halves < FI_HALVES) {
                for (j = 0; j < na; j++)
                    s_coarse[anode[j]] = 0.5 * (s_coarse[anode[j]] + sprev[anode[j]]);
                halves++;
                tr->nhalf++;
                continue;
            }
            memcpy(s_coarse, sprev, (size_t)nc * sizeof *s_coarse);
            memcpy(res, racc, (size_t)np * sizeof *res);
            if (fres) {
                fres        = 0;
                tr->nswitch = nupd + 1;
                tr->chi2sw  = chi2;
                pending     = 0;
                halves      = 0;
                continue;
            }
            tr->stall = 1;
            tr->chi2r = chi2;
            break;
        }
        if (pending) {
            nupd++;
            tr->nclip += pclip;
            tr->nlim  += plim;
        }
        pending          = 0;
        halves           = 0;
        cacc             = chi2;
        tr->chi2[nupd]   = chi2;
        tr->nit          = nupd;
        memcpy(racc, res, (size_t)np * sizeof *racc);
        if ((!o->rung && chi2 <= 1.0) || nupd >= o->niter) break;

        /* the rays of this update that failed; huber's weights of the
         * residuals, 1 within huber= and huber / |r| beyond it */
        for (k = 0; k < np; k++) {
            double om = 1.0, ar = fabs(res[k]);

            tr->nfail += rfail[k];
            if (o->huber > 0.0 && ar > o->huber) om = o->huber / ar;
            wk[k] = sqrt(om) / p->sig[k];
            nnz  += rows[k].n;
        }

        /* the rows' columns, each in pick order */
        free(op.cpick);
        free(op.cval);
        op.cpick = malloc((size_t)(nnz > 0 ? nnz : 1) * sizeof *op.cpick);
        op.cval  = malloc((size_t)(nnz > 0 ? nnz : 1) * sizeof *op.cval);
        if (op.cpick == NULL || op.cval == NULL) goto nomem;
        memset(op.cbeg, 0, (size_t)(na + 1) * sizeof *op.cbeg);
        for (k = 0; k < np; k++)
            for (j = 0; j < rows[k].n; j++) op.cbeg[rows[k].col[j] + 1]++;
        for (j = 0; j < na; j++) op.cbeg[j + 1] += op.cbeg[j];
        for (j = 0; j < na; j++) cpos[j] = op.cbeg[j];
        for (k = 0; k < np; k++)
            for (j = 0; j < rows[k].n; j++) {
                int64_t at = cpos[rows[k].col[j]]++;

                op.cpick[at] = k;
                op.cval[at]  = rows[k].val[j];
            }

        /* the linearized objective for s itself, the model and not the
         * step regularized: A ds = b with b the residuals' negative and
         * the roughness and damping of the current s, lambda^2 and
         * eps^2 scaled by the picks over the active nodes */
        lam    = o->lam0 * pow(o->lamfac, -(double)nupd);
        lam    = lam > o->lammin ? lam : o->lammin;
        cn     = sqrt((double)np / (double)na);
        op.rows = rows;
        op.wk   = wk;
        op.cx   = lam * cn / sbar;
        op.cz   = lam * o->hv * cn / sbar;
        op.ce   = o->eps * cn / sbar;
        ny      = op_rows(&op);
        free(bvec);
        free(work);
        bvec = malloc((size_t)ny * sizeof *bvec);
        work = malloc((size_t)(2 * ny + 2 * na) * sizeof *work);
        if (bvec == NULL || work == NULL) goto nomem;
        for (k = 0; k < np; k++) bvec[k] = -wk[k] * res[k];
        for (k = 0; k < nxp; k++)
            bvec[np + k] = -op.cx * (s_coarse[anode[op.xb[k]]] - s_coarse[anode[op.xa[k]]]);
        for (k = 0; k < nzp; k++)
            bvec[np + nxp + k] = -op.cz * (s_coarse[anode[op.zb[k]]] - s_coarse[anode[op.za[k]]]);
        if (op.ce > 0.0)
            for (j = 0; j < na; j++)
                bvec[np + nxp + nzp + j] = -op.ce * (s_coarse[anode[j]] - s0_coarse[anode[j]]);
        cgls(&op, bvec, dx, work);

        /* the update: each change held to maxdv of the node's slowness,
         * each value to [1 / vmax, 1 / vmin]; a change not finite is
         * dropped and counted with the clipped. the counts go to the
         * trace when the update is accepted */
        memcpy(sprev, s_coarse, (size_t)nc * sizeof *sprev);
        pclip = 0;
        plim  = 0;
        for (j = 0; j < na; j++) {
            double s = s_coarse[anode[j]], d = dx[j], lim = o->maxdv * s, sn;

            if (!isfinite(d)) {
                pclip++;
                continue;
            }
            if (d > lim || d < -lim) {
                d = d > 0.0 ? lim : -lim;
                plim++;
            }
            sn = s + d;
            if (sn < 1.0 / o->vmax) {
                sn = 1.0 / o->vmax;
                pclip++;
            } else if (sn > 1.0 / o->vmin) {
                sn = 1.0 / o->vmin;
                pclip++;
            }
            s_coarse[anode[j]] = sn;
        }
        pending = 1;
    }
    if (tr->res != NULL) memcpy(tr->res, res, (size_t)np * sizeof *res);
    tr->rough = roughness(&op, anode, s_coarse, sqrt((double)np / (double)na), sbar, o->hv);
    goto done;

nomem:
    rc = gb_error_set(e, GB_E_NOMEM, "out of memory");
done:
    if (th != NULL)
        for (k = 0; k < nthr; k++) {
            fa_work_free(th[k].w);
            fa_pwork_free(th[k].pw);
            free(th[k].t);
            fa_row_free(&th[k].row);
            free(th[k].acc);
            free(th[k].mark);
            free(th[k].touch);
        }
    fa_edgetab_free(&et);
    if (rows != NULL)
        for (k = 0; k < np; k++) {
            free(rows[k].col);
            free(rows[k].val);
        }
    free(th);
    free(rows);
    free(aidx);
    free(anode);
    free(beg);
    free(list);
    free(fill);
    free(sf);
    free(tcal);
    free(res);
    free(wk);
    free(rfail);
    free(bvec);
    free(work);
    free(dx);
    free(cpos);
    free(sprev);
    free(racc);
    free(op.xa);
    free(op.xb);
    free(op.za);
    free(op.zb);
    free(op.xl);
    free(op.xr);
    free(op.zu);
    free(op.zd);
    free(op.cbeg);
    free(op.cpick);
    free(op.cval);
    free(fr.kr);
    free(fr.ks);
    free(fr.rrow);
    free(fr.fld);
    return rc;
}

int64_t fi_refractor_fill(double *r, int64_t n, double v1)
{
    int64_t i, k, last = -1, nuse = 0;

    /* each usable node fills the run before it, a blend of it and the
     * usable node before the run, or itself where there is none; the
     * run after the last is held to the last */
    for (i = 0; i < n; i++) {
        const double *q = r + 3 * i;

        if (!(isfinite(q[1]) && isfinite(q[2]) && q[1] > v1 && q[2] > 0.0)) continue;
        for (k = last + 1; k < i; k++) {
            const double *a = last < 0 ? q : r + 3 * last;
            double        w = last < 0 ? 1.0 : (double)(k - last) / (double)(i - last);

            r[3 * k + 1] = (1.0 - w) * a[1] + w * q[1];
            r[3 * k + 2] = (1.0 - w) * a[2] + w * q[2];
        }
        last = i;
        nuse++;
    }
    if (nuse == 0) return 0;
    for (k = last + 1; k < n; k++) {
        r[3 * k + 1] = r[3 * last + 1];
        r[3 * k + 2] = r[3 * last + 2];
    }
    return nuse;
}

double fi_refractor_at(const double *r, int64_t n, double o, double d, double v1, double x,
                       double zp)
{
    double  f = n > 1 ? (x - o) / d : 0.0, w, h, v2;
    int64_t k, k1;

    f  = f < 0.0 ? 0.0 : f > (double)(n - 1) ? (double)(n - 1) : f;
    k  = (int64_t)f;
    k1 = k + 1 < n ? k + 1 : k;
    w  = f - (double)k;
    h  = (1.0 - w) * r[3 * k + 2] + w * r[3 * k1 + 2];
    v2 = (1.0 - w) * r[3 * k + 1] + w * r[3 * k1 + 1];
    return zp < h ? v1 : v2;
}

int fi_corner(const double *x, const double *y, int n)
{
    double most = -HUGE_VAL;
    int    i, best = -1;

    for (i = 1; i + 1 < n; i++) {
        double ax = x[i] - x[i - 1], ay = y[i] - y[i - 1];
        double bx = x[i + 1] - x[i], by = y[i + 1] - y[i];
        double cx = x[i + 1] - x[i - 1], cy = y[i + 1] - y[i - 1];
        double d  = hypot(ax, ay) * hypot(bx, by) * hypot(cx, cy), k;

        if (!(d > 1e-12) || !isfinite(d)) continue;
        k = -2.0 * (ax * by - ay * bx) / d;
        if (k > most) {
            most = k;
            best = i;
        }
    }
    return best;
}

int fi_ladder_run(const fi_map *m, const fi_opts *o, const fi_picks *p, const double *s0_coarse,
                  int rule, fi_ladder *ld, gb_error *e)
{
    int64_t       nc = m->ncz * m->ncx;
    double       *a = NULL, *b = NULL, *chi2 = NULL, *lx = NULL, *ly = NULL;
    const double *from = s0_coarse;
    fi_opts       r = *o;
    int           i, rc = 0;

    if (ld->n < 3 || !(ld->lmin > 0.0) || !(ld->lmax > ld->lmin) || !isfinite(ld->lmax) ||
        (rule != FI_CHOOSE_LCURVE && rule != FI_CHOOSE_CHI))
        return gb_error_set(e, GB_E_USAGE, "the ladder takes 3 rungs or more, 0 < lmin < lmax and "
                            "the rule lcurve or chi, not %d rungs, %g and %g and the rule %d",
                            ld->n, ld->lmin, ld->lmax, rule);
    a    = malloc((size_t)nc * sizeof *a);
    b    = malloc((size_t)nc * sizeof *b);
    chi2 = malloc((size_t)(o->niter + 1) * sizeof *chi2);
    lx   = malloc((size_t)ld->n * sizeof *lx);
    ly   = malloc((size_t)ld->n * sizeof *ly);
    if (a == NULL || b == NULL || chi2 == NULL || lx == NULL || ly == NULL) {
        rc = gb_error_set(e, GB_E_NOMEM, "out of memory");
        goto done;
    }

    /* each rung niter updates at its weight alone from the rung before
     * it, the start the reference of every one */
    r.lamfac  = 1.0;
    r.rung    = 1;
    ld->nitlo = o->niter;
    ld->nithi = 0;
    for (i = 0; i < ld->n; i++) {
        double  *to = i % 2 == 0 ? a : b;
        fi_trace tr;

        memset(&tr, 0, sizeof tr);
        tr.chi2  = chi2;
        r.lam0   = ld->lmax * pow(ld->lmin / ld->lmax, (double)i / (double)(ld->n - 1));
        r.lammin = r.lam0;
        if (fi_invert_from(m, &r, p, s0_coarse, from, to, &tr, e) != 0) {
            rc = -1;
            goto done;
        }
        ld->lam[i]   = r.lam0;
        ld->chi2[i]  = chi2[tr.nit];
        ld->rough[i] = tr.rough;
        ld->nitlo    = tr.nit < ld->nitlo ? tr.nit : ld->nitlo;
        ld->nithi    = tr.nit > ld->nithi ? tr.nit : ld->nithi;
        lx[i]        = 0.5 * log((double)p->n * ld->chi2[i]);
        ly[i]        = log(ld->rough[i]);
        from         = to;
    }

    /* the rule's rung */
    if (rule == FI_CHOOSE_LCURVE) {
        ld->best = fi_corner(lx, ly, ld->n);
    } else {
        for (ld->best = -1, i = 0; i < ld->n && ld->best < 0; i++)
            if (ld->chi2[i] <= 1.0) ld->best = i;
    }
    ld->found = ld->best >= 0;
    if (!ld->found) ld->best = rule == FI_CHOOSE_LCURVE ? ld->n / 2 : ld->n - 1;

done:
    free(a);
    free(b);
    free(chi2);
    free(lx);
    free(ly);
    return rc;
}
