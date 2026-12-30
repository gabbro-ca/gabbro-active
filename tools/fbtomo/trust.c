/* the measures of trust of first-arrival tomography: an ensemble's spread, a checkerboard's recovery, the coverage and the mask of what the picks do not fix.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: random numbers by the xoshiro256** generator of Blackman
 *     and Vigna (2021), ACM Transactions on Mathematical Software
 *     47(4):1-32, doi:10.1145/3460772, its state filled by the
 *     fixed-increment generator after Steele, Lea and Flood (2014),
 *     OOPSLA 2014, 453-472, doi:10.1145/2660193.2660195, and its normals
 *     by the transform of Box and Muller (1958), Annals of Mathematical
 *     Statistics 29(2):610-611, doi:10.1214/aoms/1177706645.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "trust.h"
#include "../fbtime/fa_core.h"
#include "../fbtime/fa_paths.h"
#include "../fbtime/fa_picks.h"

#define FT_MB   1048576.0               /* [bytes] a MB of the memory estimate */
#define FT_TAIL 3.0                     /* the perturbation's kernel reaches this many lengths */
#define FT_PI   3.14159265358979323846
#define FT_T30  0.57735026918962576451  /* tan 30 degrees */
#define FT_T60  1.73205080756887729353  /* tan 60 degrees */
#define FT_SECS 0x3Fu                   /* a coarse node's bits of the six sectors */
#define FT_WAYP 0x40u                   /* its bit of a ray with xr > xs */
#define FT_WAYM 0x80u                   /* its bit of a ray with xr < xs */

/* ---- the random numbers ------------------------------------------------- */

static uint64_t rotl(uint64_t x, int k)
{
    return (x << k) | (x >> (64 - k));
}

/* splitmix64: its state moved on by the golden-ratio increment, and
 * the state mixed into an output */
static uint64_t splitmix(uint64_t *x)
{
    uint64_t z = (*x += UINT64_C(0x9E3779B97F4A7C15));

    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

void ft_rng_seed(ft_rng *r, uint64_t seed)
{
    uint64_t x = seed;
    int      k;

    for (k = 0; k < 4; k++) r->s[k] = splitmix(&x);
    r->have  = 0;
    r->spare = 0.0;
}

uint64_t ft_rng_next(ft_rng *r)
{
    uint64_t *s   = r->s;
    uint64_t  out = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;

    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3]  = rotl(s[3], 45);
    return out;
}

double ft_rng_uniform(ft_rng *r)
{
    return (double)(ft_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

double ft_rng_normal(ft_rng *r)
{
    double u1, u2, rad;

    if (r->have) {
        r->have = 0;
        return r->spare;
    }
    u1       = 1.0 - ft_rng_uniform(r);
    u2       = ft_rng_uniform(r);
    rad      = sqrt(-2.0 * log(u1));
    r->spare = rad * sin(2.0 * FT_PI * u2);
    r->have  = 1;
    return rad * cos(2.0 * FT_PI * u2);
}

/* ---- the members' starts ------------------------------------------------- */

void ft_vp(const fi_map *m, const double *sc, double *vp)
{
    int64_t n = m->fine.nz * m->fine.nx, i;

    fi_to_fine(m, sc, vp);
    for (i = 0; i < n; i++) vp[i] = m->gnd[i] ? 1.0 / vp[i] : 0.0;
}

/* the Gaussian exp(-(k h / l)^2) for k = 0 to its tail, FT_TAIL
 * lengths and at most kmax, h the coarse spacing; null when out of
 * memory */
static double *kernel(double h, double l, int64_t kmax, int64_t *nk)
{
    int64_t k, n = (int64_t)ceil(FT_TAIL * l / h);
    double *w;

    n = n > kmax ? kmax : n < 0 ? 0 : n;
    w = malloc((size_t)(n + 1) * sizeof *w);
    if (w == NULL) return NULL;
    for (k = 0; k <= n; k++) {
        double u = (double)k * h / l;

        w[k] = exp(-u * u);
    }
    *nk = n;
    return w;
}

int ft_perturb(const fi_map *m, double lx, double lz, double rms, ft_rng *r, double *phi,
               gb_error *e)
{
    int64_t ncz = m->ncz, ncx = m->ncx, nc = ncz * ncx, jx, jz, d, c, kx = 0, kz = 0, na = 0;
    double  hx = (double)m->ncell * m->fine.dx, hz = (double)m->ncell * m->fine.dz, ss = 0.0;
    double *w, *t, *wx, *wz;

    if (!(lx > 0.0) || !(lz > 0.0) || !isfinite(lx) || !isfinite(lz))
        return gb_error_set(e, GB_E_USAGE, "the perturbation's lengths are above zero, not %g "
                            "and %g m", lx, lz);
    w  = malloc((size_t)nc * sizeof *w);
    t  = malloc((size_t)nc * sizeof *t);
    wx = kernel(hx, lx, ncx - 1, &kx);
    wz = kernel(hz, lz, ncz - 1, &kz);
    if (w == NULL || t == NULL || wx == NULL || wz == NULL) {
        free(w);
        free(t);
        free(wx);
        free(wz);
        return gb_error_set(e, GB_E_NOMEM, "out of memory perturbing a start");
    }

    /* white noise on the active nodes, then the Gaussian along x and
     * along z, each sum in the order of the kernel */
    for (c = 0; c < nc; c++) w[c] = m->active[c] ? ft_rng_normal(r) : 0.0;
    for (jx = 0; jx < ncx; jx++)
        for (jz = 0; jz < ncz; jz++) {
            double s = 0.0;

            for (d = -kx; d <= kx; d++)
                if (jx + d >= 0 && jx + d < ncx) s += wx[d < 0 ? -d : d] * w[(jx + d) * ncz + jz];
            t[jx * ncz + jz] = s;
        }
    for (jx = 0; jx < ncx; jx++)
        for (jz = 0; jz < ncz; jz++) {
            double s = 0.0;

            for (d = -kz; d <= kz; d++)
                if (jz + d >= 0 && jz + d < ncz) s += wz[d < 0 ? -d : d] * t[jx * ncz + jz + d];
            c      = jx * ncz + jz;
            phi[c] = m->active[c] ? s : 0.0;
            if (m->active[c]) {
                ss += s * s;
                na++;
            }
        }
    if (na > 0 && ss > 0.0) {
        double f = rms / sqrt(ss / (double)na);

        for (c = 0; c < nc; c++) phi[c] *= f;
    }
    free(w);
    free(t);
    free(wx);
    free(wz);
    return 0;
}

int ft_member(const fi_map *m, const fi_opts *o, const ft_start *st, const ft_opts *eo,
              const fi_picks *p, int k, double *phi, double *s0k, double *tk, gb_error *e)
{
    int64_t nc = m->ncz * m->ncx, c, q;
    double  uv, ug;
    ft_rng  r;

    ft_rng_seed(&r, (uint64_t)eo->seed + (uint64_t)k);
    uv = eo->pert * (2.0 * ft_rng_uniform(&r) - 1.0);
    ug = eo->pert * (2.0 * ft_rng_uniform(&r) - 1.0);
    if (ft_perturb(m, eo->lx, eo->lz, eo->pert, &r, phi, e) != 0) return -1;
    for (c = 0; c < nc; c++) {
        double v = st->vfile != NULL ? st->vfile[c]
                                     : st->v0 * (1.0 + uv) + st->g * (1.0 + ug) * st->zp[c];

        if (st->vfile == NULL && st->two && st->zp[c] < st->reach) {
            double vb = st->v0b * (1.0 + uv) + st->gb * (1.0 + ug) * st->zp[c];

            if (vb < v) v = vb;
        }
        v      = v * (1.0 + phi[c]);
        v      = v < o->vmin ? o->vmin : v > o->vmax ? o->vmax : v;
        s0k[c] = 1.0 / v;
    }
    for (q = 0; q < p->n; q++) tk[q] = p->t[q] + p->sig[q] * ft_rng_normal(&r);
    return 0;
}

/* ---- the ensemble --------------------------------------------------------- */

static void etrace_add(ft_etrace *et, double chi2, int nit, int k)
{
    if (chi2 > et->chi2hi) et->khi = k;
    et->chi2lo = chi2 < et->chi2lo ? chi2 : et->chi2lo;
    et->chi2hi = chi2 > et->chi2hi ? chi2 : et->chi2hi;
    et->nitlo  = nit < et->nitlo ? nit : et->nitlo;
    et->nithi  = nit > et->nithi ? nit : et->nithi;
}

int ft_ensemble(const fi_map *m, const fi_opts *o, const fi_picks *p, const ft_start *st,
                const ft_opts *eo, const double *vp0, double *mean, double *sd, ft_etrace *et,
                gb_error *e)
{
    int64_t  n = m->fine.nz * m->fine.nx, nc = m->ncz * m->ncx, i;
    double  *phi = malloc((size_t)nc * sizeof *phi), *s0k = malloc((size_t)nc * sizeof *s0k);
    double  *sck = malloc((size_t)nc * sizeof *sck), *tk = malloc((size_t)p->n * sizeof *tk);
    double  *chi2 = malloc((size_t)(o->niter + 1) * sizeof *chi2);
    double  *v = malloc((size_t)n * sizeof *v), *m2 = calloc((size_t)n, sizeof *m2);
    fi_picks pk = *p;
    int      k, rc = 0, used;

    if (!phi || !s0k || !sck || !tk || !chi2 || !v || !m2) {
        rc = gb_error_set(e, GB_E_NOMEM, "out of memory for the ensemble");
        goto done;
    }

    /* member 0 begins the mean when it fits; a member above chimax, or
     * not finite, is left out of the mean and the spread */
    memcpy(mean, vp0, (size_t)n * sizeof *mean);
    used = et->chi2[0] <= eo->chimax;
    pk.t = tk;
    for (k = 1; k < eo->nens; k++) {
        fi_trace tr;
        gb_error ek;

        gb_error_clear(&ek);
        memset(&tr, 0, sizeof tr);
        tr.chi2 = chi2;
        if (ft_member(m, o, st, eo, p, k, phi, s0k, tk, &ek) != 0 ||
            fi_invert(m, o, &pk, s0k, sck, &tr, &ek) != 0) {
            rc = gb_error_set(e, ek.code, "member %d of the ensemble, from seed %lld: %s", k,
                              (long long)(eo->seed + k), gb_error_msg(&ek));
            goto done;
        }
        etrace_add(et, chi2[tr.nit], tr.nit, k);
        et->chi2[k] = chi2[tr.nit];
        if (!(chi2[tr.nit] <= eo->chimax)) continue;

        /* the running mean and sum of squared deviations of the members
         * kept, in member order; the first kept is the mean */
        ft_vp(m, sck, v);
        if (used == 0) memcpy(mean, v, (size_t)n * sizeof *mean);
        for (i = 0; used > 0 && i < n; i++) {
            double d = v[i] - mean[i];

            mean[i] += d / (double)(used + 1);
            m2[i]   += d * (v[i] - mean[i]);
        }
        used++;
    }
    et->nused = used;
    if (sd != NULL)
        for (i = 0; i < n; i++) sd[i] = used > 1 ? sqrt(m2[i] / (double)(used - 1)) : 0.0;

done:
    free(phi);
    free(s0k);
    free(sck);
    free(tk);
    free(chi2);
    free(v);
    free(m2);
    return rc;
}

/* ---- the coverage ----------------------------------------------------------- */

/* each source's picks in pick order: beg, nsrc + 1 values, and list,
 * p->n; -1 when out of memory */
static int by_source(const fi_picks *p, int64_t **beg, int64_t **list)
{
    int64_t *b = calloc((size_t)(p->nsrc + 1), sizeof *b), *l = malloc((size_t)p->n * sizeof *l);
    int64_t *f = malloc((size_t)p->nsrc * sizeof *f), k;

    if (b == NULL || l == NULL || f == NULL) {
        free(b);
        free(l);
        free(f);
        return -1;
    }
    for (k = 0; k < p->n; k++) b[p->src[k] + 1]++;
    for (k = 0; k < p->nsrc; k++) b[k + 1] += b[k];
    for (k = 0; k < p->nsrc; k++) f[k] = b[k];
    for (k = 0; k < p->n; k++) l[f[p->src[k]]++] = k;
    free(f);
    *beg  = b;
    *list = l;
    return 0;
}

/* the sector of the direction (gx, gz) over 0 to 180 degrees, 0 to 5
 * from the x axis toward depth, or -1 for no direction */
static int sector(double gx, double gz)
{
    if (gz < 0.0 || (gz == 0.0 && gx < 0.0)) {
        gx = -gx;
        gz = -gz;
    }
    if (gx == 0.0 && gz == 0.0) return -1;
    if (gx > 0.0) return gz < FT_T30 * gx ? 0 : gz < FT_T60 * gx ? 1 : 2;
    return gz <= -FT_T30 * gx ? 5 : gz <= -FT_T60 * gx ? 4 : 3;
}

/* the coarse node nearest fine node (iz, ix), a half rounded up */
static int64_t nearest(const fi_map *m, int64_t iz, int64_t ix)
{
    int64_t jz = (2 * iz + m->ncell) / (2 * m->ncell), jx = (2 * ix + m->ncell) / (2 * m->ncell);

    jz = jz < m->ncz ? jz : m->ncz - 1;
    jx = jx < m->ncx ? jx : m->ncx - 1;
    return jx * m->ncz + jz;
}

/* a thread's arrays: its marcher, or with the paths their work, field
 * and ray, and the sectors the rays it traced fill about each coarse
 * node, one bit a sector, with the two bits of the ways they run
 * (FT_WAYP, FT_WAYM) */
typedef struct {
    fa_work       *w;
    fa_pwork      *pw;
    double        *t;
    fa_row         row;
    unsigned char *sec;
} ft_thr;

static int threads(int64_t nsrc)
{
    int nthr = 1;

#ifdef _OPENMP
    nthr = omp_get_max_threads();
#endif
    if (nthr > nsrc) nthr = (int)nsrc;
    return nthr < 1 ? 1 : nthr;
}

double ft_coverage_mb(const fi_map *m, const fi_opts *o, const fi_picks *p)
{
    double n = (double)(m->fine.nz * m->fine.nx), nc = (double)(m->ncz * m->ncx), nrs = 0.0, mb;
    int    nthr = threads(p->nsrc);

    if (o->method == FI_RAYS && o->fresnel > 0.0) {
        int64_t *kr = malloc((size_t)p->n * sizeof *kr), cnt;

        cnt = kr != NULL ? fa_sources(p->rx, p->rz, p->n, kr) : -1;
        free(kr);
        if (cnt < 0) return -1.0;
        nrs = (double)cnt;
    }

    /* each thread's marcher (25 bytes a node), field, a source's sum,
     * the adjoint's own 9 bytes and a row of at most a node each (16);
     * the fine slowness and the coverage; the picks' lists; every
     * receiver's field with fresnel. with the paths, each thread's work
     * in place of the marcher's, and the edge table (sect. 10) */
    mb = ((double)nthr * (n * 66.0 + (double)m->fine.nx * 8.0 + nc) + n * 16.0 +
          (double)p->n * 40.0 + nrs * n * 8.0) / FT_MB;
    if (o->solver == FI_PATHS) {
        int64_t pb = fa_paths_bytes(&m->fine, o->star), wb = fa_pwork_bytes(&m->fine, o->star);

        if (pb < 0 || wb < 0) return -1.0;
        mb += ((double)(pb - wb) + (double)nthr * ((double)wb - 25.0 * n)) / FT_MB;
    }
    return mb;
}

int ft_coverage(const fi_map *m, const fi_opts *o, const fi_picks *p, const double *sc,
                double *cov, double *sec, double *way, gb_error *e)
{
    const fa_grid *g    = &m->fine;
    int64_t        n    = g->nz * g->nx, nc = m->ncz * m->ncx, np = p->n, nsrc = p->nsrc;
    int64_t       *beg  = NULL, *list = NULL, *kr = NULL, *rrow = NULL, nrs = 0, c0, i, k;
    double        *sf   = NULL, *acc = NULL, *rf = NULL, *lrx = NULL, *lrz = NULL, *lwt = NULL;
    unsigned char *mask = NULL;
    ft_thr        *th   = NULL;
    fa_edgetab     et;
    int            adj  = o->method == FI_ADJOINT, fres = !adj && o->fresnel > 0.0;
    int            want = (sec != NULL || way != NULL) && !adj, nthr = threads(nsrc), rc = 0, q;
    int            paths = o->solver == FI_PATHS;

    if (paths && (adj || fres))
        return gb_error_set(e, GB_E_USAGE, "the paths' coverage is of their thin rays, with no "
                            "method adjoint and no fresnel");
    fa_edgetab_init(&et);
    sf  = malloc((size_t)n * sizeof *sf);
    acc = malloc((size_t)nthr * (size_t)n * sizeof *acc);
    th  = calloc((size_t)nthr, sizeof *th);
    if (sf == NULL || acc == NULL || th == NULL || by_source(p, &beg, &list) != 0) goto nomem;
    for (q = 0; q < nthr; q++) {
        fa_row_init(&th[q].row);
        if (paths) th[q].pw = fa_pwork_new(g, o->star);
        else       th[q].w  = fa_work_new(g);
        th[q].t   = malloc((size_t)n * sizeof *th[q].t);
        th[q].sec = want ? calloc((size_t)nc, 1) : NULL;
        if ((paths ? th[q].pw == NULL : th[q].w == NULL) || th[q].t == NULL ||
            (want && th[q].sec == NULL))
            goto nomem;
    }
    fi_to_fine(m, sc, sf);

    /* with the paths, the edges of the model, shared by the threads */
    if (paths && fa_edges(g, sf, m->gnd, &m->surf, o->star, &et, e) != 0) {
        rc = -1;
        goto done;
    }

    /* the adjoint's receivers and unit weights in the order of the
     * lists */
    if (adj) {
        lrx = malloc((size_t)np * sizeof *lrx);
        lrz = malloc((size_t)np * sizeof *lrz);
        lwt = malloc((size_t)np * sizeof *lwt);
        if (lrx == NULL || lrz == NULL || lwt == NULL) goto nomem;
        for (k = 0; k < np; k++) {
            lrx[k] = p->rx[list[k]];
            lrz[k] = p->rz[list[k]];
            lwt[k] = 1.0;
        }
    }

    /* with fresnel, every receiver's field, numbered in the order of
     * its first pick and marched in parallel; the first that fails is
     * named */
    if (fres) {
        int64_t  bad = -1;
        gb_error ebad;

        kr   = malloc((size_t)np * sizeof *kr);
        rrow = malloc((size_t)np * sizeof *rrow);
        if (kr == NULL || rrow == NULL || fa_sources(p->rx, p->rz, np, kr) < 0) goto nomem;
        for (k = 0; k < np; k++)
            if (kr[k] == nrs) rrow[nrs++] = k;
        rf = malloc((size_t)nrs * (size_t)n * sizeof *rf);
        if (rf == NULL) goto nomem;
        gb_error_clear(&ebad);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nthr)
#endif
        for (k = 0; k < nrs; k++) {
            gb_error es;
            int      tid = 0;

#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            gb_error_clear(&es);
            if (fa_march(g, sf, m->gnd, &m->surf, p->rx[rrow[k]], p->rz[rrow[k]], o->order, FI_R0, th[tid].w,
                         rf + (size_t)k * (size_t)n, &es) != 0) {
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
            rc = gb_error_set(e, ebad.code, "the receiver of row %lld: %s",
                              (long long)(p->row[rrow[bad]] + 1), gb_error_msg(&ebad));
            goto done;
        }
    }

    /* the sources a chunk of nthr at a time, in parallel, each into its
     * own sum; the sums added in source order after the chunk */
    memset(cov, 0, (size_t)n * sizeof *cov);
    for (c0 = 0; c0 < nsrc; c0 += nthr) {
        int64_t  c1 = c0 + nthr < nsrc ? c0 + nthr : nsrc, s, bad = -1;
        gb_error ebad;

        gb_error_clear(&ebad);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nthr)
#endif
        for (s = c0; s < c1; s++) {
            gb_error es;
            ft_thr  *me;
            double  *ac = acc + (size_t)(s - c0) * (size_t)n;
            int64_t  kk = list[beg[s]], j, r;
            int      tid = 0, fail;

#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            me = &th[tid];
            gb_error_clear(&es);
            memset(ac, 0, (size_t)n * sizeof *ac);
            if (paths)
                fail = fa_paths(g, &et, p->sx[kk], p->sz[kk], me->pw, me->t, &es) != 0;
            else
                fail = fa_march(g, sf, m->gnd, &m->surf, p->sx[kk], p->sz[kk], o->order, FI_R0, me->w, me->t,
                                &es) != 0;
            if (!fail && adj)
                fail = fa_adjoint(g, sf, m->gnd, me->t, me->w, beg[s + 1] - beg[s], lrx + beg[s],
                                  lrz + beg[s], lwt + beg[s], ac, &es) != 0;
            for (j = beg[s]; !fail && !adj && j < beg[s + 1]; j++) {
                int64_t pk = list[j];
                fa_row *rw = &me->row;

                if ((paths ? fa_path_ray(g, &et, me->pw, p->rx[pk], p->rz[pk], rw, &es)
                           : fa_ray(g, me->t, m->gnd, &m->surf, p->rx[pk], p->rz[pk], p->sx[pk],
                                    p->sz[pk], FI_R0, rw, &es)) != 0) {
                    fail = 1;
                    break;
                }

                /* the thin ray's direction at each node of its row, from
                 * the gradient of its source's field (the paths' with
                 * the paths), and the way it runs along the line */
                for (r = 0; want && r < rw->n; r++) {
                    int64_t nd = rw->node[r], iz = nd % g->nz, ix = nd / g->nz;
                    int64_t cn = nearest(m, iz, ix);
                    double  gx = p->sx[pk] - p->rx[pk], gz = p->sz[pk] - p->rz[pk];
                    int     b;

                    if (!(rw->w[r] > 0.0)) continue;
                    me->sec[cn] |= (unsigned char)(p->rx[pk] > p->sx[pk] ? FT_WAYP : FT_WAYM);
                    if (sec == NULL) continue;
                    if (!rw->failed)
                        fa_grad(g, me->t, m->gnd, g->ox + (double)ix * g->dx,
                                g->oz + (double)iz * g->dz, &gx, &gz);
                    b = sector(gx, gz);
                    if (b >= 0) me->sec[cn] |= (unsigned char)(1u << b);
                }
                if (fres &&
                    fa_fresnel_row(g, me->t, rf + (size_t)kr[pk] * (size_t)n, m->gnd, p->sx[pk],
                                   p->sz[pk], p->rx[pk], p->rz[pk],
                                   fa_sample(g, me->t, p->rx[pk], p->rz[pk]), o->fresnel, rw->len,
                                   rw, &es) != 0) {
                    fail = 1;
                    break;
                }
                for (r = 0; r < rw->n; r++) ac[rw->node[r]] += rw->w[r];
            }
            if (fail) {
#ifdef _OPENMP
#pragma omp critical
#endif
                {
                    if (bad < 0 || s < bad) {
                        bad  = s;
                        ebad = es;
                    }
                }
            }
        }
        if (bad >= 0) {
            if (ebad.code == GB_OK) gb_error_set(&ebad, GB_E_NOMEM, "out of memory tracing a ray");
            rc = gb_error_set(e, ebad.code, "the source of row %lld: %s",
                              (long long)(p->row[list[beg[bad]]] + 1), gb_error_msg(&ebad));
            goto done;
        }
        for (s = c0; s < c1; s++) {
            const double *ac = acc + (size_t)(s - c0) * (size_t)n;

            for (i = 0; i < n; i++) cov[i] += ac[i];
        }
    }

    /* the sectors and the ways of each coarse node, every thread's, on
     * the fine nodes nearest it */
    if (want) {
        mask = calloc((size_t)nc, 1);
        if (mask == NULL) goto nomem;
        for (q = 0; q < nthr; q++)
            for (k = 0; k < nc; k++) mask[k] |= th[q].sec[k];
        for (i = 0; i < n; i++) {
            unsigned b = m->gnd[i] ? mask[nearest(m, i % g->nz, i / g->nz)] : 0u, s = b & FT_SECS;
            int      cnt = 0;

            for (; s != 0u; s >>= 1) cnt += (int)(s & 1u);
            if (sec != NULL) sec[i] = (double)cnt;
            if (way != NULL) way[i] = (double)((b & FT_WAYP ? 1 : 0) + (b & FT_WAYM ? 2 : 0));
        }
    }
    goto done;

nomem:
    rc = gb_error_set(e, GB_E_NOMEM, "out of memory for the coverage");
done:
    if (th != NULL)
        for (q = 0; q < nthr; q++) {
            fa_work_free(th[q].w);
            fa_pwork_free(th[q].pw);
            free(th[q].t);
            fa_row_free(&th[q].row);
            free(th[q].sec);
        }
    fa_edgetab_free(&et);
    free(th);
    free(sf);
    free(acc);
    free(rf);
    free(beg);
    free(list);
    free(kr);
    free(rrow);
    free(lrx);
    free(lrz);
    free(lwt);
    free(mask);
    return rc;
}

/* ---- the checkerboard ---------------------------------------------------- */

int ft_checker(const fi_map *m, const fi_opts *o, const fi_picks *p, const ft_opts *eo,
               const double *s0, const double *mean, double *chk, ft_ctrace *ct, gb_error *e)
{
    const fa_grid *g   = &m->fine;
    int64_t        n   = g->nz * g->nx, nc = m->ncz * m->ncx, np = p->n, nsrc = p->nsrc;
    int64_t        len = eo->square * m->ncell, hw = len / 2, *beg = NULL, *list = NULL;
    int64_t        k, ix, bad = -1;
    double        *pat = malloc((size_t)n * sizeof *pat), *sf = malloc((size_t)n * sizeof *sf);
    double        *q = malloc((size_t)n * sizeof *q), *tc = malloc((size_t)np * sizeof *tc);
    double        *scc = malloc((size_t)nc * sizeof *scc);
    fa_work      **ws = NULL;
    fa_pwork     **pws = NULL;
    double        *ts = NULL;
    fi_picks       pc = *p;
    fi_trace       tr;
    fa_edgetab     et;
    gb_error       ebad;
    ft_rng         r;
    int            nthr = threads(nsrc), rc = 0, t, paths = o->solver == FI_PATHS;

    gb_error_clear(&ebad);
    fa_edgetab_init(&et);
    ws  = calloc((size_t)nthr, sizeof *ws);
    pws = calloc((size_t)nthr, sizeof *pws);
    ts  = malloc((size_t)nthr * (size_t)n * sizeof *ts);
    if (!pat || !sf || !q || !tc || !scc || !ws || !pws || !ts || by_source(p, &beg, &list) != 0)
        goto nomem;
    for (t = 0; t < nthr; t++) {
        if (paths) pws[t] = fa_pwork_new(g, o->star);
        else       ws[t]  = fa_work_new(g);
        if (paths ? pws[t] == NULL : ws[t] == NULL) goto nomem;
    }

    /* the pattern, +-1 by the parity of the square, and the model it
     * changes */
    for (ix = 0; ix < g->nx; ix++) {
        int64_t iz;

        for (iz = 0; iz < g->nz; iz++) {
            int64_t i = ix * g->nz + iz;

            pat[i] = (iz / len + ix / len) % 2 == 0 ? 1.0 : -1.0;
            sf[i]  = m->gnd[i] ? 1.0 / (mean[i] * (1.0 + eo->chkamp * pat[i])) : 0.0;
        }
    }

    /* with the paths, the edges of the model, shared by the threads */
    if (paths && fa_edges(g, sf, m->gnd, &m->surf, o->star, &et, &ebad) != 0) {
        rc = gb_error_set(e, ebad.code, "the checkerboard's model: %s", gb_error_msg(&ebad));
        goto done;
    }

    /* its times at the picks, every source marched in parallel and each
     * pick's time kept by the pick; then the noise, in pick order */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nthr)
#endif
    for (k = 0; k < nsrc; k++) {
        gb_error es;
        int64_t  kk = list[beg[k]], j;
        int      tid = 0;
        double  *tt;

#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        tt = ts + (size_t)tid * (size_t)n;
        gb_error_clear(&es);
        if ((paths ? fa_paths(g, &et, p->sx[kk], p->sz[kk], pws[tid], tt, &es)
                   : fa_march(g, sf, m->gnd, &m->surf, p->sx[kk], p->sz[kk], o->order, FI_R0,
                              ws[tid], tt, &es)) != 0) {
#ifdef _OPENMP
#pragma omp critical
#endif
            {
                if (bad < 0 || k < bad) {
                    bad  = k;
                    ebad = es;
                }
            }
            continue;
        }
        for (j = beg[k]; j < beg[k + 1]; j++)
            tc[list[j]] = paths ? fa_path_time(g, &et, pws[tid], p->rx[list[j]], p->rz[list[j]])
                                : fa_sample(g, tt, p->rx[list[j]], p->rz[list[j]]);
    }
    if (bad >= 0) {
        rc = gb_error_set(e, ebad.code, "the checkerboard's source of row %lld: %s",
                          (long long)(p->row[list[beg[bad]]] + 1), gb_error_msg(&ebad));
        goto done;
    }

    /* the forward's arrays freed before the inversion makes its own:
     * the paths' table, each thread's marcher or paths' work and its
     * field; done finds them null */
    fa_edgetab_free(&et);
    for (t = 0; t < nthr; t++) {
        fa_work_free(ws[t]);
        fa_pwork_free(pws[t]);
    }
    free(ws);
    free(pws);
    free(ts);
    ws  = NULL;
    pws = NULL;
    ts  = NULL;
    ft_rng_seed(&r, (uint64_t)eo->seed);
    for (k = 0; k < np; k++) tc[k] += p->sig[k] * ft_rng_normal(&r);

    /* inverted with the options from the start given, and its relative
     * change from mean */
    memset(&tr, 0, sizeof tr);
    tr.chi2 = ct->chi2;
    pc.t    = tc;
    if (fi_invert(m, o, &pc, s0, scc, &tr, &ebad) != 0) {
        rc = gb_error_set(e, ebad.code, "the checkerboard's inversion: %s", gb_error_msg(&ebad));
        goto done;
    }
    ct->nit = tr.nit;
    ft_vp(m, scc, q);
    for (k = 0; k < n; k++) q[k] = m->gnd[k] ? (q[k] - mean[k]) / mean[k] : 0.0;

    /* the correlation over the ground within hw nodes of each node,
     * each node's own sums */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nthr)
#endif
    for (ix = 0; ix < g->nx; ix++) {
        int64_t iz;

        for (iz = 0; iz < g->nz; iz++) {
            int64_t i = ix * g->nz + iz, jx, jz, cnt = 0;
            int64_t x0 = ix - hw > 0 ? ix - hw : 0, x1 = ix + hw < g->nx - 1 ? ix + hw : g->nx - 1;
            int64_t z0 = iz - hw > 0 ? iz - hw : 0, z1 = iz + hw < g->nz - 1 ? iz + hw : g->nz - 1;
            double  sq = 0.0, sp = 0.0, sqq = 0.0, spp = 0.0, sqp = 0.0, cqq, cpp;

            chk[i] = 0.0;
            if (!m->gnd[i]) continue;
            for (jx = x0; jx <= x1; jx++)
                for (jz = z0; jz <= z1; jz++) {
                    int64_t j = jx * g->nz + jz;

                    if (!m->gnd[j]) continue;
                    sq  += q[j];
                    sp  += pat[j];
                    sqq += q[j] * q[j];
                    spp += pat[j] * pat[j];
                    sqp += q[j] * pat[j];
                    cnt++;
                }
            cqq = sqq - sq * sq / (double)cnt;
            cpp = spp - sp * sp / (double)cnt;
            if (cqq > 0.0 && cpp > 0.0) chk[i] = (sqp - sq * sp / (double)cnt) / sqrt(cqq * cpp);
        }
    }
    goto done;

nomem:
    rc = gb_error_set(e, GB_E_NOMEM, "out of memory for the checkerboard");
done:
    if (ws != NULL)
        for (t = 0; t < nthr; t++) fa_work_free(ws[t]);
    if (pws != NULL)
        for (t = 0; t < nthr; t++) fa_pwork_free(pws[t]);
    fa_edgetab_free(&et);
    free(ws);
    free(pws);
    free(ts);
    free(pat);
    free(sf);
    free(q);
    free(tc);
    free(scc);
    free(beg);
    free(list);
    return rc;
}

/* ---- the mask --------------------------------------------------------------- */

double ft_written(double v, int dbl)
{
    return dbl ? v : (double)(float)v;
}

int64_t ft_mask(const fi_map *m, int dbl, const double *mean, const double *cov, double covmin,
                const double *sd, double sdmax, const double *chk, double chkmin,
                const double *way, const double *oth, double maxdiff, double *out,
                int64_t cnt[5])
{
    int64_t n = m->fine.nz * m->fine.nx, i, nm = 0;

    cnt[0] = cnt[1] = cnt[2] = cnt[3] = cnt[4] = 0;
    for (i = 0; i < n; i++) {
        double v;
        int    lc, ls, lk, ld, la;

        if (!m->gnd[i]) {
            out[i] = NAN;
            continue;
        }
        v  = ft_written(mean[i], dbl);
        lc = ft_written(cov[i], dbl) < covmin;
        ls = sd != NULL && ft_written(sd[i], dbl) / v > sdmax;
        lk = chk != NULL && ft_written(chk[i], dbl) < chkmin;
        ld = way != NULL && ft_written(way[i], dbl) < 3.0;

        /* agree='s rule, after this repository's earlier fbtomo, PR #17 */
        la = oth != NULL && (!(oth[i] > 0.0) || fabs(v - oth[i]) > maxdiff * 0.5 * (v + oth[i]));
        cnt[0] += lc;
        cnt[1] += ls;
        cnt[2] += lk;
        cnt[3] += ld;
        cnt[4] += la;
        if (lc || ls || lk || ld || la) {
            out[i] = NAN;
            nm++;
        } else {
            out[i] = mean[i];
        }
    }
    return nm;
}
