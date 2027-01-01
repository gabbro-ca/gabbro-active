/* the first-arrival solver the tomography tools share: the grid, its ground and surface, 2-D fast marching and its adjoint, and rays with their Frechet rows, thin or widened to their Fresnel volumes.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: after the core's ttfield, its march in two dimensions; fast
 *     marching after Sethian (1996), Proceedings of the National Academy
 *     of Sciences 93(4):1591-1595, doi:10.1073/pnas.93.4.1591, with the
 *     second-order upwind stencil of Sethian (1999), Level Set Methods and
 *     Fast Marching Methods, Cambridge University Press; the discrete
 *     adjoint of the march after the adjoint-state method of Leung and
 *     Qian (2006), Communications in Mathematical Sciences 4(1):249-266,
 *     doi:10.4310/CMS.2006.v4.n1.a10; rays widened to their Fresnel
 *     volumes after Schuster and Quintus-Bosz (1993), Geophysics
 *     58(9):1314-1323, doi:10.1190/1.1443514, and Watanabe, Matsuoka and
 *     Ashida (1999), SEG Technical Program Expanded Abstracts 1999,
 *     1402-1405, doi:10.1190/1.1820777.
 */
/* docs/specs/first-arrival-tomography-v1.md sect. 1 to 4, 6 and 9. the
 * march is the core's ttfield's (its heap, its flags, the narrow band
 * updated from each accepted node and from the node two steps on, a
 * straight-ray start, the air filled from the ground below) on two axes,
 * with the level-set start replaced by a start of accepted nodes, the
 * fill taken up the column's own gradient, and each update
 * solved upwind axis by axis: a node's time is always its update from
 * every node of its stencil accepted before it, which is what the
 * discrete adjoint differentiates, walking the acceptance order back
 * and recomputing each update's branch from the final times. the rays
 * descend the field the march leaves, steepest descent on t, and read
 * the ground and the slowness stencil by the march's own rules. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "fa_core.h"

enum { FA_FAR = 0, FA_NARROW = 1, FA_FROZEN = 2, FA_START = 3, FA_AIR = 4 };

#define FA_EDGE  1e-9   /* [spacings] the slack of a point on an edge or the surface */
#define FA_STALL 1e-12  /* [s/m] a ray whose |grad t| falls below this has stalled */
#define FA_STEPS 20     /* a ray's path at most, in extents of the grid (nx dx + nz dz) */
#define FA_BACK  8      /* the pieces a ray's new share is merged with on the fly */

struct fa_work {
    int64_t        n, nx;           /* the nodes and columns the arrays hold */
    unsigned char *flag;
    int64_t       *heap, *hpos;     /* the narrow band, a heap keyed on time */
    int64_t       *acc;             /* the acceptance order */
    int64_t        nheap, nacc, nstart;
    double         sx, sz, r0;      /* the last march's point and start radius */
    int            order;
};

static int grid_ok(const fa_grid *g)
{
    return g != NULL && g->nz >= 2 && g->nx >= 2 && g->nz <= INT64_MAX / g->nx &&
           g->dz > 0.0 && g->dx > 0.0 && isfinite(g->dz) && isfinite(g->dx) &&
           isfinite(g->oz) && isfinite(g->ox);
}

fa_work *fa_work_new(const fa_grid *g)
{
    fa_work *w;
    size_t   n;

    if (!grid_ok(g)) return NULL;
    w = calloc(1, sizeof *w);
    if (w == NULL) return NULL;
    n       = (size_t)(g->nz * g->nx);
    w->n    = g->nz * g->nx;
    w->nx   = g->nx;
    w->flag = malloc(n);
    w->heap = malloc(n * sizeof *w->heap);
    w->hpos = malloc(n * sizeof *w->hpos);
    w->acc  = malloc(n * sizeof *w->acc);
    if (!w->flag || !w->heap || !w->hpos || !w->acc) {
        fa_work_free(w);
        return NULL;
    }
    return w;
}

void fa_work_free(fa_work *w)
{
    if (w == NULL) return;
    free(w->flag);
    free(w->heap);
    free(w->hpos);
    free(w->acc);
    free(w);
}

int fa_ground(const fa_grid *g, const double *vel, double air,
              unsigned char *gnd, int64_t *top, gb_error *e)
{
    int64_t ix, iz, ng = 0;

    if (!grid_ok(g))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    for (ix = 0; ix < g->nx; ix++) {
        top[ix] = -1;
        for (iz = 0; iz < g->nz; iz++) {
            int64_t i = ix * g->nz + iz;

            gnd[i] = (unsigned char)(isfinite(vel[i]) && vel[i] > air);
            if (!gnd[i]) continue;
            ng++;
            if (top[ix] < 0) top[ix] = iz;
        }
    }
    if (ng == 0)
        return gb_error_set(e, GB_E_FORMAT, "the velocity grid has no ground: no node is "
                            "finite and above air=%g", air);
    return 0;
}

void fa_grid_zs(const fa_grid *g, const int64_t *top, double *zs)
{
    int64_t ix;

    for (ix = 0; ix < g->nx; ix++)
        zs[ix] = top[ix] < 0 ? NAN : g->oz + (double)top[ix] * g->dz;
}

double fa_profile_elev(const double *px, const double *pe, int64_t n, double x)
{
    int64_t lo = 0, hi = n - 1;
    double  w;

    if (x <= px[0]) return pe[0];
    if (x >= px[n - 1]) return pe[n - 1];
    while (hi - lo > 1) {
        int64_t mid = lo + (hi - lo) / 2;

        if (px[mid] <= x) lo = mid;
        else              hi = mid;
    }
    w = (x - px[lo]) / (px[hi] - px[lo]);
    return (1.0 - w) * pe[lo] + w * pe[hi];
}

int fa_profile_zs(const fa_grid *g, const double *px, const double *pe, int64_t np,
                  const int64_t *top, double *zs, gb_error *e)
{
    int64_t ix;

    if (!grid_ok(g))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    if (np < 1 || px == NULL || pe == NULL)
        return gb_error_set(e, GB_E_USAGE, "the surface's profile holds no point");
    for (ix = 0; ix < g->nx; ix++) {
        double x = g->ox + (double)ix * g->dx, el = fa_profile_elev(px, pe, np, x), zg;

        if (top[ix] < 0) {
            zs[ix] = NAN;
            continue;
        }
        zs[ix] = -el + 0.0;
        zg     = g->oz + (double)top[ix] * g->dz;
        if (!(zg >= zs[ix] - FA_EDGE * g->dz))
            return gb_error_set(e, GB_E_RANGE, "the profile at x = %g m, elevation %g m, lies "
                                "below the first ground node of its column, at elevation %g m: "
                                "the grid's ground reaches above its surface", x, el, -zg + 0.0);
        if (!(zg <= zs[ix] + (1.0 + FA_EDGE) * g->dz))
            return gb_error_set(e, GB_E_RANGE, "the profile at x = %g m, elevation %g m, lies "
                                "more than d1 = %g m above the first ground node of its column, "
                                "at elevation %g m: the band between them would be thicker than "
                                "a node", x, el, g->dz, -zg + 0.0);
    }
    return 0;
}

/* 1 when no point of the profile lies between x0 and x1, a billionth of
 * a spacing tol inside each: the profile is one line from x0 to x1 */
static int profile_straight(const fa_surf *sf, double x0, double x1, double tol)
{
    int64_t lo = 0, hi = sf->np;

    while (lo < hi) {
        int64_t mid = lo + (hi - lo) / 2;

        if (sf->px[mid] > x0 + tol) hi = mid;
        else                        lo = mid + 1;
    }
    return lo >= sf->np || !(sf->px[lo] < x1 - tol);
}

double fa_surface(const fa_grid *g, const fa_surf *sf, double x)
{
    const double *zs = sf->zs;
    double        u  = (x - g->ox) / g->dx, w;
    int64_t       i;

    if (!(u >= -FA_EDGE && u <= (double)(g->nx - 1) + FA_EDGE)) return NAN;
    i = u <= 0.0 ? 0 : (int64_t)floor(u);
    if (i > g->nx - 2) i = g->nx - 2;
    w = u - (double)i;
    if (w <= 0.0) return zs[i];
    if (w >= 1.0) return zs[i + 1];
    if (isnan(zs[i]) || isnan(zs[i + 1])) return NAN;

    /* with a profile, its depth at x where a point of it lies between
     * the two columns (a vertex the line of zs would cut); elsewhere the
     * two are one line, kept as zs's for the bytes */
    if (sf->np > 0 && !profile_straight(sf, g->ox + (double)i * g->dx,
                                        g->ox + (double)(i + 1) * g->dx, FA_EDGE * g->dx))
        return -fa_profile_elev(sf->px, sf->pe, sf->np, x) + 0.0;
    return (1.0 - w) * zs[i] + w * zs[i + 1];
}

/* the cell about (x, z), held to the grid: its first node and the
 * weights of the next along each axis. */
static int64_t cell_of(const fa_grid *g, double x, double z, double *wx, double *wz)
{
    double  u = (x - g->ox) / g->dx, v = (z - g->oz) / g->dz;
    int64_t ix, iz;

    if (!(u > 0.0)) u = 0.0;
    if (!(v > 0.0)) v = 0.0;
    if (u > (double)(g->nx - 1)) u = (double)(g->nx - 1);
    if (v > (double)(g->nz - 1)) v = (double)(g->nz - 1);
    ix = (int64_t)floor(u);
    iz = (int64_t)floor(v);
    if (ix > g->nx - 2) ix = g->nx - 2;
    if (iz > g->nz - 2) iz = g->nz - 2;
    *wx = u - (double)ix;
    *wz = v - (double)iz;
    return ix * g->nz + iz;
}

double fa_sample(const fa_grid *g, const double *t, double x, double z)
{
    double  wx, wz;
    int64_t p = cell_of(g, x, z, &wx, &wz);

    return (1.0 - wx) * ((1.0 - wz) * t[p] + wz * t[p + 1]) +
           wx * ((1.0 - wz) * t[p + g->nz] + wz * t[p + g->nz + 1]);
}

const int64_t *fa_order(const fa_work *w, int64_t *nacc)
{
    if (nacc != NULL) *nacc = w->nacc;
    return w->acc;
}

/* ---- the straight-ray start ------------------------------------------ */

/* the slowness stencil at (x, z): the four corners of its cell with
 * their bilinear weights, each air corner read as the first ground node
 * below it in its column and dropped when there is none, the weights of
 * those kept summing to one. the count kept, 0 to 4. */
static int slo_corners(const fa_grid *g, const unsigned char *gnd, double x, double z,
                       int64_t node[4], double wt[4])
{
    double  wx, wz, sum = 0.0;
    int64_t p = cell_of(g, x, z, &wx, &wz);
    int64_t c[4];
    double  cw[4];
    int     k, m = 0;

    c[0] = p;          cw[0] = (1.0 - wx) * (1.0 - wz);
    c[1] = p + 1;      cw[1] = (1.0 - wx) * wz;
    c[2] = p + g->nz;  cw[2] = wx * (1.0 - wz);
    c[3] = c[2] + 1;   cw[3] = wx * wz;
    for (k = 0; k < 4; k++) {
        int64_t q = c[k], bot = (q / g->nz + 1) * g->nz;

        if (!(cw[k] > 0.0)) continue;
        while (q < bot && !gnd[q]) q++;
        if (q >= bot) continue;
        node[m] = q;
        wt[m]   = cw[k];
        sum    += cw[k];
        m++;
    }
    for (k = 0; k < m; k++) wt[k] /= sum;
    return m;
}

/* the straight-ray time from (sx, sz) to node i at (x, z): the length
 * times the mean slowness of FA_NQ midpoints, a midpoint with no
 * slowness about it reading node i's. */
static double ray_time(const fa_grid *g, const double *slo, const unsigned char *gnd,
                       double sx, double sz, double x, double z, int64_t i)
{
    double len = hypot(x - sx, z - sz), acc = 0.0;
    int    q;

    for (q = 0; q < FA_NQ; q++) {
        double  u = ((double)q + 0.5) / FA_NQ, wt[4], s = 0.0;
        int64_t node[4];
        int     k, m = slo_corners(g, gnd, sx + u * (x - sx), sz + u * (z - sz), node, wt);

        for (k = 0; k < m; k++) s += wt[k] * slo[node[k]];
        acc += m > 0 ? s : slo[i];
    }
    return len * acc / FA_NQ;
}

/* 1 when every midpoint of the segment from (sx, sz) to (x, z) is at
 * or below the surface sf, so the straight ray runs through the ground. */
static int in_ground(const fa_grid *g, const fa_surf *sf, double sx, double sz, double x, double z)
{
    int q;

    for (q = 0; q < FA_NQ; q++) {
        double u  = ((double)q + 0.5) / FA_NQ;
        double zq = fa_surface(g, sf, sx + u * (x - sx));

        if (!(sz + u * (z - sz) >= zq - FA_EDGE * g->dz)) return 0;
    }
    return 1;
}

int fa_corners(const fa_grid *g, const unsigned char *gnd, double x, double z,
               int64_t node[4], double wt[4])
{
    return slo_corners(g, gnd, x, z, node, wt);
}

int fa_in_ground(const fa_grid *g, const fa_surf *sf, double x0, double z0, double x1, double z1)
{
    return in_ground(g, sf, x0, z0, x1, z1);
}

/* ---- the heap, keyed on t ------------------------------------------- */

static void heap_swap(fa_work *w, int64_t a, int64_t b)
{
    int64_t na = w->heap[a], nb = w->heap[b];

    w->heap[a] = nb; w->hpos[nb] = a;
    w->heap[b] = na; w->hpos[na] = b;
}

static void heap_up(fa_work *w, const double *t, int64_t p)
{
    while (p > 0) {
        int64_t q = (p - 1) / 2;

        if (!(t[w->heap[p]] < t[w->heap[q]])) break;
        heap_swap(w, p, q);
        p = q;
    }
}

static void heap_down(fa_work *w, const double *t, int64_t p)
{
    for (;;) {
        int64_t l = 2 * p + 1, r = l + 1, m = p;

        if (l < w->nheap && t[w->heap[l]] < t[w->heap[m]]) m = l;
        if (r < w->nheap && t[w->heap[r]] < t[w->heap[m]]) m = r;
        if (m == p) break;
        heap_swap(w, p, m);
        p = m;
    }
}

static void heap_push(fa_work *w, const double *t, int64_t node)
{
    w->heap[w->nheap] = node;
    w->hpos[node]     = w->nheap;
    w->nheap++;
    heap_up(w, t, w->nheap - 1);
}

static int64_t heap_pop(fa_work *w, const double *t)
{
    int64_t top = w->heap[0];

    w->nheap--;
    if (w->nheap > 0) {
        w->heap[0]          = w->heap[w->nheap];
        w->hpos[w->heap[0]] = 0;
        heap_down(w, t, 0);
    }
    w->hpos[top] = -1;
    return top;
}

static void heap_set(fa_work *w, const double *t, int64_t node)
{
    heap_up(w, t, w->hpos[node]);
    heap_down(w, t, w->hpos[node]);
}

/* ---- the update ------------------------------------------------------ */

static int accepted(unsigned char f)
{
    return f == FA_FROZEN || f == FA_START;
}

/* an update's stencil and branch, what the adjoint differentiates: na
 * the axes it solved on (1 alone, 2 both), and for each, the earlier
 * first, the neighbour b it read, the node beyond it f at second order
 * (-1 at first), tp and its weight al; clamp 1 when the two-axis
 * discriminant was held at 0. */
typedef struct {
    int64_t b[2], f[2];
    double  tp[2], al[2];
    int     na, clamp;
} fa_upd;

/* the time at node i from its accepted neighbours, accepted by flag,
 * its stencil and branch into u. along each axis the earlier accepted
 * neighbour, ahead by tp = t1 at 1 / h^2, or, at order 2 when the node
 * beyond it is accepted and no later, by tp = (4 t1 - t2) / 3 at 9 /
 * (4 h^2); then the upwind solution of sum a (T - tp)^2 = s^2: the
 * earlier axis alone when its T comes no later than the other's tp,
 * else both. */
static double update(const fa_grid *g, const unsigned char *flag, int order, const double *t,
                     const double *slo, int64_t i, fa_upd *u)
{
    const int64_t pos[2]    = { i % g->nz, i / g->nz };
    const int64_t len[2]    = { g->nz, g->nx };
    const int64_t stride[2] = { 1, g->nz };
    const double  h[2]      = { g->dz, g->dx };
    double        s = slo[i], tt, d, disc;
    int64_t       q;
    int           k, na = 0;

    for (k = 0; k < 2; k++) {
        int64_t best = -1, m;
        int     j, side = 0;

        for (j = -1; j <= 1; j += 2) {
            if (pos[k] + j < 0 || pos[k] + j >= len[k]) continue;
            m = i + j * stride[k];
            if (accepted(flag[m]) && (best < 0 || t[m] < t[best])) {
                best = m;
                side = j;
            }
        }
        if (best < 0) continue;
        u->b[na]  = best;
        u->f[na]  = -1;
        u->tp[na] = t[best];
        u->al[na] = 1.0 / (h[k] * h[k]);
        if (order == 2 && pos[k] + 2 * side >= 0 && pos[k] + 2 * side < len[k]) {
            m = i + 2 * side * stride[k];
            if (accepted(flag[m]) && t[m] <= t[best]) {
                u->f[na]  = m;
                u->tp[na] = (4.0 * t[best] - t[m]) / 3.0;
                u->al[na] = 9.0 / (4.0 * h[k] * h[k]);
            }
        }
        na++;
    }
    u->na    = na;
    u->clamp = 0;
    if (na == 0) return HUGE_VAL;
    if (na == 2 && u->tp[1] < u->tp[0]) {
        q = u->b[0];  u->b[0]  = u->b[1];  u->b[1]  = q;
        q = u->f[0];  u->f[0]  = u->f[1];  u->f[1]  = q;
        d = u->tp[0]; u->tp[0] = u->tp[1]; u->tp[1] = d;
        d = u->al[0]; u->al[0] = u->al[1]; u->al[1] = d;
    }
    tt = u->tp[0] + s / sqrt(u->al[0]);
    if (na == 1 || tt <= u->tp[1]) {
        u->na = 1;
        return tt;
    }
    d    = u->tp[1] - u->tp[0];
    disc = (u->al[0] + u->al[1]) * s * s - u->al[0] * u->al[1] * d * d;
    if (disc < 0.0) {
        disc     = 0.0;
        u->clamp = 1;
    }
    return u->tp[0] + (u->al[1] * d + sqrt(disc)) / (u->al[0] + u->al[1]);
}

/* after node i is accepted: its neighbours far from the band join it,
 * those in it are updated, and at order 2 so are those two steps away,
 * which may now take the second-order stencil across it. */
static void visit(const fa_grid *g, fa_work *w, const double *slo, double *t, int64_t i)
{
    const int64_t pos[2]    = { i % g->nz, i / g->nz };
    const int64_t len[2]    = { g->nz, g->nx };
    const int64_t stride[2] = { 1, g->nz };
    fa_upd        u;
    int           k, j;

    for (k = 0; k < 2; k++)
        for (j = -1; j <= 1; j += 2) {
            int64_t m;

            if (pos[k] + j < 0 || pos[k] + j >= len[k]) continue;
            m = i + j * stride[k];
            if (w->flag[m] == FA_FAR) {
                w->flag[m] = FA_NARROW;
                t[m]       = update(g, w->flag, w->order, t, slo, m, &u);
                heap_push(w, t, m);
            } else if (w->flag[m] == FA_NARROW) {
                t[m] = update(g, w->flag, w->order, t, slo, m, &u);
                heap_set(w, t, m);
            }
        }
    if (w->order != 2) return;
    for (k = 0; k < 2; k++)
        for (j = -2; j <= 2; j += 4) {
            int64_t m;

            if (pos[k] + j < 0 || pos[k] + j >= len[k]) continue;
            m = i + j * stride[k];
            if (w->flag[m] != FA_NARROW) continue;
            t[m] = update(g, w->flag, w->order, t, slo, m, &u);
            heap_set(w, t, m);
        }
}

/* ---- the march ------------------------------------------------------- */

/* the fill's rise a row above the ground node b: t[b] - t[b + 1], the
 * march's own upwind difference up the column, when the node under b
 * is ground, reached (its time final) and earlier than b, else 0, so
 * the air above b takes the time of the wave coming up to it at its own
 * angle, and of one along the surface no later than b's (sect. 9) */
static double fill_rise(const fa_grid *g, const unsigned char *flag, int (*reached)(unsigned char),
                        const unsigned char *gnd, const double *t, int64_t b)
{
    int64_t c = b + 1;

    if (c % g->nz == 0 || !gnd[c] || !reached(flag[c]) || !(t[c] < t[b])) return 0.0;
    return t[b] - t[c];
}

double fa_fill(const fa_grid *g, const unsigned char *gnd, const unsigned char *flag,
               int (*reached)(unsigned char), double *t)
{
    double  tmax = -HUGE_VAL;
    int64_t nz = g->nz, nx = g->nx, i, ix, iz;

    for (i = 0; i < nz * nx; i++)
        if (gnd[i] && reached(flag[i]) && t[i] > tmax) tmax = t[i];
    for (ix = 0; ix < nx; ix++) {
        int64_t below = -1;

        for (iz = nz - 1; iz >= 0; iz--) {
            i = ix * nz + iz;
            if (gnd[i]) {
                below = reached(flag[i]) ? i : -1;
                if (below < 0) t[i] = tmax;
            } else {
                t[i] = below >= 0 ? t[below] + (double)(below - i) *
                                        fill_rise(g, flag, reached, gnd, t, below) : tmax;
            }
        }
    }
    return tmax;
}

/* the index range of an axis within rad of p, held to the axis. */
static void span(double p, double rad, double o, double d, int64_t n, int64_t *lo, int64_t *hi)
{
    double a = ceil((p - rad - o) / d), b = floor((p + rad - o) / d);

    if (!(a > 0.0)) a = 0.0;
    if (a > (double)(n - 1)) a = (double)(n - 1);
    if (!(b > 0.0)) b = 0.0;
    if (b > (double)(n - 1)) b = (double)(n - 1);
    *lo = (int64_t)a;
    *hi = (int64_t)b;
}

int fa_march(const fa_grid *g, const double *slo, const unsigned char *gnd, const fa_surf *sf,
             double sx, double sz, int order, double r0, fa_work *w, double *t, gb_error *e)
{
    double  hmax, rad, u, v;
    int64_t nz, nx, i, ix, iz, ix0, ix1, iz0, iz1, k;

    if (!grid_ok(g))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    nz = g->nz;
    nx = g->nx;
    if (w == NULL || w->n != nz * nx || w->nx != nx)
        return gb_error_set(e, GB_E_USAGE, "the marcher's arrays are for a grid of another size");

    /* from here a refused march leaves w holding none, so fa_order and
     * fa_adjoint never read the one before it */
    w->nacc   = 0;
    w->nstart = 0;
    if (sf == NULL || sf->zs == NULL || (sf->np > 0 && (sf->px == NULL || sf->pe == NULL)))
        return gb_error_set(e, GB_E_USAGE, "the march needs the surface's depths");
    if (order != 1 && order != 2)
        return gb_error_set(e, GB_E_USAGE, "the march's order is 1 or 2, not %d", order);
    if (!(r0 > 0.0) || !isfinite(r0))
        return gb_error_set(e, GB_E_USAGE, "the start radius is above zero, not %g", r0);
    u = (sx - g->ox) / g->dx;
    v = (sz - g->oz) / g->dz;
    if (!(u >= -FA_EDGE && u <= (double)(nx - 1) + FA_EDGE &&
          v >= -FA_EDGE && v <= (double)(nz - 1) + FA_EDGE))
        return gb_error_set(e, GB_E_RANGE, "the source at x = %g m, depth %g m, lies off "
                            "the grid", sx, sz);

    w->order = order;
    w->sx    = sx;
    w->sz    = sz;
    w->r0    = r0;
    w->nheap = 0;
    for (i = 0; i < nz * nx; i++) {
        w->flag[i] = (unsigned char)(gnd[i] ? FA_FAR : FA_AIR);
        w->hpos[i] = -1;
    }

    /* the start: straight rays to the ground nodes within r0 spacings,
     * accepted in index order and flagged FA_START. a node whose segment
     * to the point crosses the air is skipped and left to the march, so
     * no start time crosses the air, where ttfield's start takes the
     * time across it. */
    hmax = g->dz > g->dx ? g->dz : g->dx;
    rad  = r0 * hmax;
    span(sx, rad, g->ox, g->dx, nx, &ix0, &ix1);
    span(sz, rad, g->oz, g->dz, nz, &iz0, &iz1);
    for (ix = ix0; ix <= ix1; ix++)
        for (iz = iz0; iz <= iz1; iz++) {
            double x = g->ox + (double)ix * g->dx, z = g->oz + (double)iz * g->dz;

            i = ix * nz + iz;
            if (!gnd[i] || hypot(x - sx, z - sz) > rad) continue;
            if (!in_ground(g, sf, sx, sz, x, z)) continue;
            t[i]              = ray_time(g, slo, gnd, sx, sz, x, z, i);
            w->flag[i]        = FA_START;
            w->acc[w->nacc++] = i;
        }
    w->nstart = w->nacc;
    if (w->nstart == 0)
        return gb_error_set(e, GB_E_RANGE, "no ground node within r0=%g node spacings of the "
                            "source at x = %g m, depth %g m, is reached by a straight line "
                            "through the ground", r0, sx, sz);

    for (k = 0; k < w->nstart; k++) visit(g, w, slo, t, w->acc[k]);
    while (w->nheap > 0) {
        i                 = heap_pop(w, t);
        w->flag[i]        = FA_FROZEN;
        w->acc[w->nacc++] = i;
        visit(g, w, slo, t, i);
    }

    /* the air from the first ground node below, k rows above it at
     * t_b + k (t_b - t_{b+1}) (fa_fill) */
    fa_fill(g, gnd, w->flag, accepted, t);
    return 0;
}

/* ---- the adjoint of the march ---------------------------------------- */

/* the partials of an update's time by its branch: dT/dtp of each axis
 * solved into c, dT/ds into *cs. alone, T = tp + s / sqrt(al); on two
 * axes, with q = sqrt((al0 + al1) s^2 - al0 al1 d^2) and d = tp1 - tp0,
 * dT/dtp0 = al0 (q + al1 d) / ((al0 + al1) q), dT/dtp1 = al1 (q - al0
 * d) / ((al0 + al1) q) and dT/ds = s / q; clamped, T is the weighted
 * mean of the tp and s takes no part. */
static void update_partials(const fa_upd *u, double s, double c[2], double *cs)
{
    double a, d, q;

    c[1] = 0.0;
    if (u->na == 1) {
        c[0] = 1.0;
        *cs  = 1.0 / sqrt(u->al[0]);
        return;
    }
    a = u->al[0] + u->al[1];
    d = u->tp[1] - u->tp[0];
    q = u->clamp ? 0.0 : sqrt(a * s * s - u->al[0] * u->al[1] * d * d);
    if (!(q > 0.0)) {
        c[0] = u->al[0] / a;
        c[1] = u->al[1] / a;
        *cs  = 0.0;
        return;
    }
    c[0] = u->al[0] * (q + u->al[1] * d) / (a * q);
    c[1] = u->al[1] * (q - u->al[0] * d) / (a * q);
    *cs  = s / q;
}

/* 1 when a recomputed time is the march's bit for bit, a NaN matching a
 * NaN (a slowness not finite gives one, and is the caller's to refuse) */
static int same(double a, double b)
{
    return a == b || (isnan(a) && isnan(b));
}

/* ray_time's adjoint: li, the share of the straight-ray time from (sx,
 * sz) to node i at (x, z), added to the slowness of the corners of its
 * FA_NQ midpoints, each by its bilinear weight times the length over
 * FA_NQ, and to node i's where a midpoint has no corner. */
static void ray_time_adjoint(const fa_grid *g, const unsigned char *gnd, double sx, double sz,
                             double x, double z, int64_t i, double li, double *grad)
{
    double c = li * hypot(x - sx, z - sz) / FA_NQ;
    int    q;

    for (q = 0; q < FA_NQ; q++) {
        double  u = ((double)q + 0.5) / FA_NQ, wt[4];
        int64_t node[4];
        int     k, m = slo_corners(g, gnd, sx + u * (x - sx), sz + u * (z - sz), node, wt);

        if (m == 0) grad[i] += c;
        for (k = 0; k < m; k++) grad[node[k]] += c * wt[k];
    }
}

int fa_adjoint(const fa_grid *g, const double *slo, const unsigned char *gnd,
               const double *t, const fa_work *w,
               int64_t nrec, const double *rx, const double *rz, const double *wt,
               double *grad, gb_error *e)
{
    double        *lam, tmax = -HUGE_VAL;
    unsigned char *fl;
    int64_t        nz, nx, i, k, ix, iz, amax = -1, bad = -1;
    double         tbad = 0.0;

    if (!grid_ok(g))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    nz = g->nz;
    nx = g->nx;
    if (w == NULL || w->n != nz * nx || w->nx != nx)
        return gb_error_set(e, GB_E_USAGE, "the marcher's arrays are for a grid of another size");
    if (w->nacc == 0)
        return gb_error_set(e, GB_E_USAGE, "the marcher holds no march to take the adjoint of: "
                            "none was run, or the last was refused");
    if (nrec < 0 || (nrec > 0 && (rx == NULL || rz == NULL || wt == NULL)))
        return gb_error_set(e, GB_E_USAGE, "the receivers are %lld, each with x, depth and "
                            "weight", (long long)nrec);
    for (k = 0; k < nrec; k++)
        if (!isfinite(wt[k]))
            return gb_error_set(e, GB_E_RANGE, "the weight of receiver %lld is %g, not finite",
                                (long long)k, wt[k]);
    lam = calloc((size_t)(nz * nx), sizeof *lam);
    fl  = malloc((size_t)(nz * nx));
    if (lam == NULL || fl == NULL) {
        free(lam);
        free(fl);
        return gb_error_set(e, GB_E_NOMEM, "out of memory for the adjoint of the march");
    }

    /* the receivers: each weight over fa_sample's four nodes */
    for (k = 0; k < nrec; k++) {
        double  wx, wz;
        int64_t p = cell_of(g, rx[k], rz[k], &wx, &wz);

        lam[p]          += wt[k] * ((1.0 - wx) * (1.0 - wz));
        lam[p + 1]      += wt[k] * ((1.0 - wx) * wz);
        lam[p + nz]     += wt[k] * (wx * (1.0 - wz));
        lam[p + nz + 1] += wt[k] * (wx * wz);
    }

    /* the fill, backwards: an air node's share to the ground node below
     * it, times 1 + k, and minus k times to the node under that one where
     * the fill rose, k its rows above the ground node, else all to the
     * ground node; a node that took the largest time, to the first
     * accepted node that has it */
    for (k = 0; k < w->nacc; k++)
        if (t[w->acc[k]] > tmax) {
            tmax = t[w->acc[k]];
            amax = w->acc[k];
        }
    for (ix = 0; ix < nx; ix++) {
        int64_t below = -1;

        for (iz = nz - 1; iz >= 0; iz--) {
            double li;

            i = ix * nz + iz;
            if (gnd[i]) {
                below = accepted(w->flag[i]) ? i : -1;
                if (below >= 0) continue;
            }
            li     = lam[i];
            lam[i] = 0.0;
            if (li == 0.0) continue;
            if (!gnd[i] && below >= 0) {
                double h = (double)(below - i);

                if (fill_rise(g, w->flag, accepted, gnd, t, below) > 0.0) {
                    lam[below]     += li * (1.0 + h);
                    lam[below + 1] -= li * h;
                } else {
                    lam[below] += li;
                }
            } else if (amax >= 0) {
                lam[amax] += li;
            }
        }
    }

    /* the march, backwards: each node, un-accepted, recomputes its
     * update from the nodes accepted before it, which must give its
     * time bit for bit, and passes its share on by the partials of the
     * branch the update took */
    memcpy(fl, w->flag, (size_t)(nz * nx));
    for (k = w->nacc - 1; k >= w->nstart; k--) {
        fa_upd u;
        double c[2], cs, li, tu;
        int    a;

        i     = w->acc[k];
        fl[i] = FA_NARROW;
        tu    = update(g, fl, w->order, t, slo, i, &u);
        if (!same(tu, t[i])) {
            bad  = i;
            tbad = tu;
            break;
        }
        li = lam[i];
        if (li == 0.0) continue;
        update_partials(&u, slo[i], c, &cs);
        grad[i] += li * cs;
        for (a = 0; a < u.na; a++) {
            if (u.f[a] < 0) {
                lam[u.b[a]] += li * c[a];
            } else {
                lam[u.b[a]] += li * c[a] * (4.0 / 3.0);
                lam[u.f[a]] -= li * c[a] / 3.0;
            }
        }
    }

    /* the start: each node's share to the slowness of its midpoints */
    for (k = w->nstart - 1; k >= 0 && bad < 0; k--) {
        double x, z, tu;

        i  = w->acc[k];
        x  = g->ox + (double)(i / nz) * g->dx;
        z  = g->oz + (double)(i % nz) * g->dz;
        tu = ray_time(g, slo, gnd, w->sx, w->sz, x, z, i);
        if (!same(tu, t[i])) {
            bad  = i;
            tbad = tu;
            break;
        }
        if (lam[i] != 0.0) ray_time_adjoint(g, gnd, w->sx, w->sz, x, z, i, lam[i], grad);
    }
    free(lam);
    free(fl);
    if (bad >= 0)
        return gb_error_set(e, GB_E_USAGE, "the times are not the last march's on these arrays: "
                            "node %lld holds %.17g s where its update gives %.17g s",
                            (long long)bad, t[bad], tbad);
    return 0;
}

/* ---- rays and their rows --------------------------------------------- */

void fa_row_init(fa_row *r)
{
    memset(r, 0, sizeof *r);
}

void fa_row_free(fa_row *r)
{
    if (r == NULL) return;
    free(r->node);
    free(r->w);
    fa_row_init(r);
}

/* a ray's shares before they are merged into its row (fa_shares, a new
 * share added to the same node's among the last FA_BACK, where the ray
 * mostly finds it), the column tops it has looked up (-2 not yet) and
 * the surface */
typedef struct {
    fa_shares      sh;
    int64_t       *top;
    const fa_surf *sf;
} ray_buf;

int fa_shares_push(fa_shares *b, int64_t node, double w)
{
    int64_t j, lo = b->n > b->back ? b->n - b->back : 0;

    for (j = b->n - 1; j >= lo; j--)
        if (b->s[j].node == node) {
            b->s[j].w += w;
            return 0;
        }
    if (b->n == b->cap) {
        int64_t   cap = b->cap > 0 ? 2 * b->cap : 256;
        fa_share *p   = realloc(b->s, (size_t)cap * sizeof *p);

        if (p == NULL) return -1;
        b->s   = p;
        b->cap = cap;
    }
    b->s[b->n].node = node;
    b->s[b->n].seq  = b->n;
    b->s[b->n].w    = w;
    b->n++;
    return 0;
}

int fa_shares_line(fa_shares *b, const fa_grid *g, const unsigned char *gnd,
                   double x0, double z0, double x1, double z1, double step)
{
    double  len = hypot(x1 - x0, z1 - z0), piece;
    int64_t k, np;

    if (!(len > 0.0)) return 0;
    np    = (int64_t)ceil(len / step);
    np    = np < 1 ? 1 : np;
    piece = len / (double)np;
    for (k = 0; k < np; k++) {
        double  u = ((double)k + 0.5) / (double)np, wt[4];
        int64_t node[4];
        int     q, m = slo_corners(g, gnd, x0 + u * (x1 - x0), z0 + u * (z1 - z0), node, wt);

        for (q = 0; q < m; q++)
            if (fa_shares_push(b, node[q], piece * wt[q]) != 0) return -1;
        if (m > 0) b->len += piece;
    }
    return 0;
}

/* by node, then by the order given, so the row sums each node's
 * shares in the order they were given whatever qsort does */
static int by_node(const void *pa, const void *pb)
{
    const fa_share *a = pa;
    const fa_share *b = pb;

    if (a->node != b->node) return a->node < b->node ? -1 : 1;
    return (a->seq > b->seq) - (a->seq < b->seq);
}

int fa_shares_row(fa_row *r, fa_shares *b)
{
    int64_t i, n = 0;

    if (b->n > 1) qsort(b->s, (size_t)b->n, sizeof *b->s, by_node);
    for (i = 0; i < b->n; i++)
        if (i == 0 || b->s[i].node != b->s[i - 1].node) n++;
    if (n > r->cap) {
        int64_t *pn = realloc(r->node, (size_t)n * sizeof *pn);
        double  *pw;

        if (pn == NULL) return -1;
        r->node = pn;
        pw      = realloc(r->w, (size_t)n * sizeof *pw);
        if (pw == NULL) return -1;
        r->w   = pw;
        r->cap = n;
    }
    r->n = 0;
    for (i = 0; i < b->n; i++) {
        if (i == 0 || b->s[i].node != b->s[i - 1].node) {
            r->node[r->n] = b->s[i].node;
            r->w[r->n]    = 0.0;
            r->n++;
        }
        r->w[r->n - 1] += b->s[i].w;
    }
    r->len = b->len;
    return 0;
}

void fa_shares_free(fa_shares *b)
{
    if (b == NULL) return;
    free(b->s);
    b->s   = NULL;
    b->n   = 0;
    b->cap = 0;
    b->len = 0.0;
}

/* the first ground row of column ix, -1 when it has none, looked up
 * once a ray */
static int64_t col_top(const fa_grid *g, const unsigned char *gnd, ray_buf *b, int64_t ix)
{
    if (b->top[ix] == -2) {
        const unsigned char *c = gnd + ix * g->nz;
        int64_t              iz;

        for (iz = 0; iz < g->nz && !c[iz]; iz++) {}
        b->top[ix] = iz < g->nz ? iz : -1;
    }
    return b->top[ix];
}

/* the node nearest (x, z), held to the grid */
static void nearest(const fa_grid *g, double x, double z, int64_t *ix, int64_t *iz)
{
    double u = floor((x - g->ox) / g->dx + 0.5), v = floor((z - g->oz) / g->dz + 0.5);

    *ix = !(u > 0.0) ? 0 : u > (double)(g->nx - 1) ? g->nx - 1 : (int64_t)u;
    *iz = !(v > 0.0) ? 0 : v > (double)(g->nz - 1) ? g->nz - 1 : (int64_t)v;
}

/* the rule of the air at depth z whose nearest node, of row iz, is air:
 * 1 when that node lies below its column's first ground row top (a
 * pocket of air), the column has none (top < 0), or the point is above
 * the surface zs by more than dz. a point above the surface by dz or
 * less is not air: fa_ray puts it on the surface, so a step from a
 * station in the band above the first ground nodes stays in the ground
 * (sect. 9). */
static int air_rule(const fa_grid *g, int64_t iz, int64_t top, double z, double zs)
{
    if (top < 0 || iz > top) return 1;
    return !(z >= zs - (1.0 + FA_EDGE) * g->dz);
}

/* 1 when (x, z) is in an air node by air_rule, its column's first
 * ground row looked up once a ray. *zs is the surface's depth at x, NaN
 * where it has none. */
static int in_air(const fa_grid *g, const unsigned char *gnd, ray_buf *b,
                  double x, double z, double *zs)
{
    int64_t ix, iz;

    *zs = fa_surface(g, b->sf, x);
    nearest(g, x, z, &ix, &iz);
    if (gnd[ix * g->nz + iz]) return 0;
    return air_rule(g, iz, col_top(g, gnd, b, ix), z, *zs);
}

int fa_in_air(const fa_grid *g, const unsigned char *gnd, const fa_surf *sf, const int64_t *top,
              double x, double z)
{
    int64_t ix, iz;

    nearest(g, x, z, &ix, &iz);
    if (gnd[ix * g->nz + iz]) return 0;
    return air_rule(g, iz, top[ix], z, fa_surface(g, sf, x));
}

/* dt along one axis at node i, its position p of n on the axis, the
 * axis's stride and spacing: the march's own upwind difference, the one
 * its update solved. the earlier of the ground neighbours along the
 * axis, when one is earlier than node i, second order where the node
 * beyond it is ground and no later (the march's order-2 rule), first
 * order otherwise; 0 when neither neighbour is earlier. an air
 * neighbour is never read, so beside the air the difference is
 * one-sided into the ground. on a sharp interface this keeps a head
 * wave on the march's row of fast nodes, where a centred difference
 * across the interface sends the ray a row below it (sect. 3). */
static double axis_diff(const double *t, const unsigned char *gnd, int64_t i, int64_t p,
                        int64_t n, int64_t st, double h)
{
    int64_t b = -1, f;
    int64_t side = 0;

    if (p > 0 && gnd[i - st] && t[i - st] < t[i]) {
        b    = i - st;
        side = -1;
    }
    if (p < n - 1 && gnd[i + st] && t[i + st] < t[i] && (b < 0 || t[i + st] < t[b])) {
        b    = i + st;
        side = 1;
    }
    if (b < 0) return 0.0;
    f = i + 2 * side * st;
    if (p + 2 * side >= 0 && p + 2 * side < n && gnd[f] && t[f] <= t[b])
        return -(double)side * (3.0 * t[i] - 4.0 * t[b] + t[f]) / (2.0 * h);
    return -(double)side * (t[i] - t[b]) / h;
}

/* grad t at (x, z): the node gradients of the slowness stencil about
 * it, bilinear, an air corner read as the first ground node below it. */
static void grad_at(const fa_grid *g, const double *t, const unsigned char *gnd,
                    double x, double z, double *gx, double *gz)
{
    int64_t node[4];
    double  wt[4];
    int     k, m = slo_corners(g, gnd, x, z, node, wt);

    *gx = 0.0;
    *gz = 0.0;
    for (k = 0; k < m; k++) {
        int64_t i = node[k];

        *gz += wt[k] * axis_diff(t, gnd, i, i % g->nz, g->nz, 1, g->dz);
        *gx += wt[k] * axis_diff(t, gnd, i, i / g->nz, g->nx, g->nz, g->dx);
    }
}

void fa_grad(const fa_grid *g, const double *t, const unsigned char *gnd, double x, double z,
             double *gx, double *gz)
{
    grad_at(g, t, gnd, x, z, gx, gz);
}

/* 1 when (x, z) is finite and on the grid, its edges held loosely */
static int on_grid(const fa_grid *g, double x, double z)
{
    double u = (x - g->ox) / g->dx, v = (z - g->oz) / g->dz;

    return u >= -FA_EDGE && u <= (double)(g->nx - 1) + FA_EDGE &&
           v >= -FA_EDGE && v <= (double)(g->nz - 1) + FA_EDGE;
}

int fa_ray(const fa_grid *g, const double *t, const unsigned char *gnd, const fa_surf *sf,
           double rx, double rz, double sx, double sz, double r0, fa_row *row, gb_error *e)
{
    ray_buf b;
    double  step, rad, x = rx, z = rz, zp, xhi, zhi;
    int64_t k, nstep = 0, maxstep;
    int     failed = 0;

    if (!grid_ok(g))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    if (!(r0 > 0.0) || !isfinite(r0))
        return gb_error_set(e, GB_E_USAGE, "the ray's straight finish is above zero node "
                            "spacings, not %g", r0);
    if (sf == NULL || sf->zs == NULL || (sf->np > 0 && (sf->px == NULL || sf->pe == NULL)))
        return gb_error_set(e, GB_E_USAGE, "the ray needs the surface's depths");
    if (!on_grid(g, rx, rz) || !on_grid(g, sx, sz))
        return gb_error_set(e, GB_E_RANGE, "a ray from x = %g m, depth %g m, to x = %g m, "
                            "depth %g m, has an end off the grid", rx, rz, sx, sz);
    row->n      = 0;
    row->len    = 0.0;
    row->failed = 0;
    memset(&b, 0, sizeof b);
    b.sh.back = FA_BACK;
    b.sf      = sf;
    b.top     = malloc((size_t)g->nx * sizeof *b.top);
    if (b.top == NULL) return gb_error_set(e, GB_E_NOMEM, "out of memory tracing a ray");
    for (k = 0; k < g->nx; k++) b.top[k] = -2;
    step    = 0.5 * (g->dz < g->dx ? g->dz : g->dx);
    rad     = r0 * (g->dz > g->dx ? g->dz : g->dx);
    maxstep = (int64_t)ceil(FA_STEPS * ((double)g->nx * g->dx + (double)g->nz * g->dz) / step);
    xhi     = g->ox + (double)(g->nx - 1) * g->dx;
    zhi     = g->oz + (double)(g->nz - 1) * g->dz;

    /* down the gradient until within a straight finish of the source,
     * every step held to the ground */
    if (in_air(g, gnd, &b, x, z, &zp)) failed = 1;
    while (!failed) {
        double d = hypot(sx - x, sz - z), gx, gz, gn, xn, zn;

        if (d <= step || (d <= rad && in_ground(g, sf, x, z, sx, sz))) {
            if (fa_shares_line(&b.sh, g, gnd, x, z, sx, sz, step) != 0) goto nomem;
            break;
        }
        if (nstep >= maxstep) {
            failed = 1;
            break;
        }
        grad_at(g, t, gnd, x, z, &gx, &gz);
        gn = hypot(gx, gz);

        /* a stall within the start: its times are straight rays from
         * the source, so a first ground node whose one earlier
         * neighbour is air (beside a source in the band, sect. 9) has
         * no upwind difference, and the ray steps toward the source,
         * the descent of the start's field (sect. 3); beyond it the ray
         * has stalled */
        if (!(gn >= FA_STALL)) {
            if (!(d <= rad)) {
                failed = 1;
                break;
            }
            gx = x - sx;
            gz = z - sz;
            gn = d;
        }
        xn = x - step * gx / gn;
        zn = z - step * gz / gn;
        xn = xn < g->ox ? g->ox : xn > xhi ? xhi : xn;
        zn = zn < g->oz ? g->oz : zn > zhi ? zhi : zn;
        if (in_air(g, gnd, &b, xn, zn, &zp)) {
            failed = 1;
            break;
        }
        if (zn < zp) zn = zp;
        if (fa_shares_line(&b.sh, g, gnd, x, z, xn, zn, step) != 0) goto nomem;
        x = xn;
        z = zn;
        nstep++;
    }

    /* a failed ray: the straight segment, spread the same way */
    if (failed) {
        b.sh.n   = 0;
        b.sh.len = 0.0;
        if (fa_shares_line(&b.sh, g, gnd, rx, rz, sx, sz, step) != 0) goto nomem;
    }
    if (fa_shares_row(row, &b.sh) != 0) goto nomem;
    row->failed = failed;
    fa_shares_free(&b.sh);
    free(b.top);
    return 0;

nomem:
    fa_shares_free(&b.sh);
    free(b.top);
    return gb_error_set(e, GB_E_NOMEM, "out of memory tracing a ray");
}

/* ---- rows widened to Fresnel volumes ---------------------------------- */

/* the weight of node i in the volume, 1 - 2 f max(delta, 0), or 0 for
 * a node outside it or in the air */
static double fresnel_w(const double *ts, const double *tr, const unsigned char *gnd, int64_t i,
                        double tsr, double f)
{
    double d, w;

    if (!gnd[i]) return 0.0;
    d = ts[i] + tr[i] - tsr;
    if (!(d <= 0.5 / f)) return 0.0;
    w = 1.0 - 2.0 * f * (d > 0.0 ? d : 0.0);
    return w > 0.0 ? w : 0.0;
}

/* 1 when the nodes from i0 to i1, st apart, hold a node of the volume */
static int fresnel_any(const double *ts, const double *tr, const unsigned char *gnd, int64_t i0,
                       int64_t i1, int64_t st, double tsr, double f)
{
    int64_t i;

    for (i = i0; i <= i1; i += st)
        if (fresnel_w(ts, tr, gnd, i, tsr, f) > 0.0) return 1;
    return 0;
}

int fa_fresnel_row(const fa_grid *g, const double *ts, const double *tr, const unsigned char *gnd,
                   double sx, double sz, double rx, double rz, double tsr, double f, double len,
                   fa_row *row, gb_error *e)
{
    double  dd, a, b, ux, uz, hx, hz, sum = 0.0, sc;
    int64_t nz, ix0, ix1, iz0, iz1, ix, iz, cnt = 0, k = 0;
    int     grown;

    if (!grid_ok(g))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    if (!(f > 0.0) || !isfinite(f))
        return gb_error_set(e, GB_E_USAGE, "the Fresnel volume's frequency is above zero, not %g",
                            f);
    if (!isfinite(sx) || !isfinite(sz) || !isfinite(rx) || !isfinite(rz) || !isfinite(tsr) ||
        !isfinite(len))
        return gb_error_set(e, GB_E_RANGE, "a Fresnel volume from x = %g m, depth %g m, to x = "
                            "%g m, depth %g m, of time %g s and length %g m, is not finite",
                            sx, sz, rx, rz, tsr, len);
    if (!(len > 0.0) || !(tsr > 0.0)) return 0;
    nz = g->nz;

    /* the ellipse at the ray's mean velocity, len / tsr: foci at the two
     * stations, axis 2a = len (1 + 1 / (2 f tsr)); its box a node wider */
    dd = hypot(rx - sx, rz - sz);
    a  = 0.5 * len * (1.0 + 0.5 / (f * tsr));
    b  = a * a - 0.25 * dd * dd;
    b  = b > 0.0 ? sqrt(b) : 0.0;
    ux = dd > 0.0 ? (rx - sx) / dd : 1.0;
    uz = dd > 0.0 ? (rz - sz) / dd : 0.0;
    hx = sqrt(a * a * ux * ux + b * b * uz * uz) + g->dx;
    hz = sqrt(a * a * uz * uz + b * b * ux * ux) + g->dz;
    span(0.5 * (sx + rx), hx, g->ox, g->dx, g->nx, &ix0, &ix1);
    span(0.5 * (sz + rz), hz, g->oz, g->dz, nz, &iz0, &iz1);

    /* grown while an edge of the box holds a node of the volume */
    do {
        grown = 0;
        if (ix0 > 0 && fresnel_any(ts, tr, gnd, ix0 * nz + iz0, ix0 * nz + iz1, 1, tsr, f)) {
            ix0--;
            grown = 1;
        }
        if (ix1 < g->nx - 1 &&
            fresnel_any(ts, tr, gnd, ix1 * nz + iz0, ix1 * nz + iz1, 1, tsr, f)) {
            ix1++;
            grown = 1;
        }
        if (iz0 > 0 && fresnel_any(ts, tr, gnd, ix0 * nz + iz0, ix1 * nz + iz0, nz, tsr, f)) {
            iz0--;
            grown = 1;
        }
        if (iz1 < nz - 1 && fresnel_any(ts, tr, gnd, ix0 * nz + iz1, ix1 * nz + iz1, nz, tsr, f)) {
            iz1++;
            grown = 1;
        }
    } while (grown);

    /* the volume's nodes and their sum, then the row, in index order */
    for (ix = ix0; ix <= ix1; ix++)
        for (iz = iz0; iz <= iz1; iz++) {
            double w = fresnel_w(ts, tr, gnd, ix * nz + iz, tsr, f);

            if (w > 0.0) {
                cnt++;
                sum += w;
            }
        }
    if (cnt == 0 || !(sum > 0.0)) return 0;
    if (cnt > row->cap) {
        int64_t *pn = realloc(row->node, (size_t)cnt * sizeof *pn);
        double  *pw;

        if (pn == NULL) return gb_error_set(e, GB_E_NOMEM, "out of memory widening a ray");
        row->node = pn;
        pw        = realloc(row->w, (size_t)cnt * sizeof *pw);
        if (pw == NULL) return gb_error_set(e, GB_E_NOMEM, "out of memory widening a ray");
        row->w   = pw;
        row->cap = cnt;
    }
    sc = len / sum;
    for (ix = ix0; ix <= ix1; ix++)
        for (iz = iz0; iz <= iz1; iz++) {
            double w = fresnel_w(ts, tr, gnd, ix * nz + iz, tsr, f);

            if (w > 0.0) {
                row->node[k] = ix * nz + iz;
                row->w[k]    = w * sc;
                k++;
            }
        }
    row->n   = k;
    row->len = len;
    return 0;
}
