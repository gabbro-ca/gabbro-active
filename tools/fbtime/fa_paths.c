/* the shortest-path solver beside the march: first-arrival times on the ground nodes as the shortest paths of a graph of straight edges, and each path as its Frechet row.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: shortest paths after Moser (1991), Geophysics 56(1):59-67,
 *     doi:10.1190/1.1442958, on the nodes of the march's grid; the
 *     offsets, the joins of a point off the nodes and the walk of a path
 *     ported from this repository's earlier fbtomo, PR #17.
 */
/* docs/specs/first-arrival-tomography-v1.md sect. 10. the earlier
 * fbtomo's graph was on cells of constant slowness, an edge on a cell
 * boundary taking the faster cell; this one is on the march's nodes,
 * and an edge, a join and a row read the slowness the march's start
 * reads (fa_corners, fa_in_ground), and a segment with a midpoint in a
 * pocket of air is refused by fa_ray's rule (fa_in_air), so the two
 * solvers see one model.
 * its offsets one way (dj from 0 to star, di from -star to star, gcd
 * 1, dj = 0 only for di = 1), each used both ways with its time kept at
 * the node it starts from, its joins of a point to the nodes within
 * star spacings and its walk of a path back through the predecessors
 * are the earlier code's. its heap held every relaxed (time, node)
 * and skipped the stale ones; this one holds each node once with its
 * place, so a thread's work is known before the run (fa_pwork_bytes),
 * and orders ties by node. the fill of the air (fa_fill) and the merge
 * of a row's shares (fa_shares) are fa_core's, the march's and the
 * rays' own. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "fa_paths.h"

enum { FP_FAR = 0, FP_BAND = 1, FP_DONE = 2 };

#define FP_ROOT (-1)    /* the predecessor of a node joined to the point */
#define FP_NONE (-2)    /* the predecessor of a node no path reaches */
#define FP_EDGE 1e-9    /* [spacings] the slack of a node on the edge of a point's star */

struct fa_pwork {
    int64_t        n;               /* the nodes the arrays hold */
    int            star;
    double        *dist;            /* [s] each node's time, HUGE_VAL unreached */
    int64_t       *pred;            /* the node before it on its path, FP_ROOT or FP_NONE */
    int64_t       *heap, *hpos;     /* the band, a heap keyed on (time, node) */
    unsigned char *flag;
    int64_t        nheap;
    double         sx, sz, tmax;    /* the last paths' point and largest time */
    int            ok;              /* 1 when the arrays hold the last paths */
};

static int grid_ok(const fa_grid *g)
{
    return g != NULL && g->nz >= 2 && g->nx >= 2 && g->nz <= INT64_MAX / g->nx &&
           g->dz > 0.0 && g->dx > 0.0 && isfinite(g->dz) && isfinite(g->dx) &&
           isfinite(g->oz) && isfinite(g->ox);
}

static int gcd(int a, int b)
{
    a = abs(a);
    b = abs(b);
    while (b != 0) {
        int r = a % b;

        a = b;
        b = r;
    }
    return a;
}

/* the offsets one way of a star, into oz and ox when they are given,
 * in the earlier code's order: their count, 0 for a star off 1 to
 * FA_STAR_MAX */
static int offsets(int star, int *oz, int *ox)
{
    int di, dj, k = 0;

    if (star < 1 || star > FA_STAR_MAX) return 0;
    for (dj = 0; dj <= star; dj++)
        for (di = -star; di <= star; di++) {
            if ((dj == 0 && di <= 0) || gcd(di, dj) != 1) continue;
            if (oz != NULL) {
                oz[k] = di;
                ox[k] = dj;
            }
            k++;
        }
    return k;
}

int64_t fa_pwork_bytes(const fa_grid *g, int star)
{
    if (!grid_ok(g) || offsets(star, NULL, NULL) == 0) return -1;
    return g->nz * g->nx * (int64_t)(sizeof(double) + 3 * sizeof(int64_t) + 1) +
           (int64_t)sizeof(fa_pwork);
}

int64_t fa_paths_bytes(const fa_grid *g, int star)
{
    int64_t side = 2 * star + 1, nh = offsets(star, NULL, NULL);

    if (!grid_ok(g) || nh == 0 || g->nz * g->nx > INT64_MAX / 8 / nh) return -1;
    return fa_pwork_bytes(g, star) + g->nz * g->nx * nh * (int64_t)sizeof(double) +
           (side * side + 2 * nh) * (int64_t)sizeof(int) + g->nx * (int64_t)sizeof(int64_t);
}

fa_pwork *fa_pwork_new(const fa_grid *g, int star)
{
    fa_pwork *w;
    size_t    n;

    if (!grid_ok(g) || offsets(star, NULL, NULL) == 0) return NULL;
    w = calloc(1, sizeof *w);
    if (w == NULL) return NULL;
    n       = (size_t)(g->nz * g->nx);
    w->n    = g->nz * g->nx;
    w->star = star;
    w->dist = malloc(n * sizeof *w->dist);
    w->pred = malloc(n * sizeof *w->pred);
    w->heap = malloc(n * sizeof *w->heap);
    w->hpos = malloc(n * sizeof *w->hpos);
    w->flag = malloc(n);
    if (!w->dist || !w->pred || !w->heap || !w->hpos || !w->flag) {
        fa_pwork_free(w);
        return NULL;
    }
    return w;
}

void fa_pwork_free(fa_pwork *w)
{
    if (w == NULL) return;
    free(w->dist);
    free(w->pred);
    free(w->heap);
    free(w->hpos);
    free(w->flag);
    free(w);
}

void fa_edgetab_init(fa_edgetab *et)
{
    memset(et, 0, sizeof *et);
}

void fa_edgetab_free(fa_edgetab *et)
{
    if (et == NULL) return;
    free(et->oz);
    free(et->ox);
    free(et->kmap);
    free(et->top);
    free(et->cost);
    fa_edgetab_init(et);
}

/* ---- a segment's time and its row ------------------------------------ */

static void node_xz(const fa_grid *g, int64_t i, double *x, double *z)
{
    *x = g->ox + (double)(i / g->nz) * g->dx;
    *z = g->oz + (double)(i % g->nz) * g->dz;
}

/* the time of the segment from (x0, z0) to (x1, z1): its length times
 * the mean slowness of its FA_NQ midpoints, each by fa_corners, the
 * arithmetic of the march's start (fa_core.c ray_time); -1 when a
 * midpoint has no ground about it */
static int seg_time(const fa_grid *g, const double *slo, const unsigned char *gnd,
                    double x0, double z0, double x1, double z1, double *t)
{
    double len = hypot(x1 - x0, z1 - z0), acc = 0.0;
    int    q;

    for (q = 0; q < FA_NQ; q++) {
        double  u = ((double)q + 0.5) / FA_NQ, wt[4], s = 0.0;
        int64_t node[4];
        int     k, m = fa_corners(g, gnd, x0 + u * (x1 - x0), z0 + u * (z1 - z0), node, wt);

        if (m == 0) return -1;
        for (k = 0; k < m; k++) s += wt[k] * slo[node[k]];
        acc += s;
    }
    *t = len * acc / FA_NQ;
    return 0;
}

/* 1 when the segment from (x0, z0) to (x1, z1) is in the ground: each
 * of its FA_NQ midpoints at or below the surface (fa_in_ground) and none
 * in a pocket of air below its column's first ground node (fa_in_air,
 * fa_ray's rule), so a path goes around a pocket as the march does */
static int seg_ok(const fa_grid *g, const fa_edgetab *et, double x0, double z0,
                  double x1, double z1)
{
    int q;

    if (!fa_in_ground(g, &et->sf, x0, z0, x1, z1)) return 0;
    for (q = 0; q < FA_NQ; q++) {
        double u = ((double)q + 0.5) / FA_NQ;

        if (fa_in_air(g, et->gnd, &et->sf, et->top, x0 + u * (x1 - x0), z0 + u * (z1 - z0)))
            return 0;
    }
    return 1;
}

/* the segment's derivative into b: its length over FA_NQ at each
 * midpoint, by fa_corners' weights, as seg_time reads it */
static int seg_row(fa_shares *b, const fa_grid *g, const unsigned char *gnd,
                   double x0, double z0, double x1, double z1)
{
    double len = hypot(x1 - x0, z1 - z0), c = len / FA_NQ;
    int    q;

    if (!(len > 0.0)) return 0;
    for (q = 0; q < FA_NQ; q++) {
        double  u = ((double)q + 0.5) / FA_NQ, wt[4];
        int64_t node[4];
        int     k, m = fa_corners(g, gnd, x0 + u * (x1 - x0), z0 + u * (z1 - z0), node, wt);

        for (k = 0; k < m; k++)
            if (fa_shares_push(b, node[k], c * wt[k]) != 0) return -1;
    }
    b->len += len;
    return 0;
}

/* ---- the edges ------------------------------------------------------- */

int fa_edges(const fa_grid *g, const double *slo, const unsigned char *gnd, const fa_surf *sf,
             int star, fa_edgetab *et, gb_error *e)
{
    int     nh = offsets(star, NULL, NULL), side = 2 * star + 1, k;
    int64_t n, ix, nedge = 0;

    if (!grid_ok(g))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    if (nh == 0)
        return gb_error_set(e, GB_E_USAGE, "the paths' star is 1 to %d, not %d", FA_STAR_MAX,
                            star);
    if (slo == NULL || gnd == NULL || sf == NULL || sf->zs == NULL ||
        (sf->np > 0 && (sf->px == NULL || sf->pe == NULL)))
        return gb_error_set(e, GB_E_USAGE, "the edges need the slowness, the ground and the "
                            "surface's depths");
    n = g->nz * g->nx;
    if (n > INT64_MAX / 8 / nh)
        return gb_error_set(e, GB_E_RANGE, "a grid of %lld nodes is too large for the edges",
                            (long long)n);
    if (et->cost == NULL || et->n != n || et->nx != g->nx || et->star != star) {
        fa_edgetab_free(et);
        et->oz   = malloc((size_t)nh * sizeof *et->oz);
        et->ox   = malloc((size_t)nh * sizeof *et->ox);
        et->kmap = malloc((size_t)(side * side) * sizeof *et->kmap);
        et->top  = malloc((size_t)g->nx * sizeof *et->top);
        et->cost = malloc((size_t)n * (size_t)nh * sizeof *et->cost);
        if (!et->oz || !et->ox || !et->kmap || !et->top || !et->cost) {
            fa_edgetab_free(et);
            return gb_error_set(e, GB_E_NOMEM, "out of memory for the edges, %lld nodes by %d "
                                "offsets", (long long)n, nh);
        }
        offsets(star, et->oz, et->ox);
        for (k = 0; k < side * side; k++) et->kmap[k] = -1;
        for (k = 0; k < nh; k++) et->kmap[(et->oz[k] + star) * side + et->ox[k] + star] = k;
        et->star = star;
        et->nh   = nh;
        et->n    = n;
        et->nx   = g->nx;
    }
    et->slo = slo;
    et->gnd = gnd;
    et->sf  = *sf;
    for (ix = 0; ix < g->nx; ix++) {
        int64_t iz = 0;

        while (iz < g->nz && !gnd[ix * g->nz + iz]) iz++;
        et->top[ix] = iz < g->nz ? iz : -1;
    }

    /* each node's edges from it, its own entries, so the columns run in
     * parallel and the bytes are the same at any thread count */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:nedge)
#endif
    for (ix = 0; ix < g->nx; ix++) {
        int64_t iz;

        for (iz = 0; iz < g->nz; iz++) {
            int64_t i = ix * g->nz + iz;
            double *c = et->cost + (size_t)i * (size_t)nh, x0, z0;
            int     q;

            node_xz(g, i, &x0, &z0);
            for (q = 0; q < nh; q++) {
                int64_t jz = iz + et->oz[q], jx = ix + et->ox[q], j;
                double  x1, z1;

                c[q] = HUGE_VAL;
                if (!gnd[i] || jz < 0 || jz >= g->nz || jx >= g->nx) continue;
                j = jx * g->nz + jz;
                if (!gnd[j]) continue;
                node_xz(g, j, &x1, &z1);
                if (!seg_ok(g, et, x0, z0, x1, z1) ||
                    seg_time(g, slo, gnd, x0, z0, x1, z1, &c[q]) != 0) {
                    c[q] = HUGE_VAL;
                    continue;
                }
                nedge++;
            }
        }
    }
    et->nedge = nedge;
    return 0;
}

/* ---- the heap, keyed on (time, node) --------------------------------- */

static int before(const fa_pwork *w, int64_t a, int64_t b)
{
    return w->dist[a] < w->dist[b] || (w->dist[a] == w->dist[b] && a < b);
}

static void heap_swap(fa_pwork *w, int64_t a, int64_t b)
{
    int64_t na = w->heap[a], nb = w->heap[b];

    w->heap[a] = nb; w->hpos[nb] = a;
    w->heap[b] = na; w->hpos[na] = b;
}

static void heap_up(fa_pwork *w, int64_t p)
{
    while (p > 0) {
        int64_t q = (p - 1) / 2;

        if (!before(w, w->heap[p], w->heap[q])) break;
        heap_swap(w, p, q);
        p = q;
    }
}

static void heap_down(fa_pwork *w, int64_t p)
{
    for (;;) {
        int64_t l = 2 * p + 1, r = l + 1, m = p;

        if (l < w->nheap && before(w, w->heap[l], w->heap[m])) m = l;
        if (r < w->nheap && before(w, w->heap[r], w->heap[m])) m = r;
        if (m == p) break;
        heap_swap(w, p, m);
        p = m;
    }
}

/* node i's time lowered to d by the path from pred: into the band, or
 * moved up in it */
static void relax(fa_pwork *w, int64_t i, double d, int64_t pred)
{
    w->dist[i] = d;
    w->pred[i] = pred;
    if (w->flag[i] == FP_FAR) {
        w->flag[i]        = FP_BAND;
        w->heap[w->nheap] = i;
        w->hpos[i]        = w->nheap;
        w->nheap++;
    }
    heap_up(w, w->hpos[i]);
}

static int64_t heap_pop(fa_pwork *w)
{
    int64_t top = w->heap[0];

    w->nheap--;
    if (w->nheap > 0) {
        w->heap[0]          = w->heap[w->nheap];
        w->hpos[w->heap[0]] = 0;
        heap_down(w, 0);
    }
    w->hpos[top] = -1;
    return top;
}

/* ---- the paths -------------------------------------------------------- */

/* the node range of an axis within star spacings of the point p (in
 * nodes from the axis's first), held to the axis */
static void star_span(double p, int star, int64_t n, int64_t *lo, int64_t *hi)
{
    double a = ceil(p - (double)star - FP_EDGE), b = floor(p + (double)star + FP_EDGE);

    if (!(a > 0.0)) a = 0.0;
    if (a > (double)(n - 1)) a = (double)(n - 1);
    if (!(b > 0.0)) b = 0.0;
    if (b > (double)(n - 1)) b = (double)(n - 1);
    *lo = (int64_t)a;
    *hi = (int64_t)b;
}

static int tables_ok(const fa_grid *g, const fa_edgetab *et, const fa_pwork *w)
{
    return grid_ok(g) && et != NULL && et->cost != NULL && et->n == g->nz * g->nx &&
           et->nx == g->nx && w != NULL && w->n == et->n && w->star == et->star;
}

/* a node the paths reached, its time final, for fa_fill */
static int reached(unsigned char f)
{
    return f == FP_DONE;
}

int fa_paths(const fa_grid *g, const fa_edgetab *et, double sx, double sz, fa_pwork *w,
             double *t, gb_error *e)
{
    int64_t nz, nx, n, i, ix, iz, ix0, ix1, iz0, iz1, nroot = 0;
    double  u, v;
    int     k;

    if (!grid_ok(g))
        return gb_error_set(e, GB_E_USAGE, "the grid needs two nodes or more on each axis, "
                            "spacings above zero and finite origins");
    if (!tables_ok(g, et, w))
        return gb_error_set(e, GB_E_USAGE, "the paths' edges and work are for another grid or "
                            "star");
    w->ok = 0;
    nz    = g->nz;
    nx    = g->nx;
    n     = nz * nx;
    u     = (sx - g->ox) / g->dx;
    v     = (sz - g->oz) / g->dz;
    if (!(u >= -FP_EDGE && u <= (double)(nx - 1) + FP_EDGE &&
          v >= -FP_EDGE && v <= (double)(nz - 1) + FP_EDGE))
        return gb_error_set(e, GB_E_RANGE, "the source at x = %g m, depth %g m, lies off "
                            "the grid", sx, sz);
    for (i = 0; i < n; i++) {
        w->dist[i] = HUGE_VAL;
        w->pred[i] = FP_NONE;
        w->flag[i] = FP_FAR;
        w->hpos[i] = -1;
    }
    w->nheap = 0;

    /* the joins: every ground node within the star whose segment from
     * the point is in the ground, in index order */
    star_span(u, et->star, nx, &ix0, &ix1);
    star_span(v, et->star, nz, &iz0, &iz1);
    for (ix = ix0; ix <= ix1; ix++)
        for (iz = iz0; iz <= iz1; iz++) {
            double x, z, tj;

            i = ix * nz + iz;
            node_xz(g, i, &x, &z);
            if (!et->gnd[i] || !seg_ok(g, et, sx, sz, x, z) ||
                seg_time(g, et->slo, et->gnd, sx, sz, x, z, &tj) != 0 || !(tj < w->dist[i]))
                continue;
            relax(w, i, tj, FP_ROOT);
            nroot++;
        }
    if (nroot == 0)
        return gb_error_set(e, GB_E_RANGE, "no ground node within star=%d node spacings of the "
                            "source at x = %g m, depth %g m, is reached by a straight line "
                            "through the ground", et->star, sx, sz);

    /* Dijkstra's: the earliest node of the band is final, and each edge
     * from it, either way, lowers its other end where it is earlier */
    while (w->nheap > 0) {
        int64_t p = heap_pop(w);

        w->flag[p] = FP_DONE;
        iz         = p % nz;
        ix         = p / nz;
        for (k = 0; k < et->nh; k++) {
            int sgn;

            for (sgn = 1; sgn >= -1; sgn -= 2) {
                int64_t jz = iz + sgn * et->oz[k], jx = ix + sgn * et->ox[k], j;
                double  c, d;

                if (jz < 0 || jz >= nz || jx < 0 || jx >= nx) continue;
                j = jx * nz + jz;
                if (w->flag[j] == FP_DONE || !et->gnd[j]) continue;
                c = et->cost[(size_t)(sgn > 0 ? p : j) * (size_t)et->nh + (size_t)k];
                if (!(c < HUGE_VAL)) continue;
                d = w->dist[p] + c;
                if (d < w->dist[j]) relax(w, j, d, p);
            }
        }
    }

    /* the paths' times, and the air filled as the march fills it */
    for (i = 0; i < n; i++) t[i] = w->dist[i];
    w->tmax = fa_fill(g, et->gnd, w->flag, reached, t);
    w->sx = sx;
    w->sz = sz;
    w->ok = 1;
    return 0;
}

/* the receiver's best join: its time, and in *best the node it comes
 * from, FP_ROOT for the direct segment, FP_NONE when none reaches it */
static double best_join(const fa_grid *g, const fa_edgetab *et, const fa_pwork *w,
                        double rx, double rz, int64_t *best)
{
    double  t = HUGE_VAL, u = (rx - g->ox) / g->dx, v = (rz - g->oz) / g->dz, tj;
    int64_t ix, iz, ix0, ix1, iz0, iz1;

    *best = FP_NONE;
    star_span(u, et->star, g->nx, &ix0, &ix1);
    star_span(v, et->star, g->nz, &iz0, &iz1);
    for (ix = ix0; ix <= ix1; ix++)
        for (iz = iz0; iz <= iz1; iz++) {
            int64_t i = ix * g->nz + iz;
            double  x, z;

            if (!(w->dist[i] < t)) continue;
            node_xz(g, i, &x, &z);
            if (!seg_ok(g, et, x, z, rx, rz) ||
                seg_time(g, et->slo, et->gnd, x, z, rx, rz, &tj) != 0 || !(w->dist[i] + tj < t))
                continue;
            t     = w->dist[i] + tj;
            *best = i;
        }
    if (fabs(rx - w->sx) <= ((double)et->star + FP_EDGE) * g->dx &&
        fabs(rz - w->sz) <= ((double)et->star + FP_EDGE) * g->dz &&
        seg_ok(g, et, w->sx, w->sz, rx, rz) &&
        seg_time(g, et->slo, et->gnd, w->sx, w->sz, rx, rz, &tj) == 0 && tj <= t) {
        t     = tj;
        *best = FP_ROOT;
    }
    return t;
}

double fa_path_time(const fa_grid *g, const fa_edgetab *et, const fa_pwork *w,
                    double rx, double rz)
{
    int64_t best;
    double  t;

    if (!tables_ok(g, et, w) || !w->ok || !isfinite(rx) || !isfinite(rz)) return NAN;
    t = best_join(g, et, w, rx, rz, &best);
    return best == FP_NONE ? w->tmax : t;
}

int fa_path_ray(const fa_grid *g, const fa_edgetab *et, const fa_pwork *w, double rx, double rz,
                fa_row *row, gb_error *e)
{
    fa_shares b;
    int64_t   best, p;
    double    x0, z0, x1, z1;
    int       rc = 0, side;

    if (!tables_ok(g, et, w) || !w->ok)
        return gb_error_set(e, GB_E_USAGE, "the paths' work holds no paths of this grid to "
                            "trace");
    if (!isfinite(rx) || !isfinite(rz))
        return gb_error_set(e, GB_E_RANGE, "a path to x = %g m, depth %g m, has an end not "
                            "finite", rx, rz);
    /* back 0: every share kept apart, each node's summed in the path's
     * order by fa_shares_row */
    memset(&b, 0, sizeof b);
    row->n      = 0;
    row->len    = 0.0;
    row->failed = 0;
    side        = 2 * et->star + 1;
    best_join(g, et, w, rx, rz, &best);
    if (best == FP_NONE) {
        rc          = fa_shares_line(&b, g, et->gnd, rx, rz, w->sx, w->sz,
                                     0.5 * (g->dz < g->dx ? g->dz : g->dx));
        row->failed = 1;
    } else if (best == FP_ROOT) {
        rc = seg_row(&b, g, et->gnd, w->sx, w->sz, rx, rz);
    } else {
        /* the join to the receiver, the edges back through the
         * predecessors, each the way its time was taken, and the join
         * from the point */
        node_xz(g, best, &x0, &z0);
        rc = seg_row(&b, g, et->gnd, x0, z0, rx, rz);
        for (p = best; rc == 0 && w->pred[p] >= 0; p = w->pred[p]) {
            int64_t q  = w->pred[p], from = q, to = p;
            int64_t ez = p % g->nz - q % g->nz, ex = p / g->nz - q / g->nz;
            int     k  = et->kmap[(ez + et->star) * side + ex + et->star];

            if (k < 0) {
                from = p;
                to   = q;
            }
            node_xz(g, from, &x0, &z0);
            node_xz(g, to, &x1, &z1);
            rc = seg_row(&b, g, et->gnd, x0, z0, x1, z1);
        }
        if (rc == 0) {
            node_xz(g, p, &x1, &z1);
            rc = seg_row(&b, g, et->gnd, w->sx, w->sz, x1, z1);
        }
    }
    if (rc == 0) rc = fa_shares_row(row, &b);
    fa_shares_free(&b);
    if (rc != 0) return gb_error_set(e, GB_E_NOMEM, "out of memory tracing a path");
    return 0;
}
