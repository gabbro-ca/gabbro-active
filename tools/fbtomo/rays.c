/* fbtomo's forward problem: shortest paths on a grid of constant cells and the ray of every pick.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: implements a published method, see docs/specs/first-arrival-tomography-v1.md
 * Algorithm: Moser (1991), the shortest-path method.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "fbtomo.h"

#define EPS 1e-9
#define NONE (-2)               /* a node the paths have not reached */
#define ROOT (-1)               /* a node joined to the source */

static int gcd_of(int a, int b)
{
    a = abs(a);
    b = abs(b);
    while (b) {
        int t = a % b;

        a = b;
        b = t;
    }
    return a;
}

static int by_value(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;

    return (x > y) - (x < y);
}

/* the pieces of the segment from (z0, x0) to (z1, x1), in grid index
 * units, into out[cap]: the segment is cut at every grid line it
 * crosses, and a segment that lies on a line has a cell to each side. */
static int pieces_of(const fbt_grid *g, double z0, double x0, double z1, double x1, double *cut, fbt_piece *out)
{
    double dz = z1 - z0, dx = x1 - x0;
    double length = sqrt(dz * g->dz * dz * g->dz + dx * g->dx * dx * g->dx);
    int    onz = fabs(dz) < EPS && fabs(z0 - floor(z0 + 0.5)) < EPS;
    int    onx = fabs(dx) < EPS && fabs(x0 - floor(x0 + 0.5)) < EPS;
    int    nc = 0, n = 0, i;

    if (length <= 0.0) return 0;
    cut[nc++] = 0.0;
    cut[nc++] = 1.0;
    if (fabs(dz) >= EPS) {
        double lo = z0 < z1 ? z0 : z1, hi = z0 < z1 ? z1 : z0, v;

        for (v = floor(lo) + 1.0; v < hi - EPS; v += 1.0)
            if (v > lo + EPS) cut[nc++] = (v - z0) / dz;
    }
    if (fabs(dx) >= EPS) {
        double lo = x0 < x1 ? x0 : x1, hi = x0 < x1 ? x1 : x0, v;

        for (v = floor(lo) + 1.0; v < hi - EPS; v += 1.0)
            if (v > lo + EPS) cut[nc++] = (v - x0) / dx;
    }
    qsort(cut, (size_t)nc, sizeof *cut, by_value);
    for (i = 0; i + 1 < nc; i++) {
        double    w = cut[i + 1] - cut[i], tm = 0.5 * (cut[i] + cut[i + 1]);
        fbt_piece p;

        if (w < EPS) continue;
        p.two = 0;
        p.az  = (int)floor(z0 + tm * dz);
        p.ax  = (int)floor(x0 + tm * dx);
        p.bz  = p.az;
        p.bx  = p.ax;
        p.len = w * length;
        if (onz) {
            p.two = 1;
            p.bz  = (int)floor(z0 + 0.5);
            p.az  = p.bz - 1;
        } else if (onx) {
            p.two = 1;
            p.bx  = (int)floor(x0 + 0.5);
            p.ax  = p.bx - 1;
        }
        out[n++] = p;
    }
    return n;
}

int fbt_grid_init(fbt_grid *g, int star)
{
    int     r = star, di, dj, k = 0, np = 0, side = 2 * r + 1;
    double *cut;

    g->star  = r;
    g->ofz   = malloc((size_t)(side * side) * sizeof *g->ofz);
    g->ofx   = malloc((size_t)(side * side) * sizeof *g->ofx);
    g->kmap  = malloc((size_t)(side * side) * sizeof *g->kmap);
    g->first = malloc((size_t)(side * side + 1) * sizeof *g->first);
    g->piece = malloc((size_t)(side * side) * (size_t)(2 * r + 2) * sizeof *g->piece);
    cut      = malloc((size_t)(2 * r + 4) * sizeof *cut);
    if (!g->ofz || !g->ofx || !g->kmap || !g->first || !g->piece || !cut) {
        free(cut);
        return -1;
    }
    for (di = 0; di < side * side; di++) g->kmap[di] = -1;
    for (dj = 0; dj <= r; dj++)
        for (di = -r; di <= r; di++) {
            if (dj == 0 && di <= 0) continue;
            if (gcd_of(di, dj) != 1) continue;
            g->ofz[k]   = di;
            g->ofx[k]   = dj;
            g->kmap[(di + r) * side + dj + r] = k;
            g->first[k] = np;
            np += pieces_of(g, 0.0, 0.0, (double)di, (double)dj, cut, g->piece + np);
            k++;
        }
    g->first[k] = np;
    g->nhalf    = k;
    free(cut);
    return 0;
}

void fbt_grid_free(fbt_grid *g)
{
    free(g->ofz);
    free(g->ofx);
    free(g->kmap);
    free(g->first);
    free(g->piece);
    free(g->ground);
    memset(g, 0, sizeof *g);
}

/* the slowness of cell (iz, ix), infinite outside the ground */
static double slow_of(const fbt_grid *g, const double *s, int iz, int ix)
{
    int c;

    if (iz < 0 || ix < 0 || iz >= g->nz || ix >= g->nx) return HUGE_VAL;
    c = ix * g->nz + iz;
    return g->ground[c] ? s[c] : HUGE_VAL;
}

/* the cell a piece at node (iz, ix) takes, the faster of two on a
 * boundary, and its slowness */
static double piece_cell(const fbt_grid *g, const double *s, const fbt_piece *p, int iz, int ix, int *cell)
{
    double a = slow_of(g, s, iz + p->az, ix + p->ax);
    int    z = iz + p->az, x = ix + p->ax;

    if (p->two) {
        double b = slow_of(g, s, iz + p->bz, ix + p->bx);

        if (b < a) {
            a = b;
            z = iz + p->bz;
            x = ix + p->bx;
        }
    }
    *cell = x * g->nz + z;
    return a;
}

typedef struct {
    double d;
    int    n;
} item;

typedef struct {
    item  *v;
    size_t n, cap;
} heap;

static int push(heap *h, double d, int n)
{
    size_t i;

    if (h->n == h->cap) {
        size_t cap = h->cap ? 2 * h->cap : 1024;
        item  *v   = realloc(h->v, cap * sizeof *v);

        if (v == NULL) return -1;
        h->v   = v;
        h->cap = cap;
    }
    for (i = h->n++; i > 0 && h->v[(i - 1) / 2].d > d; i = (i - 1) / 2) h->v[i] = h->v[(i - 1) / 2];
    h->v[i].d = d;
    h->v[i].n = n;
    return 0;
}

static item pop(heap *h)
{
    item   top = h->v[0], last = h->v[--h->n];
    size_t i = 0, c;

    while ((c = 2 * i + 1) < h->n) {
        if (c + 1 < h->n && h->v[c + 1].d < h->v[c].d) c++;
        if (h->v[c].d >= last.d) break;
        h->v[i] = h->v[c];
        i       = c;
    }
    h->v[i] = last;
    return top;
}

/* work space of one forward run */
typedef struct {
    double    *cut, *len, *dist;
    int       *pred, *mark;
    int       *touch;
    fbt_piece *join;
    int        ntouch;
    heap       h;
} work;

/* the time of the straight join of two points */
static double join_time(const fbt_grid *g, const double *s, work *w, double z0, double x0, double z1, double x1)
{
    int    n = pieces_of(g, z0, x0, z1, x1, w->cut, w->join), i, cell;
    double t = 0.0;

    for (i = 0; i < n; i++) t += w->join[i].len * piece_cell(g, s, w->join + i, 0, 0, &cell);
    return t;
}

/* add the pieces at node (iz, ix) to the ray's lengths */
static void ray_add(const fbt_grid *g, const double *s, work *w, const fbt_piece *p, int n, int iz, int ix)
{
    int i, cell;

    for (i = 0; i < n; i++) {
        double sl = piece_cell(g, s, p + i, iz, ix, &cell);

        if (!isfinite(sl)) continue;
        if (w->len[cell] == 0.0) w->touch[w->ntouch++] = cell;
        w->len[cell] += p[i].len * sl;
    }
}

/* the nodes within star cells of a point */
static void near_of(const fbt_grid *g, double z, double x, int *z0, int *z1, int *x0, int *x1)
{
    *z0 = (int)ceil(z - g->star - EPS);
    *z1 = (int)floor(z + g->star + EPS);
    *x0 = (int)ceil(x - g->star - EPS);
    *x1 = (int)floor(x + g->star + EPS);
    if (*z0 < 0) *z0 = 0;
    if (*x0 < 0) *x0 = 0;
    if (*z1 > g->nz) *z1 = g->nz;
    if (*x1 > g->nx) *x1 = g->nx;
}

/* Dijkstra's paths from the point (z, x) to every node */
static int paths_from(const fbt_grid *g, const double *s, const double *wt, work *w, double z, double x)
{
    int nzn = g->nz + 1, nn = nzn * (g->nx + 1), i, j, k, z0, z1, x0, x1;

    for (i = 0; i < nn; i++) {
        w->dist[i] = HUGE_VAL;
        w->pred[i] = NONE;
    }
    w->h.n = 0;
    near_of(g, z, x, &z0, &z1, &x0, &x1);
    for (j = x0; j <= x1; j++)
        for (i = z0; i <= z1; i++) {
            double t = join_time(g, s, w, z, x, (double)i, (double)j);
            int    u = j * nzn + i;

            if (!isfinite(t)) continue;
            w->dist[u] = t;
            w->pred[u] = ROOT;
            if (push(&w->h, t, u) != 0) return -1;
        }
    while (w->h.n > 0) {
        item top = pop(&w->h);
        int  u = top.n, iz = u % nzn, ix = u / nzn;

        if (top.d > w->dist[u]) continue;
        for (k = 0; k < g->nhalf; k++) {
            int sign;

            for (sign = 1; sign >= -1; sign -= 2) {
                int    vz = iz + sign * g->ofz[k], vx = ix + sign * g->ofx[k], v;
                double d;

                if (vz < 0 || vx < 0 || vz > g->nz || vx > g->nx) continue;
                v = vx * nzn + vz;
                d = top.d + wt[(size_t)(sign > 0 ? u : v) * (size_t)g->nhalf + (size_t)k];
                if (d < w->dist[v]) {
                    w->dist[v] = d;
                    w->pred[v] = u;
                    if (push(&w->h, d, v) != 0) return -1;
                }
            }
        }
    }
    return 0;
}

/* every edge's time in the slowness s */
static void edge_times(const fbt_grid *g, const double *s, double *wt)
{
    int nzn = g->nz + 1, ix, iz, k, i, cell;

    for (ix = 0; ix <= g->nx; ix++)
        for (iz = 0; iz <= g->nz; iz++)
            for (k = 0; k < g->nhalf; k++) {
                double t = 0.0;

                for (i = g->first[k]; i < g->first[k + 1] && isfinite(t); i++)
                    t += g->piece[i].len * piece_cell(g, s, g->piece + i, iz, ix, &cell);
                wt[(size_t)(ix * nzn + iz) * (size_t)g->nhalf + (size_t)k] = t;
            }
}

static int rays_put(fbt_rays *r, int pick, work *w)
{
    int i;

    if (r->nnz + w->ntouch > r->cap) {
        int64_t  cap = 2 * (r->nnz + w->ntouch) + 4096;
        int32_t *col = realloc(r->col, (size_t)cap * sizeof *col);
        double  *val;

        if (col == NULL) return -1;
        r->col = col;
        val    = realloc(r->val, (size_t)cap * sizeof *val);
        if (val == NULL) return -1;
        r->val = val;
        r->cap = cap;
    }
    r->start[pick] = r->nnz;
    for (i = 0; i < w->ntouch; i++) {
        r->col[r->nnz] = w->touch[i];
        r->val[r->nnz] = w->len[w->touch[i]];
        r->nnz++;
    }
    r->end[pick] = r->nnz;
    return 0;
}

void fbt_rays_free(fbt_rays *r)
{
    free(r->start);
    free(r->end);
    free(r->col);
    free(r->val);
    memset(r, 0, sizeof *r);
}

int fbt_forward(const fbt_grid *g, const double *s, const fbt_picks *p, double *tp, fbt_rays *rays, int *bad)
{
    int     nzn = g->nz + 1, ncell = g->nz * g->nx, side = 2 * g->star + 1;
    size_t  nn = (size_t)nzn * (size_t)(g->nx + 1), big = (size_t)(8 * g->star + 16);
    double *wt;
    work    w;
    int     is, q, rc = -1;

    memset(&w, 0, sizeof w);
    *bad    = -1;
    wt      = malloc(nn * (size_t)g->nhalf * sizeof *wt);
    w.cut   = malloc(big * sizeof *w.cut);
    w.join  = malloc(big * sizeof *w.join);
    w.dist  = malloc(nn * sizeof *w.dist);
    w.pred  = malloc(nn * sizeof *w.pred);
    w.len   = calloc((size_t)ncell, sizeof *w.len);
    w.touch = malloc((size_t)ncell * sizeof *w.touch);
    if (!wt || !w.cut || !w.join || !w.dist || !w.pred || !w.len || !w.touch) goto done;
    if (rays != NULL) {
        if (rays->start == NULL) {
            rays->start = malloc((size_t)p->n * sizeof *rays->start);
            rays->end   = malloc((size_t)p->n * sizeof *rays->end);
            if (!rays->start || !rays->end) goto done;
        }
        rays->nnz = 0;
    }
    edge_times(g, s, wt);
    for (is = 0; is < p->nsrc; is++) {
        double zs = p->sz[is], xs = p->sx[is];

        if (paths_from(g, s, wt, &w, zs, xs) != 0) goto done;
        for (q = p->first[is]; q < p->first[is + 1]; q++) {
            int    pick = p->order[q], r = p->rec[pick], best = -1, i, j, z0, z1, x0, x1, u;
            double zr = p->rz[r], xr = p->rx[r], t = HUGE_VAL;

            near_of(g, zr, xr, &z0, &z1, &x0, &x1);
            for (j = x0; j <= x1; j++)
                for (i = z0; i <= z1; i++) {
                    double v;

                    u = j * nzn + i;
                    if (!(w.dist[u] < t)) continue;
                    v = w.dist[u] + join_time(g, s, &w, (double)i, (double)j, zr, xr);
                    if (v < t) {
                        t    = v;
                        best = u;
                    }
                }
            if (fabs(zs - zr) <= g->star && fabs(xs - xr) <= g->star) {
                double v = join_time(g, s, &w, zs, xs, zr, xr);

                if (v <= t) {
                    t    = v;
                    best = -1;
                }
            }
            if (!isfinite(t)) {
                *bad = pick;
                goto done;
            }
            tp[pick] = t;
            if (rays == NULL) continue;
            w.ntouch = 0;
            if (best < 0) {
                int n = pieces_of(g, zs, xs, zr, xr, w.cut, w.join);

                ray_add(g, s, &w, w.join, n, 0, 0);
            } else {
                int n = pieces_of(g, (double)(best % nzn), (double)(best / nzn), zr, xr, w.cut, w.join);

                ray_add(g, s, &w, w.join, n, 0, 0);
                for (u = best; w.pred[u] >= 0; u = w.pred[u]) {
                    int v = w.pred[u];
                    int ez = u % nzn - v % nzn, ex = u / nzn - v / nzn;
                    int k = g->kmap[(ez + g->star) * side + ex + g->star];
                    int from = v;

                    if (k < 0) {
                        k    = g->kmap[(g->star - ez) * side + g->star - ex];
                        from = u;
                    }
                    ray_add(g, s, &w, g->piece + g->first[k], g->first[k + 1] - g->first[k], from % nzn, from / nzn);
                }
                n = pieces_of(g, zs, xs, (double)(u % nzn), (double)(u / nzn), w.cut, w.join);
                ray_add(g, s, &w, w.join, n, 0, 0);
            }
            if (rays_put(rays, pick, &w) != 0) goto done;
            for (i = 0; i < w.ntouch; i++) w.len[w.touch[i]] = 0.0;
        }
    }
    rc = 0;
done:
    free(wt);
    free(w.cut);
    free(w.join);
    free(w.dist);
    free(w.pred);
    free(w.len);
    free(w.touch);
    free(w.h.v);
    return rc;
}
