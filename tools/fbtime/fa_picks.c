/* a pick table's rows, its stations placed in the solver's grid, and its distinct sources, for the tomography tools.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 */
#include <math.h>
#include <stdlib.h>

#include "fa_picks.h"

#define EDGE 1e-9       /* [spacings] the slack of a station on an edge or the surface */

/* a row's point, for the sort that finds the distinct ones */
typedef struct {
    double  x, z;
    int64_t row;
} pkey;

/* by position, then depth, then row, so each point's first row leads
 * its run whatever qsort does with ties. */
static int by_point(const void *pa, const void *pb)
{
    const pkey *a = pa;
    const pkey *b = pb;

    if (a->x < b->x) return -1;
    if (a->x > b->x) return 1;
    if (a->z < b->z) return -1;
    if (a->z > b->z) return 1;
    return (a->row > b->row) - (a->row < b->row);
}

int fa_pick_tcol(int64_t n1)
{
    return n1 == 3 ? 2 : n1 == 4 ? 3 : n1 == 6 || n1 == 7 ? 5 : -1;
}

void fa_pick_get(const double *r, int64_t n1, fa_pick *pk)
{
    int wide = n1 >= 6;

    pk->xs   = r[0];
    pk->es   = wide ? r[1] : NAN;
    pk->xr   = wide ? r[2] : r[1];
    pk->er   = wide ? r[3] : NAN;
    pk->dist = n1 == 3 ? fabs(r[1] - r[0]) : wide ? r[4] : r[2];
    pk->t    = r[fa_pick_tcol(n1)];
    pk->sig  = n1 == 7 ? r[6] : NAN;
}

int fa_place(const fa_grid *g, const fa_surf *sf, double x, double el, double lift,
             double *z, double *zx)
{
    double u  = (x - g->ox) / g->dx, zg;
    double zb = g->oz + (double)(g->nz - 1) * g->dz;

    *zx = NAN;
    if (!(u >= -EDGE && u <= (double)(g->nx - 1) + EDGE)) return FA_PLACE_OFF;
    *zx = fa_surface(g, sf, x);
    if (isnan(*zx)) return FA_PLACE_NOSURF;
    if (isnan(el)) {
        *z = *zx;
        return FA_PLACE_OK;
    }
    zg = -el;
    if (zg < *zx - EDGE * g->dz) {
        if (lift > 0.0 && zg >= *zx - lift - EDGE * g->dz) {
            *z = *zx;
            return FA_PLACE_MOVED;
        }
        return FA_PLACE_AIR;
    }
    if (zg > zb + EDGE * g->dz) return FA_PLACE_BELOW;
    *z = zg;
    return FA_PLACE_OK;
}

int64_t fa_sources(const double *x, const double *z, int64_t n, int64_t *src)
{
    pkey    *key = malloc((size_t)(n > 0 ? n : 1) * sizeof *key);
    int64_t *gid = malloc((size_t)(n > 0 ? n : 1) * sizeof *gid);
    int64_t *map = malloc((size_t)(n > 0 ? n : 1) * sizeof *map);
    int64_t  i, j, k, nsrc = 0;

    if (key == NULL || gid == NULL || map == NULL) {
        free(key);
        free(gid);
        free(map);
        return -1;
    }
    for (i = 0; i < n; i++) {
        key[i].x   = x[i];
        key[i].z   = z[i];
        key[i].row = i;
    }

    /* runs of the sort, each named by its first row, then renumbered
     * by a pass over the rows */
    qsort(key, (size_t)n, sizeof *key, by_point);
    for (i = 0, k = 0; i < n; i = j, k++) {
        for (j = i + 1; j < n && key[j].x == key[i].x && key[j].z == key[i].z; j++) {}
        for (; i < j; i++) gid[key[i].row] = k;
        map[k] = -1;
    }
    for (i = 0; i < n; i++) {
        if (map[gid[i]] < 0) map[gid[i]] = nsrc++;
        src[i] = map[gid[i]];
    }
    free(key);
    free(gid);
    free(map);
    return nsrc;
}
