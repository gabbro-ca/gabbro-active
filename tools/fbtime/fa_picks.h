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
/* docs/specs/first-arrival-tomography-v1.md sect. 1, 2, 5 and 11. plain
 * C99, no file calls: gbfbtime and gbfbtomo read a pick table's rows,
 * place their stations and number their sources the same way, each
 * printing its own refusals, and include it as "../fbtime/fa_picks.h". */
#ifndef ACT_FA_PICKS_H
#define ACT_FA_PICKS_H

#include <stdint.h>

#include "fa_core.h"

/* a row of a pick table (sect. 1 and 11) */
typedef struct {
    double xs, es, xr, er;  /* [m] the stations' x and elevations, NaN for none: on the surface */
    double dist, t, sig;    /* [m, s, s] the distance column, the time, its uncertainty (NaN but for n1 = 7) */
} fa_pick;

/* the time's column of a table of n1 columns: 2 for n1 = 3 (xs, xr,
 * time), 3 for n1 = 4 (xs, xr, distance, time), 5 for n1 = 6 (xs, es,
 * xr, er, distance, time) and n1 = 7 (the same and the time's
 * uncertainty); -1 for any other n1. */
int fa_pick_tcol(int64_t n1);

/* row r of a table of n1 columns, a form fa_pick_tcol takes: n1 = 3
 * and 4 have no elevation, and n1 = 3 no distance column, its distance
 * |xr - xs|. */
void fa_pick_get(const double *r, int64_t n1, fa_pick *pk);

/* what fa_place found */
enum {
    FA_PLACE_OK      = 0,   /* on the surface or below it, as given */
    FA_PLACE_MOVED   = 1,   /* above the surface by at most lift, put on it */
    FA_PLACE_OFF     = 2,   /* x outside the grid's x range */
    FA_PLACE_NOSURF  = 3,   /* over a column with no ground */
    FA_PLACE_AIR     = 4,   /* above the surface by more than lift */
    FA_PLACE_BELOW   = 5    /* below the grid's last row */
};

/* the depth *z of a station at x of elevation el in the grid g, sf its
 * surface (fa_surf): a NaN elevation puts it on the surface, fa_surface
 * at x (the profile itself when sf has one), and an elevation
 * above the surface by more than a billionth of d1 is in the air,
 * unless it is above it by at most lift metres, when it is put on the
 * surface (FA_PLACE_MOVED). *zx is the surface's depth at x, NaN where
 * there is none. *z is set for FA_PLACE_OK and FA_PLACE_MOVED only. */
int fa_place(const fa_grid *g, const fa_surf *sf, double x, double el, double lift,
             double *z, double *zx);

/* the distinct points (x[i], z[i]) of n rows numbered in the order they
 * first appear: src[i] the number of row i's point. the count, or -1
 * when out of memory. */
int64_t fa_sources(const double *x, const double *z, int64_t n, int64_t *src);

#endif /* ACT_FA_PICKS_H */
