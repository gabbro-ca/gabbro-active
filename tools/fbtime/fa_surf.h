/* the line's surface for the tomography tools, read from surface=: a profile of (distance, elevation) rows or a geometry station table.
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
/* docs/specs/first-arrival-tomography-v1.md sect. 9. gbfbtime and
 * gbfbtomo read surface= the same way, each naming itself in its
 * refusals, and include it as "../fbtime/fa_surf.h". the geometry
 * table's form (s in column 3, z in column 2, the line's four keys)
 * is the topo= of this repository's earlier fbtomo, PR #17. */
#ifndef ACT_FA_SURF_H
#define ACT_FA_SURF_H

#include <stdint.h>

/* the line of a geometry station table, its keys line_x0, line_y0,
 * line_ux and line_uy: have is 1 when all four are present */
typedef struct {
    int    have;
    double x0, y0, ux, uy;
} fa_line;

/* surface= read whole, in one of two forms:
 *   - n1 = 2, rows of (distance, elevation): two rows or more, each
 *     finite, the distances rising
 *   - n1 = 6, a geometry station table (x, y, z, s, n, id): the
 *     points (s, z) of the rows whose s and z are finite, sorted by s
 *     and the first row of each s kept, two or more; *line holds the
 *     table's line when it has all four keys
 * *px (rising) and *pe, *np points, in buffers the caller frees. 0, or
 * 1 with the refusal printed naming prog and spec (nothing to free). */
int fa_read_surface(const char *path, const char *prog, const char *spec,
                    double **px, double **pe, int64_t *np, fa_line *line);

#endif /* ACT_FA_SURF_H */
