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
/* docs/specs/first-arrival-tomography-v1.md sect. 10. plain C99 and
 * libm on fa_core's grid, ground, surface and rows (fa_core.h), no
 * file calls and no tool's state: gbfbtime and gbfbtomo include it as
 * "../fbtime/fa_paths.h".
 *
 * the graph and its times:
 *   - its nodes are the grid's ground nodes. each is joined to the node
 *     at every primitive offset (di, dj) of its star, |di| and |dj| at
 *     most star and their greatest common divisor 1, both ways: 4
 *     offsets a way at star 1, 40 at 5 and 128 at 10
 *   - an edge's time is its length times the mean slowness of its
 *     FA_NQ midpoints, each read by fa_corners (bilinear, an air corner
 *     read as the first ground node below it), taken only when every
 *     midpoint is at or below the surface (fa_in_ground), the rule of
 *     the march's start segments, and none is in a pocket of air below
 *     its column's first ground node (fa_in_air, fa_ray's rule), so a
 *     path goes around a pocket as the march does
 *   - a point off the nodes is joined to every ground node within star
 *     node spacings of it along each axis by the same rule, and a
 *     receiver within star spacings of its source along each axis to
 *     the source too, the direct segment
 *   - the times are Dijkstra's, the heap ordered by (time, node), so a
 *     tie goes to the lower node and the bytes are the same on any
 *     run; in a constant medium on square nodes a path between nodes is
 *     never early and at most 1 / cos(arctan(1 / star) / 2) - 1 late,
 *     0.489 percent at star 5
 * every call that can fail returns 0, or -1 with the reason in e. */
#ifndef ACT_FA_PATHS_H
#define ACT_FA_PATHS_H

#include <stdint.h>

#include "gb/error.h"
#include "fa_core.h"

#define FA_STAR_MAX 10  /* the largest star, 128 offsets a way */

/* the edges of one model, shared read-only by the threads: cost[i nh +
 * k] the time of the edge from node i to node i + offset k (oz[k] rows
 * down, ox[k] columns on), HUGE_VAL where it is not taken; kmap the
 * offset (dz, dx) at (dz + star) (2 star + 1) + dx + star to its k, -1
 * for an offset not among them one way; top each column's first ground
 * row, -1 where it has none. slo, gnd and sf are the model
 * the table was made from, which the joins and the rows read, kept by
 * the caller unchanged while the table is used. fa_edgetab_init
 * empties one, fa_edges fills it, keeping its arrays for the next
 * model of the same grid and star, and fa_edgetab_free frees them. */
typedef struct {
    int                  star, nh;      /* the star and its offsets one way */
    int                 *oz, *ox, *kmap;
    int64_t             *top;
    double              *cost;          /* [s] n nh */
    int64_t              n, nx, nedge;  /* the nodes, the columns, the edges taken */
    const double        *slo;           /* [s/m] on the ground nodes */
    const unsigned char *gnd;
    fa_surf              sf;
} fa_edgetab;

typedef struct fa_pwork fa_pwork;  /* one point's times, paths and heap; one per thread */

void fa_edgetab_init(fa_edgetab *et);
void fa_edgetab_free(fa_edgetab *et);

/* the bytes of one thread's work on g: its times, paths, heap and
 * flags; -1 for a grid that is not one or a star off 1 to FA_STAR_MAX. */
int64_t fa_pwork_bytes(const fa_grid *g, int star);

/* the bytes a run on one thread needs: its work and the edge table of
 * g at star, which the threads share, so a run on k threads needs
 * fa_paths_bytes + (k - 1) fa_pwork_bytes. neither counts the field t
 * each thread's fa_paths writes, 8 bytes a node, which is the caller's
 * array, as fa_march's is: an estimate adds it. -1 as fa_pwork_bytes. */
int64_t fa_paths_bytes(const fa_grid *g, int star);

/* a thread's work for grids of g's size, or null when out of memory,
 * the grid is not one or star is off 1 to FA_STAR_MAX. */
fa_pwork *fa_pwork_new(const fa_grid *g, int star);
void      fa_pwork_free(fa_pwork *w);

/* the edges of the model slo (s/m on the ground nodes), gnd and the
 * surface sf at star into et, whose arrays are made or kept. -1 for a
 * grid that is not one, a star off 1 to FA_STAR_MAX, a missing array,
 * and no memory (et then empty). */
int fa_edges(const fa_grid *g, const double *slo, const unsigned char *gnd, const fa_surf *sf,
             int star, fa_edgetab *et, gb_error *e);

/* the times from the point (sx, sz) into t, every node: a ground node
 * the paths reach takes its path's time, and the air is filled as
 * fa_march fills it (fa_fill), an air node k rows above the first ground node b
 * below it at t_b + k (t_b - t_{b+1}) when the node under b is
 * reached and earlier than b, and t_b otherwise; a ground node no path
 * reaches, and an air node with no reached ground below it, takes the
 * largest time. w keeps the paths for fa_path_time and fa_path_ray. -1
 * for a grid that is not one, a w or et of another grid or star, a
 * point off the grid or not finite, and a point from which no ground
 * node within star node spacings is reached by a segment in the
 * ground; w then holds no paths. */
int fa_paths(const fa_grid *g, const fa_edgetab *et, double sx, double sz, fa_pwork *w,
             double *t, gb_error *e);

/* the time at the receiver (rx, rz) from the point of w's last paths:
 * the least, over the reached ground nodes within star node spacings
 * of it whose segment to it is in the ground, of the node's time plus
 * the segment's, or the direct segment from the point when it is within
 * star spacings along each axis and in the ground, which wins a tie;
 * the largest time when none reaches it (the rule of ground fa_march
 * cannot reach). NaN when w holds no paths or the point is not finite. */
double fa_path_time(const fa_grid *g, const fa_edgetab *et, const fa_pwork *w,
                    double rx, double rz);

/* the receiver's path as its row of the Frechet matrix, fa_row's form:
 * each segment of the path, its join to the receiver, its edges and
 * its join to the point (or the direct segment), gives its length over
 * FA_NQ to each of its midpoints, spread at fa_corners' weights, so the
 * row is the derivative of fa_path_time's time with the path held and
 * sums to the path's length. a receiver no path reaches takes the
 * straight segment to the point, in pieces of at most half the smaller
 * spacing spread over the corners of their midpoints (fa_shares_line,
 * as fa_ray spreads a failed ray), and failed is 1. no state but row. -1 when w holds no paths, a
 * point is not finite, and no memory. */
int fa_path_ray(const fa_grid *g, const fa_edgetab *et, const fa_pwork *w, double rx, double rz,
                fa_row *row, gb_error *e);

#endif /* ACT_FA_PATHS_H */
