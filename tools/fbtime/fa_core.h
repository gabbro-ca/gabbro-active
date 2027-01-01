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
/* docs/specs/first-arrival-tomography-v1.md sect. 1 to 4 and 6. plain C99
 * and libm, no file calls and no tool's state: gbfbtime and gbfbtomo
 * include it as "../fbtime/fa_core.h".
 *
 * conventions:
 *   - node (iz, ix) is element ix nz + iz, axis 1 (depth) fastest, as
 *     an rsf grid of n1 = nz, n2 = nx lies
 *   - depth z is below elevation zero, so a point of elevation e is at
 *     depth -e, and oz is minus the elevation of row 0
 *   - a node is ground or air; air is never marched, and no slowness of
 *     an air node is read
 *   - the surface is an fa_surf: zs, its depth at each column's x (nx
 *     entries, NaN for a column with no ground), the grid's own, oz +
 *     top dz (fa_grid_zs), or a profile's (fa_profile_zs), which may lie
 *     above the column's first ground node by up to dz; and the profile
 *     itself, if one is given. without a profile the surface is linear
 *     in zs between columns; with one it is the profile at x. the band
 *     between the first ground nodes and the surface is ground to every
 *     test of "at or below the surface", and is read at the first
 *     ground node's slowness, the rule that reads an air corner as the
 *     first ground node below it
 *   - every call that can fail returns 0, or -1 with the reason in e */
#ifndef ACT_FA_CORE_H
#define ACT_FA_CORE_H

#include <stdint.h>

#include "gb/error.h"

typedef struct {
    int64_t nz, nx;       /* axis 1 depth, axis 2 distance along the line */
    double  dz, dx;       /* [m] */
    double  oz, ox;       /* [m] oz = depth of row 0 below elevation zero = -(top elevation) */
} fa_grid;

/* the surface (sect. 9): zs per column, and the profile of np points
 * (px rising, pe its elevations), px and pe null and np 0 when the
 * surface is the grid's own */
typedef struct { const double *zs; const double *px, *pe; int64_t np; } fa_surf;

typedef struct fa_work fa_work;   /* heap, flags, acceptance order; one per thread */

/* fa_work is defined in fa_core.c, and the adjoint of the march reads
 * it there: after a march, flag[i] == FA_START marks a node of the
 * straight-ray start (FA_FROZEN one the march accepted, FA_AIR air,
 * FA_FAR ground it did not reach), nstart counts the start nodes, which
 * are the first nstart entries of fa_order, and sx, sz, r0 and order
 * are the march's own arguments. a start node's time is its straight
 * ray's, so its derivative is the ray's 24 midpoints, not a stencil. */

/* a marcher's arrays for grids of g's size, or null when out of
 * memory. one per thread: a march writes only its own. */
fa_work *fa_work_new(const fa_grid *g);
void     fa_work_free(fa_work *w);

/* gnd[i] is 1 where vel[i] is finite and above air, else 0 (air);
 * top[ix] is the first ground row of column ix, -1 if none. -1 when
 * the grid is not one (a spacing not above zero, fewer than two nodes
 * on an axis, an origin not finite) or holds no ground. */
int  fa_ground(const fa_grid *g, const double *vel, double air,
               unsigned char *gnd, int64_t *top, gb_error *e);     /* top[ix]: first ground row, -1 if none */

/* the grid's own surface: zs[ix] = oz + top[ix] dz, NaN where a column
 * has no ground (top[ix] < 0). */
void fa_grid_zs(const fa_grid *g, const int64_t *top, double *zs);

/* the elevation of a profile of n points (px rising, pe) at x: linear
 * between its points, held at the end ones beyond them. */
double fa_profile_elev(const double *px, const double *pe, int64_t n, double x);  /* [m] */

/* the surface from a profile: zs[ix] the depth of the profile (px, pe,
 * np points, px rising) at column ix's x, fa_profile_elev, NaN where a
 * column has no ground. -1 for a grid that is not one, a profile of no
 * point, a column whose profile lies below its first ground node by
 * more than a billionth of dz (a grid whose ground reaches above its
 * profile is inconsistent with it), and one whose profile lies above
 * that node by more than dz and a billionth (its band would be read
 * at that node's slowness and its fill over more than a node). */
int fa_profile_zs(const fa_grid *g, const double *px, const double *pe, int64_t np,
                  const int64_t *top, double *zs, gb_error *e);

/* the depth of the surface sf at x: zs at a column; between two, linear
 * in zs without a profile, and with one the profile's depth at x, which
 * is the same line where no point of the profile lies between the two
 * columns (and then the same bytes); NaN outside the grid's x range or
 * where a column it reads has no ground. */
double fa_surface(const fa_grid *g, const fa_surf *sf, double x);  /* [m] depth of the surface at x */

/* ---- the rules of a straight segment, the march's start and the
 * shortest paths' edges (fa_paths.h) */

#define FA_NQ 24        /* the midpoints a straight segment's time is read at */

/* the slowness stencil at (x, z): the four corners of its cell with
 * their bilinear weights, each air corner read as the first ground
 * node below it in its column and dropped when there is none, the
 * weights of those kept summing to one, into node and wt. the count
 * kept, 0 to 4. */
int fa_corners(const fa_grid *g, const unsigned char *gnd, double x, double z,
               int64_t node[4], double wt[4]);

/* 1 when each of the FA_NQ midpoints of the segment from (x0, z0) to
 * (x1, z1), at (k + 1/2) / FA_NQ of the way, lies at or below the
 * surface sf, a billionth of dz above it allowed: the segment stays in
 * the ground. */
int fa_in_ground(const fa_grid *g, const fa_surf *sf, double x0, double z0, double x1, double z1);

/* 1 when (x, z) is in the air by fa_ray's rule: its nearest node is air
 * and lies below its column's first ground node (a pocket of air), or
 * over a column with no ground, or the point is above the surface sf by
 * more than dz. top is each column's first ground row, -1 where it has
 * none (fa_ground's). */
int fa_in_air(const fa_grid *g, const unsigned char *gnd, const fa_surf *sf, const int64_t *top,
              double x, double z);

/* the first-arrival times from the point (sx, sz) into t, every node:
 *   - the ground nodes within r0 node spacings (the larger of dz and
 *     dx) of the point whose segment to it stays in the ground (every
 *     one of 24 midpoints at or below the surface sf) take the segment's
 *     length times the mean slowness of those midpoints, read
 *     bilinearly, an air corner read as the first ground node below it
 *   - the rest of the ground is marched from them, order 1 or 2 (2:
 *     the second-order upwind difference along an axis where the two
 *     nodes behind are accepted and fall in time)
 *   - each air node k rows above the first ground node b below it
 *     then takes t_b + k (t_b - t_{b+1}), the march's own upwind
 *     difference up the column, when the node under b is ground,
 *     accepted and earlier than b, and t_b otherwise: the wave coming
 *     up at its own angle, and one along the surface no later than b,
 *     so a station in the band above b reads its time (sect. 9); a
 *     node with no time otherwise (no ground below it, ground the
 *     march cannot reach) takes the largest time
 * slo is slowness in s/m on the ground nodes. a node behind air within
 * r0 is marched, not started, so no start time crosses the air. the
 * start is the march's limit near the point: within r0 a time is the
 * straight ray's, and beyond it the second-order stencil's error goes
 * as h / r0 (h the spacing, r0 in spacings), so a fixed r0 makes the
 * march first order in h; the tools' default is 6
 * (first-arrival-tomography-v1.md sect. 2). -1 for
 * an order other than 1 or 2, an r0 not above zero, a point off the
 * grid, a w of another size, and no ground node to start from. */
int  fa_march(const fa_grid *g, const double *slo, const unsigned char *gnd, const fa_surf *sf,
              double sx, double sz, int order, double r0, fa_work *w, double *t, gb_error *e);

/* the air of the time field t filled from the ground below, fa_march's
 * rule (sect. 2 and 9), which the shortest paths take too: reached(flag[i])
 * is 1 where ground node i's time in t is final. an air node k rows
 * above the first ground node b below it takes t_b + k (t_b - t_{b+1})
 * when b is reached and the node under b is ground, reached and
 * earlier than b, and t_b when b is reached otherwise; a ground node
 * not reached, and an air node with no reached ground node below it,
 * takes the largest reached time, which is returned (-HUGE_VAL when
 * none is). */
double fa_fill(const fa_grid *g, const unsigned char *gnd, const unsigned char *flag,
               int (*reached)(unsigned char), double *t);

/* t at (x, z), bilinear between the four nodes about it, the point
 * held to the grid. */
double fa_sample(const fa_grid *g, const double *t, double x, double z);    /* bilinear */

/* the nodes the last march accepted, *nacc of them: its straight-ray
 * start in index order, then each node the march froze, in the order
 * it froze them; none after a march that was refused. */
const int64_t *fa_order(const fa_work *w, int64_t *nacc);                   /* acceptance order of the last march */

/* ---- the adjoint of the march (first-arrival-tomography-v1.md sect. 4) */

/* grad += the gradient of sum_k wt[k] t(rx[k], rz[k]) with respect to
 * the slowness of each ground node, t(x, z) being fa_sample of the last
 * march on w, whose slo, gnd and t these are, unchanged since. it is
 * the discrete adjoint of that march, exact for its own arithmetic
 * wherever no upwind choice is tied:
 *   - each weight is spread over fa_sample's four nodes; an air node's
 *     share goes through the fill, times 1 + k to the ground node b
 *     below it and minus k times to the node under b where the fill
 *     rose, all to b otherwise, and a node that took the largest time
 *     gives its share to the first node that had it
 *   - the marched nodes, in reverse order of acceptance, each recompute
 *     their update from the nodes accepted before them, which must give
 *     their time bit for bit, and pass their share to the nodes the
 *     update read and to their own slowness, by the partials of the
 *     branch it took (its axes, the order on each, a clamp)
 *   - a start node passes its share to the slowness at its 24
 *     midpoints, the bilinear weights times its length over 24
 * no air node of grad is touched. no state but grad: the sources of a
 * model run in parallel, a w and a grad each. -1 for a grid that is not
 * one, a w of another size or holding no march, a weight not finite,
 * times that are not w's march's (grad may then hold part of the sum),
 * and no memory. */
int fa_adjoint(const fa_grid *g, const double *slo, const unsigned char *gnd,
               const double *t, const fa_work *w,
               int64_t nrec, const double *rx, const double *rz, const double *wt,
               double *grad, gb_error *e);   /* grad += d(sum_k wt[k] t(rx_k, rz_k)) / d slo, on nodes */

/* ---- rays and their Frechet rows (first-arrival-tomography-v1.md sect. 3) */

/* a ray's row of the Frechet matrix on the grid's nodes: n entries,
 * node[k] ascending and each once, w[k] the ray's length in metres
 * given to that node, so that the time's change is sum w ds for a
 * change ds of the nodes' slowness; len the ray's length, the sum of
 * w; failed 1 when the ray was replaced by the straight segment. cap
 * is the room the arrays hold. */
typedef struct { int64_t n, cap; int64_t *node; double *w; double len; int failed; } fa_row;  /* sparse row on fine nodes */

/* an empty row (no arrays), and one's arrays freed and the row left
 * empty. a row is reused across calls: fa_ray keeps its arrays. */
void fa_row_init(fa_row *r);
void fa_row_free(fa_row *r);

/* a row's shares before they are merged into it, fa_ray's and the
 * shortest paths': s[0 .. n) of cap, each a share w of length to a node
 * in the order given (seq), len the length spread so far, and back: a
 * new share to a node among the last back shares is added to that one,
 * 0 keeps every share apart. zeroed (back set) is empty;
 * fa_shares_free frees its array and leaves it empty. each call that
 * can fail returns 0, or -1 when out of memory. */
typedef struct { int64_t node, seq; double w; } fa_share;
typedef struct { fa_share *s; int64_t n, cap; int back; double len; } fa_shares;

int  fa_shares_push(fa_shares *b, int64_t node, double w);
void fa_shares_free(fa_shares *b);

/* the segment from (x0, z0) to (x1, z1) in pieces no longer than step,
 * each piece's length spread over the corners of its midpoint
 * (fa_corners), a piece with no ground about it left out: fa_ray's
 * spreading of its steps and of a failed ray's straight segment. */
int  fa_shares_line(fa_shares *b, const fa_grid *g, const unsigned char *gnd,
                    double x0, double z0, double x1, double z1, double step);

/* the shares merged into r, a node once, nodes ascending, each node's
 * shares summed in the order given; r->len the length spread. */
int  fa_shares_row(fa_row *r, fa_shares *b);

/* the ray from the receiver (rx, rz) to the source (sx, sz) down the
 * time field t of that source (fa_march's), into row:
 *   - steps of half the smaller spacing down -grad t, the gradient
 *     the bilinear mean of the node gradients about the point, each
 *     the march's own upwind difference along each axis (the earlier
 *     ground neighbour, second order where the march's order-2 rule
 *     allows, 0 where neither neighbour is earlier), so one-sided
 *     into the ground beside the air, and an air corner read as the
 *     first ground node below it (the march's rule)
 *   - a step that ends above the surface sf by at most dz, or above it
 *     in a ground node's half of the cell, is put on the surface (sect.
 *     9); within r0 node spacings (the larger of dz and dx) of the
 *     source, when the straight segment to it stays in the ground, or
 *     within a step of it, the ray goes straight to it
 *   - each segment's length is spread over the four nodes about its
 *     midpoint with bilinear weights, an air corner's share given to
 *     the first ground node below it (no air node is in a row)
 *   - a stall (|grad t| below 1e-12) within r0 node spacings of the
 *     source steps toward it, the descent of the start's straight rays
 *   - a ray that takes more than 20 (nx dx + nz dz) / step steps (a
 *     path of 20 extents of the grid), stalls (|grad t| below 1e-12)
 *     farther than r0 node spacings from the source
 *     or steps into an air node (one above the surface where the point
 *     is above it by more than dz, or one below its column's first
 *     ground node) is replaced by the straight segment from receiver to
 *     source, its pieces spread the same way, and failed is 1
 * a piece with no ground about it (over a column with none) is left
 * out of the row and of len. no state but row: rays of one field run
 * in parallel, a row each. -1 for a grid that is not one, an r0 not
 * above zero, a point off the grid or not finite, and no memory; a
 * failed ray is not an error. */
int  fa_ray(const fa_grid *g, const double *t, const unsigned char *gnd, const fa_surf *sf,
            double rx, double rz, double sx, double sz, double r0, fa_row *row, gb_error *e);

/* the gradient of t at (x, z) that fa_ray steps down: the bilinear
 * mean of the node gradients about the point, each the march's own
 * upwind difference along each axis, an air corner read as the first
 * ground node below it; 0 where no corner has ground. sect. 8's
 * direction sectors read it at the nodes of a ray's row. */
void fa_grad(const fa_grid *g, const double *t, const unsigned char *gnd, double x, double z,
             double *gx, double *gz);

/* ---- rows widened to Fresnel volumes (first-arrival-tomography-v1.md sect. 6) */

/* a pick's row widened from its ray to its Fresnel volume at f Hz, in
 * place of row: ts is the source's field and tr the receiver's (each
 * fa_march's), tsr the pick's time, len its ray's length (fa_ray's
 * row->len). with delta = ts + tr - tsr at a node, how much later the
 * path through it arrives:
 *   - each ground node with delta <= 1 / (2 f) takes the weight
 *     1 - 2 f max(delta, 0), and the weights are scaled to sum to len
 *   - the nodes visited are the box about the ellipse with foci at the
 *     source and the receiver and axis len (1 + 1 / (2 f tsr)), the
 *     volume at the ray's mean velocity, a node wider each way, grown
 *     a column or row at a time while its edge holds a node of the
 *     volume, so every part of the volume that reaches the box is in it
 * nodes ascending and each once, as fa_ray's; len and failed are kept.
 * a row of len 0 or tsr 0, and a volume that holds no node, are left as
 * they are. no state but row. -1 for a grid that is not one, an f not
 * above zero or not finite, a point, tsr or len not finite, and no
 * memory. */
int fa_fresnel_row(const fa_grid *g, const double *ts, const double *tr, const unsigned char *gnd,
                   double sx, double sz, double rx, double rz, double tsr, double f, double len,
                   fa_row *row, gb_error *e);   /* replaces row with the widened one, weights summing to len */

#endif /* ACT_FA_CORE_H */
