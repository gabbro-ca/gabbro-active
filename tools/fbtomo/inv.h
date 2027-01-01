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
/* docs/specs/first-arrival-tomography-v1.md sect. 5 to 7, 10 and 11.
 * plain C99 and libm over tools/fbtime/fa_core.h, fa_paths.h and
 * fa_picks.h, no file calls and no tool's state.
 *
 * conventions:
 *   - the fine grid is the solver's (fa_grid), node (iz, ix) element
 *     ix nz + iz; the coarse nodes lie on every ncell-th fine node from
 *     node (0, 0), coarse node (jz, jx) element jx ncz + jz, and the
 *     last may lie past the fine grid's end
 *   - slowness on the fine grid is bilinear in the coarse slowness,
 *     s_fine = P s_coarse, so a coarse value between bounds keeps every
 *     fine value between them
 *   - every call that can fail returns 0, or -1 with the reason in e */
#ifndef ACT_FI_INV_H
#define ACT_FI_INV_H

#include <stdint.h>

#include "gb/error.h"
#include "../fbtime/fa_core.h"

#define FI_RAYS    0        /* rays and their Frechet rows, CGLS (sect. 5) */
#define FI_ADJOINT 1        /* the adjoint of the march (sect. 7) */
#define FI_MARCH   0        /* every forward by fast marching (sect. 2) */
#define FI_PATHS   1        /* every forward by shortest paths, each ray its path (sect. 10) */
#define FI_R0      6.0      /* [node spacings] the march's straight-ray start and the rays' straight finish (sect. 2, 3) */
#define FI_HALVES  6        /* the halvings of an update whose chi2 rose, at most, before the switch to thin rays or the stop (sect. 5, 6) */

typedef struct {            /* the inversion grid: coarse nodes every ncell fine nodes */
    fa_grid fine;
    int64_t ncz, ncx, ncell;
    unsigned char *active;  /* coarse node has ground in its support */
    unsigned char *gnd;     /* the fine grid's ground (fa_ground), a copy the map owns */
    double        *zs;      /* [m] the surface's depth at each fine column (fa_profile_zs), a copy the map owns */
    double        *px, *pe; /* [m] the surface's profile, a copy the map owns */
    fa_surf        surf;    /* the surface of those three, the solver's (sect. 9) */
} fi_map;

/* the map of fine, whose ground is gnd and surface sf, to coarse nodes
 * every ncell fine nodes: ncz = ceil((nz - 1) / ncell) + 1 and so ncx,
 * a coarse node active when a ground node takes a share of it. -1 for
 * a grid that is not one, ncell below 1, no ground, and no memory. */
int  fi_map_make(const fa_grid *fine, const unsigned char *gnd, const fa_surf *sf, int64_t ncell,
                 fi_map *m, gb_error *e);
void fi_map_free(fi_map *m);                                             /* the map's arrays, the map left empty */
void fi_to_fine(const fi_map *m, const double *sc, double *sf);          /* bilinear, s_fine = P s_coarse */
void fi_to_coarse(const fi_map *m, const double *gf, double *gc);        /* P^T */

/* v0 and g of t = (2 / g) asinh(g d / 2 v0), the first-arrival time
 * at distance d over v = v0 + g z under a flat surface, fitted to the
 * n pairs (d, t) by least squares, v0 held to [vmin, vmax] and g to 0
 * or more: a scan of g, then Levenberg-Marquardt steps in v0 and g^2
 * to convergence. -1 for fewer than two picks, a pair not finite or a
 * d not above zero, and bounds that are not 0 < vmin <= vmax. */
int  fi_start_gradient(const double *d, const double *t, int64_t n, double vmin, double vmax,
                       double *v0, double *g, gb_error *e);              /* fit t = (2/g) asinh(g d / 2 v0) */

#define FI_DTI     1e-9     /* the two-line fit's intercept is above this share of the largest time (sect. 5) */
#define FI_SPAN    0.1      /* the distances below a break span at least this share of their largest (sect. 5) */

typedef struct {            /* the direct waves' two-line fit (sect. 5) */
    int     found;          /* 1 for a break that meets the rule, 0 for no direct segment */
    int     layer;          /* 1 when stat is above thr: a distinct top layer */
    int64_t nseg;           /* the picks at or below the break */
    double  xc, ti, v1, v2; /* [m, s, m/s, m/s] the largest distance at or below it, the intercept and the two speeds */
    double  ssr, ssrj;      /* [s^2] the squared residuals over the fit's n picks of the two lines and of its joint fit */
    double  stat, thr;      /* n ln(ssrj / ssr) and 2 ln n, Schwarz's criterion */
    double  v0j, gj;        /* [m/s, 1/s] the joint fit, fi_start_gradient's on every pick */
    double  v0s, gs;        /* [m/s, 1/s] fi_start_direct's gradient of the top layer's segment, both free */
    int64_t nbrk;           /* fi_direct_nest's: the breaks that show a layer, 0 for none */
    double *xo;             /* [m] the outer ones' x_c, nbrk - 1, outermost first; NULL for none, the caller frees */
} fi_direct;

/* the two-line fit of the n pairs (d, t), sorted by d, d then the
 * pair's index on a tie: at every break between two distinct
 * distances with 3 distinct distances or more on each side, those at
 * or below it spanning FI_SPAN of their largest or more (so the picks
 * of one offset, their distances apart by the stations' elevations
 * alone, are no segment for the direct waves' gradient), t = d / v1
 * through the origin fitted to the picks at or below it and t = ti +
 * d / v2 to those above, each by least squares. dl takes the break of
 * least total squared residual among those with v2 > v1 > 0 and ti
 * above FI_DTI of the largest t (the smallest break on a tie), or found
 * 0 for none. With a break, the joint fit too (fi_start_gradient on
 * every pick, bounded by vmin and vmax), each fit's squared residuals
 * over the n picks, unweighted as the fits are, and layer 1 when n
 * ln(ssrj / ssr) is above 2 ln n: Schwarz's criterion for the two
 * lines' two more parameters, the picks' noise of a variance not
 * known, so that noise alone does not show a layer. -1 for a pair not
 * finite or a d not above zero, a joint fit refused, and no memory. */
int  fi_direct_lines(const double *d, const double *t, int64_t n, double vmin, double vmax,
                     fi_direct *dl, gb_error *e);

/* the fit nested (sect. 5): fi_direct_lines on the n pairs, then,
 * while the last fit shows a layer, again on its segment (the pairs at
 * or below its x_c, their order kept), each level its own n, joint
 * fit, largest time and threshold. dl is the last level that shows a
 * layer, or the first when none does; its v0j and gj are the first
 * level's, nbrk the levels that show one and xo the x_c of those before
 * dl's (allocated here, freed by the caller). -1 as fi_direct_lines,
 * and no memory. */
int  fi_direct_nest(const double *d, const double *t, int64_t n, double vmin, double vmax,
                    fi_direct *dl, gb_error *e);

/* the start's v0 and g, dl from fi_direct_nest. With direct 1 and a
 * distinct top layer, the direct waves' gradient: fi_start_gradient's
 * for the picks at or below dl's x_c alone, v0 and g both free, kept
 * in dl's v0s and gs as well (the start is then fi_start_pair's).
 * Otherwise v0 and g are the joint fit, fi_start_gradient's on every
 * pick. -1 as fi_direct_nest and fi_start_gradient on every pick or on
 * the segment (which holds 3 distinct distances or more, each above
 * zero, so its fit is not refused). */
int  fi_start_direct(const double *d, const double *t, int64_t n, double vmin, double vmax,
                     int direct, double *v0, double *g, fi_direct *dl, gb_error *e);

/* the start of a distinct top layer (sect. 5) from dl's two
 * gradients, the direct waves' (v0s, gs) and the joint fit (v0j, gj),
 * the direct waves' reaching to reach, the top layer's thickness: the
 * slower of the two above it and the joint fit below.
 * v0 + g z' is the one slower at z' = 0 (of lesser g on a tie, the
 * direct waves' on a tie of both) and v0b + gb z' the other, *zx the
 * depth where they cross (HUGE_VAL for none) and *seg 1 when the first
 * is the direct waves'. 2 when they cross above 0 and below reach, 1
 * otherwise. */
int  fi_start_pair(const fi_direct *dl, double reach, double *v0, double *g, double *v0b,
                   double *gb, double *zx, int *seg);

typedef struct {            /* the kept picks; src indexes the distinct sources, row the input row */
    int64_t n, nsrc;
    double *sx, *sz, *rx, *rz, *t, *sig;
    int64_t *src, *row;
} fi_picks;

typedef struct {
    int method;                         /* FI_RAYS or FI_ADJOINT */
    int solver, star;                   /* FI_MARCH or FI_PATHS, and the paths' star, 1 to FA_STAR_MAX */
    int niter, order, nsub;
    double sigma, huber, lam0, lamfac, lammin, hv, eps, vmin, vmax, maxdv, fresnel, mem_mb;
    int rung;                           /* 1 for a rung of choose='s ladder: no stop at chi2 1 (sect. 11) */
} fi_opts;

/* chi2 is the caller's, niter + 1 values: chi2[0] the start's and
 * chi2[k] the k-th accepted update's, nit the updates accepted; nclip
 * counts the coarse values clipped to [vmin, vmax] (or not finite, and
 * kept) over them, nlim those whose change maxdv limited, nfail the
 * rays that failed over every update; res, the caller's when not null,
 * takes each kept pick's residual at the end, computed less observed,
 * s; nhalf counts the steps halved because chi2 rose, and stall is 1
 * when an update's chi2 rose still after six halvings, to chi2r, and
 * the model before it was kept. with fresnel above 0 (sect. 6), mb is
 * the run's estimated memory in MB with every receiver's field held,
 * mbfld those fields' share of it, nrs the distinct receivers, and
 * their fields are marched kchunk at a time in nchunk chunks; all 0
 * for the thin rays. nswitch is the update whose Fresnel rows raised
 * chi2 still after six halvings, to chi2sw, from whose model before
 * it the run went on with thin rays; -1 for no switch.
 *
 * with FI_ADJOINT (sect. 7) an update is nsub quasi-Newton steps at
 * one lambda, and the counts are over the steps accepted: nclip the
 * values clipped, nlim the steps whose length maxdv limited, nstep the
 * steps, nhalf the trial steps halved in the line searches, neval the
 * evaluations of J (a march, and mostly an adjoint, of every source);
 * nfail is 0. stall is 1 when no trial step of a line search lowered J,
 * in step stallit of update stallup (both from 1), and the run stopped
 * at the model before it; chi2r is then that model's chi2.
 * grad, the caller's when not null, nc values, takes the gradient of J
 * at the final model on every coarse node, 0 on the inactive ones, at
 * the lambda the next update would take and Huber's weights of the
 * final residuals; it is for tests.
 *
 * with FI_PATHS (sect. 10) nedge is the edges the paths take, the same
 * for every model of the map's ground and surface; 0 for the march.
 *
 * on a refusal sect is the spec section that specifies it when that is
 * the run's own mode's: 6 for the Fresnel volumes' estimate and their
 * pass, 10 for the paths' estimate, their edges and their sources; 0
 * for the rest, the inversion's (sect. 5, sect. 7 with FI_ADJOINT).
 *
 * rough is the final model's roughness R, the norm the weight
 * multiplies: the objective's roughness term is lambda^2 R^2 / 2, R^2
 * = (N / M) (|D_x s / sbar|^2 + hv^2 |D_z s / sbar|^2) (sect. 5 and
 * 11). */
typedef struct {
    double *chi2; int nit; int64_t nclip, nfail;
    int64_t nlim; double *res; int64_t nhalf; int stall; double chi2r;
    double mb, mbfld; int64_t nrs, nchunk, kchunk;
    int nswitch; double chi2sw;
    double *grad; int64_t nstep, neval; int stallup, stallit;
    int64_t nedge;
    double rough;
    int sect;
} fi_trace;

/* the minimization of sect. 5's objective from s0_coarse, slowness on
 * every coarse node (an inactive one keeps its value), into s_coarse:
 *   - each iteration marches every distinct source through P s, in
 *     parallel, samples its picks and traces their rays (fa_ray), each
 *     row put on the coarse nodes, G_c = G_f P
 *   - chi2 = mean of (r / sig)^2 over the picks; at or below 1, or
 *     after niter updates, it stops (with o->rung after niter alone)
 *   - an update whose chi2 exceeds the last accepted one's is halved
 *     toward the model before it, six times at most; then that model
 *     is kept and it stops (stall)
 *   - else s is solved from the linearized objective by CGLS on the
 *     augmented system, at most 200 iterations or a relative residual
 *     of 1e-6, lambda = max(lam0 lamfac^-it, lammin), each change held
 *     to maxdv of the node's slowness and each value to [1/vmax, 1/vmin]
 *   - with fresnel above 0, Hz, each ray's row is widened to its
 *     Fresnel volume (fa_fresnel_row, sect. 6) before it is put on the
 *     coarse nodes, from the fields of every distinct receiver too,
 *     marched in chunks when mem_mb cannot hold them all; the first
 *     update that raises chi2 still after six halvings switches the
 *     run to thin rays from the model before it, for the rest of the
 *     run, where a stall stops it as above
 * with FI_ADJOINT (sect. 7) the same objective is minimized with no
 * rays:
 *   - J and its gradient on the active nodes: every source marched
 *     through P s in parallel, its picks sampled, and the adjoint of
 *     its march (fa_adjoint) weighted om_k r_k / sig_k^2 put on the
 *     coarse nodes by P^T, each source's own, summed in source order;
 *     the roughness and damping and their gradient exactly
 *   - each update nsub quasi-Newton steps of limited memory (the last
 *     5 steps and changes of gradient, forgotten at each update) at the
 *     update's lambda, Huber's weights those of its first model; each
 *     step's line search from the step 1 (with no pair kept, from the
 *     step whose largest change is maxdv of its node's slowness, and
 *     any step held so), halved until J falls by 1e-4 of the decrease
 *     the gradient predicts, 10 trials at most; each trial's values
 *     clipped to [1/vmax, 1/vmin], a component that would push a value
 *     at a bound out of it 0
 *   - it stops when chi2 reaches 1 after a step (not with o->rung),
 *     after niter updates, or when no trial of a line search lowers J
 *     (stall)
 * with FI_PATHS (sect. 10) every forward of FI_RAYS is by shortest
 * paths in place of the march: each pass makes the edges of its model
 * once (fa_edges, the table's arrays kept from the pass before), the
 * threads share them, and each pick's time is its path's
 * (fa_path_time) and its ray its path (fa_path_ray); FI_ADJOINT and
 * fresnel are the march's and refused with it.
 * the same bytes at any thread count and chunk. -1 for options out of
 * range, a method not built, a run whose estimated memory exceeds
 * mem_mb (with fresnel above 0, even with the receivers' fields
 * marched one at a time), a source or receiver the march or the paths
 * refuse, times the adjoint refuses, and no memory. */
int fi_invert(const fi_map *m, const fi_opts *o, const fi_picks *p,
              const double *s0_coarse, double *s_coarse, fi_trace *tr, gb_error *e);

/* fi_invert from the model from_coarse, every coarse node, in place of
 * s0_coarse, which stays the reference: the mean start slowness of the
 * roughness and the damping's model (sect. 11, a rung of choose='s
 * ladder from the rung before it). from_coarse and s_coarse are two
 * arrays. fi_invert is this from s0_coarse. -1 as fi_invert, and for
 * a from_coarse not finite and above zero on an active node. */
int fi_invert_from(const fi_map *m, const fi_opts *o, const fi_picks *p,
                   const double *s0_coarse, const double *from_coarse, double *s_coarse,
                   fi_trace *tr, gb_error *e);

/* delaytime's refractor model (sect. 11): r holds n nodes of (delay,
 * v2, depth), the depth below the surface. A node whose v2 or depth is
 * not finite, whose v2 is not above v1 or whose depth is not above 0
 * takes v2 and depth linear between the usable nodes about it, held
 * beyond the first and the last. The usable nodes, 0 for none (r then
 * unchanged). */
int64_t fi_refractor_fill(double *r, int64_t n, double v1);

/* the layered start at x, zp below the surface, from r filled
 * (fi_refractor_fill), its nodes at o + i d: the depth and v2 linear in
 * x between the nodes and held beyond the ends, v1 above the depth (zp
 * below it, the air included) and v2 at it and below. */
double fi_refractor_at(const double *r, int64_t n, double o, double d, double v1, double x,
                       double zp);

#define FI_CHOOSE_NONE   0  /* lambda by the schedule of lam0, lamfac and lammin (sect. 5) */
#define FI_CHOOSE_LCURVE 1  /* the ladder's rung at the L-curve's corner (sect. 11) */
#define FI_CHOOSE_CHI    2  /* the ladder's smoothest rung of chi2 per pick at most 1 (sect. 11) */

typedef struct {            /* choose='s ladder (sect. 11) */
    int     n;              /* its rungs, 3 or more */
    double  lmax, lmin;     /* the smoothest rung's weight and the roughest's, 0 < lmin < lmax */
    double *lam, *chi2;     /* the caller's, n values each: each rung's weight and final chi2 per pick */
    double *rough;          /* the caller's, n values: each rung's final roughness (fi_trace's) */
    int     nitlo, nithi;   /* the fewest and the most updates a rung took */
    int     best;           /* the rung chosen, from 0 */
    int     found;          /* 1 when the rule found its rung: a corner, or a rung of chi2 1 or less */
} fi_ladder;

/* the ladder of choose= from s0_coarse (sect. 11): rung i of n at the
 * weight lmax (lmin / lmax)^(i / (n - 1)), the smoothest first, niter
 * updates of fi_invert_from at that weight alone (o's lam0 and lammin
 * set to it, lamfac to 1) with no stop at chi2 1, from the model of the
 * rung before it, the first from s0_coarse, which stays every rung's
 * reference. Then best by rule: FI_CHOOSE_LCURVE the corner (fi_corner)
 * of the points (ln sqrt(N chi2), ln R), N the picks, or the middle
 * rung n / 2 when there is none; FI_CHOOSE_CHI the first rung of chi2
 * at most 1, or the last when none is. -1 for a ladder or a rule out of
 * range, fi_invert_from refused, and no memory. */
int fi_ladder_run(const fi_map *m, const fi_opts *o, const fi_picks *p, const double *s0_coarse,
                  int rule, fi_ladder *ld, gb_error *e);

/* the corner of the L-curve through the n points (x[i], y[i]) in the
 * ladder's order: of the interior points, the one of greatest signed
 * curvature through its neighbours, -2 (a_x b_y - a_y b_x) / (|a| |b|
 * |c|) with a the step into it, b the step out and c the chord across
 * it, a point whose |a| |b| |c| is not finite and above 1e-12 left out;
 * the first on a tie, and -1 when none is left. */
int fi_corner(const double *x, const double *y, int n);

#endif /* ACT_FI_INV_H */
