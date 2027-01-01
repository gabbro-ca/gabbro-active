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
/* docs/specs/first-arrival-tomography-v1.md sect. 8, 10 and 12. plain C99
 * and libm over inv.h, ../fbtime/fa_core.h and ../fbtime/fa_paths.h,
 * no file calls and no tool's state.
 *
 * conventions:
 *   - fine arrays are on the solver's grid (fa_grid), node (iz, ix)
 *     element ix nz + iz; coarse arrays on fi_map's coarse nodes
 *   - the members run one after another, each fi_invert with its own
 *     threads, so the memory is one member's; every sum over members is
 *     in member order and every sum over picks or sources in theirs, so
 *     the bytes are the same at any thread count
 *   - every call that can fail returns 0, or -1 with the reason in e */
#ifndef ACT_FT_TRUST_H
#define ACT_FT_TRUST_H

#include <stdint.h>

#include "gb/error.h"
#include "inv.h"

/* the portable random numbers (sect. 8): the 256-bit generator
 * xoshiro256** from a state splitmix64 fills from the seed, its doubles
 * uniform on [0, 1) from the top 53 bits of an output, its normals by
 * the Box-Muller transform of two of them, the second of each pair kept
 * for the next call. the integers and the uniforms are the same on any
 * platform; the normals take libm's log, cos and sin, and the start's
 * perturbation its exp, so those are the same on one platform and may
 * differ across platforms. */
typedef struct {
    uint64_t s[4];
    int      have;          /* a normal is kept in spare */
    double   spare;
} ft_rng;

void     ft_rng_seed(ft_rng *r, uint64_t seed);
uint64_t ft_rng_next(ft_rng *r);
double   ft_rng_uniform(ft_rng *r);                                      /* [0, 1) */
double   ft_rng_normal(ft_rng *r);                                       /* mean 0, variance 1 */

/* the options of sect. 8 */
typedef struct {
    int     nens;           /* the members, 1 or more; member 0 is the plain run */
    int64_t seed;           /* member k draws from seed + k, the checkerboard from seed */
    double  pert;           /* the rms of each member's start perturbation, a fraction */
    double  lx, lz;         /* [m] its correlation lengths along x and z */
    int64_t square;         /* the checkerboard's squares, coarse cells a side, 0 for none */
    double  chkamp;         /* its relative amplitude */
    double  chimax;         /* a member whose final chi2 per pick is above it is left out */
} ft_opts;

/* the start a member perturbs: start='s Vp at each coarse node before
 * the bounds (null for the fitted gradient), each coarse node's depth
 * below the surface (0 above it), and the gradient's v0 and g; with
 * two, the start is the slower of it and v0b + gb z' above the depth
 * reach and it alone below (sect. 5), each gradient perturbed alike */
typedef struct {
    const double *vfile;
    const double *zp;
    double        v0, g;
    double        v0b, gb;
    double        reach;
    int           two;
} ft_start;

/* Vp on the fine grid from coarse slowness, 1 / (P s) on the ground
 * and 0 in the air */
void ft_vp(const fi_map *m, const double *sc, double *vp);

/* phi on the coarse nodes: a normal from r for each active node in
 * index order (0 on the others), convolved along x with exp(-(d / lx)^2)
 * and then along z with exp(-(d / lz)^2), d the distance in metres
 * between coarse nodes, each to 3 lengths; 0 on the inactive nodes,
 * and scaled so its rms over the active ones is rms. -1 for lengths not
 * above zero and no memory. */
int ft_perturb(const fi_map *m, double lx, double lz, double rms, ft_rng *r, double *phi,
               gb_error *e);

/* member k's start s0k on every coarse node and its picks' times tk,
 * from seed + k: two uniforms u, the perturbation phi (ft_perturb),
 * then a normal per pick in pick order. Vp is (v0 (1 + pert (2 u1 - 1))
 * + g (1 + pert (2 u2 - 1)) z') (1 + phi) for the gradient, start='s
 * Vp times (1 + phi) for a start=, held to [vmin, vmax]; tk is t plus
 * sigma times the normal. phi, nc values, is the caller's scratch. */
int ft_member(const fi_map *m, const fi_opts *o, const ft_start *st, const ft_opts *eo,
              const fi_picks *p, int k, double *phi, double *s0k, double *tk, gb_error *e);

/* what the ensemble's members did: their final chi2 per pick and
 * updates, the lowest and highest, member 0's among them, khi the
 * member of the highest chi2, the first of a tie, each member's final
 * chi2 per pick in chi2 (the caller's, nens values), and nused the
 * members at or below chimax */
typedef struct {
    double  chi2lo, chi2hi;
    int     nitlo, nithi, khi;
    double *chi2;
    int     nused;
} ft_etrace;

/* members 1 to nens - 1 (ft_member, fi_invert with o), one after
 * another, from member 0's fine Vp vp0: mean takes the mean of Vp on
 * the fine nodes of the members whose final chi2 per pick is at or
 * below chimax, and sd, when not null, their standard deviation (over
 * their number less 1, 0 with fewer than two), from the running mean
 * and sum of squared deviations updated member by member, in member
 * order; with every member kept, the mean and sd of all nens. et is
 * begun from member 0's by the caller, chi2[0] included. -1 for a
 * member fi_invert refuses, named, and no memory. */
int ft_ensemble(const fi_map *m, const fi_opts *o, const fi_picks *p, const ft_start *st,
                const ft_opts *eo, const double *vp0, double *mean, double *sd, ft_etrace *et,
                gb_error *e);

/* the coverage of the coarse model sc on the fine nodes, in metres,
 * into cov: with FI_RAYS each kept pick's ray (fa_ray), widened to its
 * Fresnel volume with fresnel above 0 (fa_fresnel_row, every
 * receiver's field held), its weights summed per source and the
 * sources' sums in source order; with FI_ADJOINT the adjoint of each
 * source's march with unit weights (fa_adjoint), summed so. sec, when
 * not null and FI_RAYS, takes on each fine node the number of the six
 * 30-degree sectors of direction over 0 to 180 degrees that the rays
 * fill about its nearest coarse node, from the direction of the thin
 * ray at each node of its row (fa_grad of its source's field, the
 * straight segment's for a failed ray); 0 in the air. way, when not
 * null and FI_RAYS, takes on each fine node the ways the thin rays
 * cross its nearest coarse node: 1 for rays with xr > xs, 2 for rays
 * with xr < xs, 3 for both and 0 for none and in the air. with
 * FI_PATHS (sect. 10) each ray is its path (fa_path_ray) through the
 * edges of sc, its directions the gradient of the paths' field; no
 * method adjoint and no fresnel. -1 for a source or a receiver the
 * march or the paths refuse, a ray refused for want of memory, those
 * options with the paths, and no memory. */
int ft_coverage(const fi_map *m, const fi_opts *o, const fi_picks *p, const double *sc,
                double *cov, double *sec, double *way, gb_error *e);

/* ft_coverage's memory in MB at the threads it would take, every
 * receiver's field with fresnel above 0, and with FI_PATHS each
 * thread's work theirs and the edge table; -1 when out of memory
 * counting the receivers or a grid too large for the edges */
double ft_coverage_mb(const fi_map *m, const fi_opts *o, const fi_picks *p);

/* what the checkerboard's inversion did */
typedef struct {
    double *chi2;           /* the caller's, niter + 1 values */
    int     nit;
} ft_ctrace;

/* the checkerboard of sect. 8 on the fine Vp mean: the pattern of
 * +-1 squares of square ncell nodes a side from node (0, 0), mean
 * (1 + chkamp pattern) marched from every source at its picks, plus
 * sigma times a normal from seed in pick order, inverted with o from
 * s0; chk on each ground node the correlation over the ground nodes
 * within half a square of it along each axis between the pattern and
 * the recovered relative change (recovered less mean, over mean), 0
 * where either has no variance there and in the air. with FI_PATHS the
 * times are the paths' through the pattern's edges, made once. the
 * forward's arrays, the table and each thread's marcher or paths' work
 * and field, are freed before the inversion. -1 for a march, the paths
 * or an inversion refused, and no memory. */
int ft_checker(const fi_map *m, const fi_opts *o, const fi_picks *p, const ft_opts *eo,
               const double *s0, const double *mean, double *chk, ft_ctrace *ct, gb_error *e);

/* v as an output holds it: rounded to float when dbl is 0 */
double ft_written(double v, int dbl);

/* the mask: out is mean on the ground nodes the picks constrain and
 * NaN on the others and in the air. a ground node is unconstrained
 * when cov is below covmin (metres), or with sd not null sd / mean is
 * above sdmax, or with chk not null chk is below chkmin, or with way
 * not null its nearest coarse node is not crossed both ways, way below
 * 3 (ft_coverage), or with oth not null (agree=, sect. 12) oth is not
 * above 0 or |mean - oth| is above maxdiff (mean + oth) / 2; each value
 * read as written, rounded to float when dbl is 0, oth as given. cnt
 * takes the ground nodes each rule leaves out, in that order; the
 * masked ground nodes are returned. */
int64_t ft_mask(const fi_map *m, int dbl, const double *mean, const double *cov, double covmin,
                const double *sd, double sdmax, const double *chk, double chkmin,
                const double *way, const double *oth, double maxdiff, double *out,
                int64_t cnt[5]);

#endif /* ACT_FT_TRUST_H */
