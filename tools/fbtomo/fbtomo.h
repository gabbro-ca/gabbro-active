/* fbtomo's grid, shortest-path rays and Gauss-Newton inversion, shared by its three sources.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: implements a published method, see docs/specs/first-arrival-tomography-v1.md
 * Algorithm: Moser (1991), shortest paths on a grid; Paige and Saunders (1982), LSQR.
 */
#ifndef FBTOMO_H
#define FBTOMO_H

#include <stdint.h>

/* a piece of a segment inside one cell, or along the boundary of two:
 * the cells as offsets from the segment's origin node (edges) or as
 * grid indices (the joins of sources and receivers). */
typedef struct {
    int    az, ax, bz, bx;      /* b only when two */
    int    two;
    double len;
} fbt_piece;

typedef struct {
    int            nz, nx;      /* cells; depth is the fast axis */
    double         dz, dx, x0;  /* x0: the left edge of the first column */
    unsigned char *ground;      /* per cell, c = ix * nz + iz */
    int            star, nhalf;
    int           *ofz, *ofx;   /* the half offsets */
    int           *kmap;        /* (dz, dx) to half offset, or -1 */
    int           *first;       /* nhalf + 1: each offset's pieces */
    fbt_piece     *piece;
} fbt_grid;

/* the picks, positions in grid index units (depth z, distance x) */
typedef struct {
    int     n;
    double *t, *dist;
    int    *src, *rec;          /* into the source and receiver points */
    int     nsrc, nrec;
    double *sz, *sx, *rz, *rx;
    int    *order, *first;      /* picks of source s: order[first[s]..] */
} fbt_picks;

/* sparse rows, one per pick: ray length times slowness per cell */
typedef struct {
    int64_t *start, *end;
    int32_t *col;
    double  *val;
    int64_t  nnz, cap;
} fbt_rays;

int  fbt_grid_init(fbt_grid *g, int star);
void fbt_grid_free(fbt_grid *g);

/* the predicted time of every pick in the slowness s (per cell); with
 * rays, each pick's row of dt/dln(s) by cell. -1 when memory runs out
 * or a receiver cannot be reached (*bad is then that pick). */
int  fbt_forward(const fbt_grid *g, const double *s, const fbt_picks *p, double *tp, fbt_rays *rays, int *bad);
void fbt_rays_free(fbt_rays *r);

typedef struct {
    const fbt_grid  *g;
    const fbt_picks *p;
    int              nu;        /* unknowns: the ground cells */
    int             *cell;      /* unknown to cell */
    int             *unk;       /* cell to unknown, -1 for air */
    int              npair;
    int             *pa, *pb;   /* neighbouring unknowns */
    double          *pw;
    double           sigma, huber, mu, vmin, vmax;
    int              niter;
} fbt_problem;

typedef struct {
    double *m;                  /* ln slowness per unknown */
    double *tp;                 /* predicted times */
    int    *hits;               /* picks with a ray through each cell */
    double  rms, chi2, misfit, rough, lambda;
    int     iter;
} fbt_fit;

int  fbt_problem_init(fbt_problem *q, const fbt_grid *g, const fbt_picks *p, double hratio);
void fbt_problem_free(fbt_problem *q);
int  fbt_fit_init(fbt_fit *f, const fbt_problem *q);
void fbt_fit_free(fbt_fit *f);
/* ||WJ|| / ||D|| at the model m0, the unit of lambda=; below zero on failure */
double fbt_lambda_unit(const fbt_problem *q, const double *m0);
/* Gauss-Newton from f->m about m0 at the weight lambda */
int  fbt_invert(const fbt_problem *q, const double *m0, double lambda, fbt_fit *f);

#endif /* FBTOMO_H */
