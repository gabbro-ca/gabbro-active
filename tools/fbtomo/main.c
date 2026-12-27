/* the fbtomo tool: first-arrival traveltime tomography, a Vp section from first breaks, blank where unsupported.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: implements a published method, see docs/specs/first-arrival-tomography-v1.md
 * Algorithm: Moser (1991), shortest-path rays in a regularized traveltime tomography; Hansen (1992), the corner of the L-curve.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gb/file.h"
#include "gbcli.h"
#include "gbutil.h"
#include "table.h"
#include "tools.h"
#include "fbtomo.h"

#define PROG "fbtomo"
#define SPEC "docs/specs/first-arrival-tomography-v1.md"
#define MAXNODE 4000000

/* a surface: positions along the line and elevations, x rising */
typedef struct {
    int     n;
    double *x, *z;
    int     has_line;                   /* a geometry table's line */
    double  x0, y0, ux, uy;
} surface;

typedef struct {
    double x, z;
} pair;

/* a model file: values on (depth, x) axes */
typedef struct {
    double *v;
    int     n1, n2;
    double  o1, d1, o2, d2;
} field;

static int refuse(const char *msg)
{
    fprintf(stderr, PROG ": %s (%s)\n", msg, SPEC);
    return 1;
}

static int by_value(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;

    return (x > y) - (x < y);
}

static int by_x(const void *a, const void *b)
{
    double x = ((const pair *)a)->x, y = ((const pair *)b)->x;

    return (x > y) - (x < y);
}

/* linear in (x, y) of n points, held at the ends */
static double interp(const double *x, const double *y, int n, double at)
{
    int lo = 0, hi = n - 1;

    if (at <= x[0]) return y[0];
    if (at >= x[n - 1]) return y[n - 1];
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;

        if (x[mid] <= at) lo = mid;
        else              hi = mid;
    }
    return y[lo] + (y[hi] - y[lo]) * (at - x[lo]) / (x[hi] - x[lo]);
}

/* the elevation of the surface at x, 0 where there is none */
static double elev_at(const surface *sf, double x)
{
    return sf->n > 0 ? interp(sf->x, sf->z, sf->n, x) : 0.0;
}

static int read_surface(const char *path, surface *sf)
{
    gb_error e;
    gb_file *f;
    double  *t = NULL;
    pair    *p = NULL;
    int64_t  m;
    int      n1, i, n, cs = 0, cz = 1, rc = -1;

    gb_error_clear(&e);
    f = gb_open_read(path, &e);
    if (f == NULL) {
        gbcli_fail(PROG, &e);
        return -1;
    }
    n1 = gb_axis_get(f, 1).n;
    if (n1 != 2 && n1 != 6) {
        refuse("topo= is a table of n1 = 2 (position along the line, elevation) or a geometry station table of n1 = 6");
        goto done;
    }
    if (n1 == 6) {
        cs           = 3;
        cz           = 2;
        sf->has_line = gb_get_float(f, "line_x0", &sf->x0) && gb_get_float(f, "line_y0", &sf->y0) &&
                       gb_get_float(f, "line_ux", &sf->ux) && gb_get_float(f, "line_uy", &sf->uy);
    }
    t = act_slurp(f, PROG, "topo=", &m);
    if (t == NULL) goto done;
    n = (int)(m / n1);
    p = malloc((size_t)(n + 1) * sizeof *p);
    sf->x = malloc((size_t)(n + 1) * sizeof *sf->x);
    sf->z = malloc((size_t)(n + 1) * sizeof *sf->z);
    if (!p || !sf->x || !sf->z) goto done;
    for (i = 0, sf->n = 0; i < n; i++) {
        double x = t[i * n1 + cs], z = t[i * n1 + cz];

        if (!isfinite(x) || !isfinite(z)) continue;
        p[sf->n].x = x;
        p[sf->n].z = z;
        sf->n++;
    }
    if (sf->n < 1) {
        refuse("topo= holds no point of finite position and elevation");
        goto done;
    }
    qsort(p, (size_t)sf->n, sizeof *p, by_x);
    for (i = 0, n = 0; i < sf->n; i++) {
        if (n > 0 && !(p[i].x > sf->x[n - 1])) continue;
        sf->x[n]   = p[i].x;
        sf->z[n++] = p[i].z;
    }
    sf->n = n;
    rc    = 0;
done:
    free(t);
    free(p);
    gb_close(f, &e);
    return rc;
}

static int read_field(const char *path, const char *what, field *m, double *top)
{
    gb_error e;
    gb_file *f;
    gb_axis  a1, a2;
    int64_t  n;

    gb_error_clear(&e);
    f = gb_open_read(path, &e);
    if (f == NULL) {
        gbcli_fail(PROG, &e);
        return -1;
    }
    a1    = gb_axis_get(f, 1);
    a2    = gb_axis_get(f, 2);
    m->n1 = a1.n;
    m->o1 = a1.o;
    m->d1 = a1.d;
    m->n2 = a2.n;
    m->o2 = a2.o;
    m->d2 = a2.d;
    if (top != NULL) {
        double v;

        if (gb_get_float(f, "top_elevation", &v)) *top = v;
    }
    m->v = act_slurp(f, PROG, what, &n);
    gb_close(f, &e);
    if (m->v == NULL) return -1;
    if (n != (int64_t)m->n1 * m->n2) {
        fprintf(stderr, PROG ": %s is one section, n1 by n2 (%s)\n", what, SPEC);
        return -1;
    }
    return 0;
}

/* a column of values at depth z: the non-positive ones skipped, the
 * ends held; 0 where the column has none */
static double column_at(const field *m, int i2, double z)
{
    const double *v = m->v + (size_t)i2 * (size_t)m->n1;
    double        za = 0.0, va = 0.0;
    int           i;

    for (i = 0; i < m->n1; i++) {
        double zi = m->o1 + i * m->d1;

        if (!(v[i] > 0.0)) continue;
        if (zi >= z) return va > 0.0 ? va + (v[i] - va) * (z - za) / (zi - za) : v[i];
        za = zi;
        va = v[i];
    }
    return va;
}

static double field_at(const field *m, double z, double x)
{
    double f = (x - m->o2) / m->d2, w, a, b;
    int    i;

    if (f <= 0.0 || m->n2 == 1) return column_at(m, 0, z);
    if (f >= m->n2 - 1) return column_at(m, m->n2 - 1, z);
    i = (int)f;
    w = f - i;
    a = column_at(m, i, z);
    b = column_at(m, i + 1, z);
    if (!(a > 0.0)) return b;
    if (!(b > 0.0)) return a;
    return (1.0 - w) * a + w * b;
}

/* delaytime writes depth 0 where its refractor is no faster than v1:
 * such a node, or any with no depth or no faster v2, takes the values
 * of its usable neighbours, linear between them and held at the ends.
 * Returns the count of usable nodes. */
static int usable_nodes(field *m, double v1)
{
    int i, k, n = 0, last = -1;

    for (i = 0; i < m->n2; i++) {
        double *r = m->v + 3 * (size_t)i;

        if (!(isfinite(r[1]) && isfinite(r[2]) && r[1] > v1 && r[2] > 0.0)) continue;
        for (k = last + 1; k < i; k++) {
            double *q = m->v + 3 * (size_t)k, w = last < 0 ? 1.0 : (double)(k - last) / (i - last);
            double *l = last < 0 ? r : m->v + 3 * (size_t)last;

            q[1] = (1.0 - w) * l[1] + w * r[1];
            q[2] = (1.0 - w) * l[2] + w * r[2];
        }
        last = i;
        n++;
    }
    if (n == 0) return 0;
    for (k = last + 1; k < m->n2; k++) {
        m->v[3 * (size_t)k + 1] = m->v[3 * (size_t)last + 1];
        m->v[3 * (size_t)k + 2] = m->v[3 * (size_t)last + 2];
    }
    if (n < m->n2)
        fprintf(stderr, PROG ": %d of %d refractor= nodes have no depth or no v2 above v1=; filled from their "
                "neighbours\n", m->n2 - n, m->n2);
    return n;
}

/* the v0 and k of least median absolute residual of the times of a
 * gradient, t = (2/k) asinh(k x / (2 v0)); v0 or k above zero is held */
static int fit_gradient(const fbt_picks *p, double *v0, double *grad)
{
    int     step = p->n / 4000 + 1, m = 0, i, a, b, pass;
    double *x = malloc((size_t)p->n * sizeof *x), *t = malloc((size_t)p->n * sizeof *t);
    double *r = malloc((size_t)p->n * sizeof *r);
    double  lv0 = log(50.0), lv1 = log(8000.0), lk0 = log(0.01), lk1 = log(500.0), best = HUGE_VAL;
    double  bv = 1000.0, bk = 1.0;

    if (!x || !t || !r) {
        free(x);
        free(t);
        free(r);
        return -1;
    }
    for (i = 0; i < p->n; i += step)
        if (p->dist[i] > 0.0) {
            x[m]   = p->dist[i];
            t[m++] = p->t[i];
        }
    for (pass = 0; pass < 4 && m > 0; pass++) {
        int na = pass ? 21 : 61, nb = pass ? 21 : 61;

        for (a = 0; a < na; a++) {
            double v = *v0 > 0.0 ? *v0 : exp(lv0 + (lv1 - lv0) * a / (na - 1));

            for (b = 0; b < nb; b++) {
                double k = *grad > 0.0 ? *grad : exp(lk0 + (lk1 - lk0) * b / (nb - 1));
                double med;

                for (i = 0; i < m; i++) r[i] = fabs(t[i] - 2.0 / k * asinh(k * x[i] / (2.0 * v)));
                qsort(r, (size_t)m, sizeof *r, by_value);
                med = r[m / 2];
                if (med < best) {
                    best = med;
                    bv   = v;
                    bk   = k;
                }
                if (*grad > 0.0) break;
            }
            if (*v0 > 0.0) break;
        }
        {
            double dv = (lv1 - lv0) / (na - 1), dk = (lk1 - lk0) / (nb - 1);

            lv0 = log(bv) - dv;
            lv1 = log(bv) + dv;
            lk0 = log(bk) - dk;
            lk1 = log(bk) + dk;
        }
    }
    *v0   = bv;
    *grad = bk;
    free(x);
    free(t);
    free(r);
    return 0;
}

/* the positions of the picks as points in grid units, the distinct
 * ones once, and each pick's index into them */
static int points_of(const double *x, int n, const surface *sf, const fbt_grid *g, double top,
                     double **pz, double **px, int *index, int *count)
{
    pair *s = malloc((size_t)n * sizeof *s);
    int   i, m = 0;

    *pz = malloc((size_t)n * sizeof **pz);
    *px = malloc((size_t)n * sizeof **px);
    if (!s || !*pz || !*px) {
        free(s);
        return -1;
    }
    for (i = 0; i < n; i++) {
        s[i].x = x[i];
        s[i].z = (double)i;
    }
    qsort(s, (size_t)n, sizeof *s, by_x);
    for (i = 0; i < n; i++) {
        if (i == 0 || s[i].x - s[i - 1].x > 1e-6) {
            (*pz)[m] = (top - elev_at(sf, s[i].x)) / g->dz;
            (*px)[m] = (s[i].x - g->x0) / g->dx;
            m++;
        }
        index[(int)s[i].z] = m - 1;
    }
    *count = m;
    free(s);
    return 0;
}

/* the median spacing of the distinct values of x */
static double spacing_of(const double *x, int n)
{
    double *v = malloc((size_t)n * sizeof *v), *d = malloc((size_t)n * sizeof *d), out = 0.0;
    int     i, m = 0;

    if (v && d) {
        memcpy(v, x, (size_t)n * sizeof *v);
        qsort(v, (size_t)n, sizeof *v, by_value);
        for (i = 1; i < n; i++)
            if (v[i] - v[i - 1] > 1e-6) d[m++] = v[i] - v[i - 1];
        if (m > 0) {
            qsort(d, (size_t)m, sizeof *d, by_value);
            out = d[m / 2];
        }
    }
    free(v);
    free(d);
    return out;
}

/* open a side output, stamped, with nax axes; null with the refusal printed */
static gb_file *side_open(const char *path, const gb_args *a, const gb_axis *ax, int nax, gb_format fmt)
{
    gb_error e;
    gb_file *f;
    int      i;

    gb_error_clear(&e);
    f = gb_open_write(path, &e);
    if (f == NULL) {
        gbcli_fail(PROG, &e);
        return NULL;
    }
    if (gbcli_stamp(f, gb_tool_find(PROG), a, 1, &e) != 0 || gb_format_set(f, fmt, &e) != 0) goto bad;
    for (i = 0; i < nax; i++)
        if (gb_axis_set(f, i + 1, ax[i], &e) != 0) goto bad;
    return f;
bad:
    gbcli_fail(PROG, &e);
    gb_discard(f);
    gb_close(f, &e);
    return NULL;
}

static int write_floats(gb_file *f, const double *v, size_t n)
{
    gb_error e;
    float   *s = malloc((n + 1) * sizeof *s);
    size_t   i;
    int      rc = 0;

    gb_error_clear(&e);
    if (s == NULL) return refuse("out of memory");
    for (i = 0; i < n; i++) s[i] = (float)v[i];
    if (gb_write_floats(f, s, n, &e) < 0) rc = gbcli_fail(PROG, &e);
    free(s);
    return rc;
}

static int side_floats(const char *path, const gb_args *a, const gb_axis *ax, const double *v, double top,
                       const char *what)
{
    gb_error e;
    gb_file *f = side_open(path, a, ax, 2, GB_NATIVE_FLOAT);
    int      rc;

    gb_error_clear(&e);
    if (f == NULL) return 1;
    if (gb_put_float(f, "top_elevation", top, &e) != 0 || gb_put_string(f, "fbtomo_output", what, &e) != 0)
        rc = gbcli_fail(PROG, &e);
    else
        rc = write_floats(f, v, (size_t)ax[0].n * (size_t)ax[1].n);
    if (rc) gb_discard(f);
    if (gb_close(f, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    return rc;
}

static int side_table(const char *path, const gb_args *a, const double *v, int n1, int n2, const char *cols)
{
    gb_axis  ax[2] = {{0, 1.0, 0.0, "Column", NULL}, {0, 1.0, 0.0, "Row", NULL}};
    gb_error e;
    gb_file *f;
    int      rc = 0;

    gb_error_clear(&e);
    ax[0].n = n1;
    ax[1].n = n2;
    f = side_open(path, a, ax, 2, GB_NATIVE_DOUBLE);
    if (f == NULL) return 1;
    if (gb_put_string(f, "fbtomo_columns", cols, &e) != 0 ||
        gb_write_doubles(f, v, (size_t)n1 * (size_t)n2, &e) < 0)
        rc = gbcli_fail(PROG, &e);
    if (rc) gb_discard(f);
    if (gb_close(f, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    return rc;
}

/* the corner of the L-curve: the interior point of greatest curvature
 * through its two neighbours, turning as a corner does */
static int corner_of(const double *x, const double *y, int n)
{
    int    i, best = n / 2;
    double most = -HUGE_VAL;

    for (i = 1; i + 1 < n; i++) {
        double ax = x[i] - x[i - 1], ay = y[i] - y[i - 1];
        double bx = x[i + 1] - x[i], by = y[i + 1] - y[i];
        double cx = x[i + 1] - x[i - 1], cy = y[i + 1] - y[i - 1];
        double d = hypot(ax, ay) * hypot(bx, by) * hypot(cx, cy), k;

        if (!(d > 1e-12)) continue;
        k = -2.0 * (ax * by - ay * bx) / d;
        if (k > most) {
            most = k;
            best = i;
        }
    }
    return best;
}

int gb_tool_fbtomo(int argc, char **argv)
{
    static const char *side_keys[] = {"full", "cover", "spread", "startout", "pred", "lcurve", "jvsout"};
    enum { FULL, COVER, SPREAD, START, PRED, LCURVE, JVS, NSIDE };
    const char *side[NSIDE] = {NULL}, *topo, *start, *refr, *choose, *cells, *agree;
    gb_args     a;
    gb_error    e;
    gb_file    *in = NULL, *out = NULL;
    surface     sf;
    fbt_grid    g;
    fbt_picks   p;
    fbt_problem q;
    fbt_fit     fit, one;
    field       mstart, mrefr, magree;
    double     *tab = NULL, *xs = NULL, *xr = NULL, *s0 = NULL, *m0 = NULL, *mm = NULL, *curve = NULL;
    double     *ms = NULL, *vp = NULL, *full = NULL, *spread = NULL, *mean = NULL, *m2 = NULL, *vst = NULL;
    double      dx, dz, zmax, top, low, xmin, xmax, dmax, v0, grad, v1, sigma, lambda, lmax, lmin, unit = 0.0;
    double      hratio, damp, maxspread, maxdiff, chosen = 0.0;
    int         star, niter, nlambda, minhit, ensemble, n1, i, j, c, ncell = 0, nrow, rc = 0, nens = 0, best = 0;
    int64_t     nt, nsup = 0, nground = 0;
    gb_axis     ax[2];

    memset(&sf, 0, sizeof sf);
    memset(&g, 0, sizeof g);
    memset(&p, 0, sizeof p);
    memset(&q, 0, sizeof q);
    memset(&fit, 0, sizeof fit);
    memset(&one, 0, sizeof one);
    memset(&mstart, 0, sizeof mstart);
    memset(&mrefr, 0, sizeof mrefr);
    memset(&magree, 0, sizeof magree);
    gb_error_clear(&e);
    if (gbcli_parse(&a, gb_tool_find(PROG), argc, argv, &e) != 0) {
        gbcli_free(&a);
        return gbcli_fail(PROG, &e);
    }
    if (a.describe) {
        gbcli_describe(gb_tool_find(PROG));
        gbcli_free(&a);
        return 0;
    }
    if (a.version) {
        printf("%s %s\n", PROG, GB_VERSION);
        gbcli_free(&a);
        return 0;
    }
    if (gbcli_wants_usage(&a, argc)) {
        gbcli_usage(gb_tool_find(PROG), a.help);
        rc = a.help ? 0 : 1;
        gbcli_free(&a);
        return rc;
    }

    topo      = gbcli_str(&a, "topo", NULL);
    start     = gbcli_str(&a, "start", NULL);
    refr      = gbcli_str(&a, "refractor", NULL);
    cells     = gbcli_str(&a, "jvscells", NULL);
    agree     = gbcli_str(&a, "agree", NULL);
    maxdiff   = gbcli_float(&a, "maxdiff", 0.2);
    choose    = gbcli_str(&a, "choose", "lcurve");
    dx        = gbcli_float(&a, "dx", 0.0);
    dz        = gbcli_float(&a, "dz", 0.0);
    zmax      = gbcli_float(&a, "zmax", 0.0);
    star      = gbcli_int(&a, "star", 5);
    sigma     = gbcli_float(&a, "sigma", 0.002);
    v0        = gbcli_float(&a, "v0", 0.0);
    grad      = gbcli_float(&a, "grad", 0.0);
    v1        = gbcli_float(&a, "v1", 0.0);
    lambda    = gbcli_float(&a, "lambda", 0.0);
    nlambda   = gbcli_int(&a, "nlambda", 8);
    lmax      = gbcli_float(&a, "lmax", 10.0);
    lmin      = gbcli_float(&a, "lmin", 0.1);
    niter     = gbcli_int(&a, "niter", 10);
    hratio    = gbcli_float(&a, "hratio", 3.0);
    damp      = gbcli_float(&a, "damp", 0.01);
    minhit    = gbcli_int(&a, "minhit", 3);
    maxspread = gbcli_float(&a, "maxspread", 0.1);
    ensemble  = gbcli_bool(&a, "ensemble", 1);

    for (i = 0; i < NSIDE; i++)
        if (gbcli_output_named(&a, side_keys[i], &side[i], &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    if ((gbcli_has(&a, "dx") && !(dx > 0.0)) || (gbcli_has(&a, "dz") && !(dz > 0.0)) ||
        (gbcli_has(&a, "zmax") && !(zmax > 0.0))) {
        rc = refuse("dx=, dz= and zmax= are above zero, in metres");
        goto done;
    }
    if (star < 1 || star > 10 || !(sigma > 0.0) || niter < 0 || nlambda < 3 || !(lmin > 0.0 && lmax > lmin) ||
        lambda < 0.0 || !(hratio > 0.0) || damp < 0.0 || minhit < 1 || !(maxspread > 0.0) || !(maxdiff > 0.0)) {
        rc = refuse("star= is 1 to 10; sigma=, hratio=, maxspread=, maxdiff= and lmin= are above zero, lmax= above lmin=; "
                    "niter=, lambda= and damp= not below zero; nlambda= 3 or more; minhit= 1 or more");
        goto done;
    }
    if (strcmp(choose, "lcurve") != 0 && strcmp(choose, "chi") != 0) {
        rc = refuse("choose= is lcurve or chi");
        goto done;
    }
    if (refr != NULL && !(v1 > 0.0)) {
        rc = refuse("refractor= is delaytime's model and needs v1=, the velocity above it, m/s");
        goto done;
    }
    if (refr != NULL && start != NULL) {
        rc = refuse("start= and refractor= are two start models; give one");
        goto done;
    }
    if ((cells == NULL) != (side[JVS] == NULL) || (cells != NULL && !gbcli_has(&a, "jvsdepth"))) {
        rc = refuse("jvscells=, jvsdepth= and jvsout= go together");
        goto done;
    }

    /* the picks */
    in = gb_open_read(gbcli_input(&a, 0), &e);
    if (in == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    n1 = gb_axis_get(in, 1).n;
    if (n1 != 3 && n1 != 4) {
        fprintf(stderr, PROG ": the picks are n1 = 4 (xs, xr, distance, time) or 3 (xs, xr, time), not n1 = %d "
                "(%s)\n", n1, SPEC);
        rc = 1;
        goto done;
    }
    tab = act_slurp(in, PROG, "the picks", &nt);
    if (tab == NULL) { rc = 1; goto done; }
    nrow   = (int)(nt / n1);
    xs     = malloc((size_t)(nrow + 1) * sizeof *xs);
    xr     = malloc((size_t)(nrow + 1) * sizeof *xr);
    p.t    = malloc((size_t)(nrow + 1) * sizeof *p.t);
    p.dist = malloc((size_t)(nrow + 1) * sizeof *p.dist);
    if (!xs || !xr || !p.t || !p.dist) goto oom;
    xmin = HUGE_VAL;
    xmax = -HUGE_VAL;
    dmax = 0.0;
    for (i = 0; i < nrow; i++) {
        const double *r = tab + (size_t)i * (size_t)n1;
        double        t = r[n1 - 1], d = n1 == 4 ? fabs(r[2]) : fabs(r[1] - r[0]);

        if (!isfinite(r[0]) || !isfinite(r[1]) || !isfinite(d) || !isfinite(t) || !(t > 0.0)) continue;
        xs[p.n]     = r[0];
        xr[p.n]     = r[1];
        p.t[p.n]    = t;
        p.dist[p.n] = d;
        p.n++;
        xmin = fmin(xmin, fmin(r[0], r[1]));
        xmax = fmax(xmax, fmax(r[0], r[1]));
        dmax = fmax(dmax, d);
    }
    if (p.n < 1 || !(xmax > xmin)) {
        rc = refuse("no usable pick: a row of finite positions apart and a time above zero");
        goto done;
    }

    /* the grid */
    if (topo != NULL && read_surface(topo, &sf) != 0) { rc = 1; goto done; }
    top = -HUGE_VAL;
    low = HUGE_VAL;
    for (i = 0; i < p.n; i++) {
        top = fmax(top, fmax(elev_at(&sf, xs[i]), elev_at(&sf, xr[i])));
        low = fmin(low, fmin(elev_at(&sf, xs[i]), elev_at(&sf, xr[i])));
    }
    for (i = 0; i < sf.n; i++)
        if (sf.x[i] > xmin && sf.x[i] < xmax) {
            top = fmax(top, sf.z[i]);
            low = fmin(low, sf.z[i]);
        }
    if (dx == 0.0) dx = 0.5 * spacing_of(xr, p.n);
    if (dx == 0.0) dx = (xmax - xmin) / 100.0;
    if (dz == 0.0) dz = dx;
    if (zmax == 0.0) zmax = dmax / 3.0 + (top - low);
    g.dx = dx;
    g.dz = dz;
    g.x0 = xmin;
    g.nx = (int)ceil((xmax - xmin) / dx - 1e-9);
    g.nz = (int)ceil(zmax / dz - 1e-9);
    if (g.nx < 1) g.nx = 1;
    if (g.nz < 1) g.nz = 1;
    if ((double)(g.nx + 1) * (double)(g.nz + 1) > MAXNODE) {
        rc = refuse("the grid has over 4e6 nodes; widen dx= or dz=, or lessen zmax=");
        goto done;
    }
    ncell = g.nx * g.nz;
    g.ground = calloc((size_t)ncell, 1);
    if (g.ground == NULL || fbt_grid_init(&g, star) != 0) goto oom;
    for (j = 0; j < g.nx; j++) {
        double left = g.x0 + j * dx, right = left + dx, high = fmax(elev_at(&sf, left), elev_at(&sf, right));
        int    k;

        for (k = 0; k < sf.n; k++)
            if (sf.x[k] > left && sf.x[k] < right) high = fmax(high, sf.z[k]);
        for (i = 0; i < g.nz; i++)
            if ((i + 1) * dz > top - high + 1e-9) {
                g.ground[j * g.nz + i] = 1;
                nground++;
            }
    }

    p.src = malloc((size_t)p.n * sizeof *p.src);
    p.rec = malloc((size_t)p.n * sizeof *p.rec);
    if (!p.src || !p.rec) goto oom;
    if (points_of(xs, p.n, &sf, &g, top, &p.sz, &p.sx, p.src, &p.nsrc) != 0 ||
        points_of(xr, p.n, &sf, &g, top, &p.rz, &p.rx, p.rec, &p.nrec) != 0)
        goto oom;
    for (i = 0; i < p.n; i++)
        if (p.sz[p.src[i]] >= g.nz || p.rz[p.rec[i]] >= g.nz) {
            rc = refuse("zmax= is above a source or a receiver; it reaches from the highest surface point to below "
                        "the lowest");
            goto done;
        }
    /* by reciprocity the paths start from the side with fewer points */
    if (p.nrec < p.nsrc) {
        double *z = p.sz, *x = p.sx;
        int    *idx = p.src, n = p.nsrc;

        p.sz   = p.rz;
        p.sx   = p.rx;
        p.src  = p.rec;
        p.nsrc = p.nrec;
        p.rz   = z;
        p.rx   = x;
        p.rec  = idx;
        p.nrec = n;
    }
    p.order = malloc((size_t)p.n * sizeof *p.order);
    p.first = calloc((size_t)p.nsrc + 1, sizeof *p.first);
    if (!p.order || !p.first) goto oom;
    for (i = 0; i < p.n; i++) p.first[p.src[i] + 1]++;
    for (i = 0; i < p.nsrc; i++) p.first[i + 1] += p.first[i];
    {
        int *at = malloc((size_t)p.nsrc * sizeof *at);

        if (at == NULL) goto oom;
        memcpy(at, p.first, (size_t)p.nsrc * sizeof *at);
        for (i = 0; i < p.n; i++) p.order[at[p.src[i]]++] = i;
        free(at);
    }

    /* the start model, velocities on the ground cells */
    if (fbt_problem_init(&q, &g, &p, hratio) != 0 || fbt_fit_init(&fit, &q) != 0) goto oom;
    q.sigma = sigma;
    q.huber = gbcli_float(&a, "huber", 1.5);
    q.vmin  = gbcli_float(&a, "vmin", 100.0);
    q.vmax  = gbcli_float(&a, "vmax", 8000.0);
    q.niter = niter;
    if (!(q.huber > 0.0 && q.vmin > 0.0 && q.vmax > q.vmin)) {
        rc = refuse("huber= and vmin= are above zero and vmax= above vmin=");
        goto done;
    }
    if (start != NULL) {
        double ftop = top;

        if (read_field(start, "start=", &mstart, &ftop) != 0) { rc = 1; goto done; }
        mstart.o1 += top - ftop;
    } else if (refr != NULL) {
        if (read_field(refr, "refractor=", &mrefr, NULL) != 0) { rc = 1; goto done; }
        if (mrefr.n1 != 3) {
            rc = refuse("refractor= is delaytime's output, n1 = 3 (delay, v2, depth)");
            goto done;
        }
        if (usable_nodes(&mrefr, v1) == 0) {
            rc = refuse("refractor= has no node with a depth above zero and v2 above v1=");
            goto done;
        }
    } else if (!(v0 > 0.0 && grad > 0.0)) {
        if (fit_gradient(&p, &v0, &grad) != 0) goto oom;
    }
    vst = malloc((size_t)ncell * sizeof *vst);
    m0  = malloc((size_t)q.nu * sizeof *m0);
    mm  = malloc((size_t)q.nu * sizeof *mm);
    if (!vst || !m0 || !mm) goto oom;
    for (c = 0; c < ncell; c++) {
        int    iz = c % g.nz, ix = c / g.nz;
        double x = g.x0 + (ix + 0.5) * dx, depth = (iz + 0.5) * dz, below, v;

        vst[c] = 0.0;
        if (!g.ground[c]) continue;
        below = fmax(0.0, depth - (top - elev_at(&sf, x)));
        if (start != NULL) {
            v = field_at(&mstart, depth, x);
            if (!(v > 0.0)) {
                rc = refuse("start= holds no velocity above zero in a column of the grid");
                goto done;
            }
        } else if (refr != NULL) {
            double  f = (x - mrefr.o2) / mrefr.d2, w, h, v2;
            int     k = 0, k1;

            if (f < 0.0) f = 0.0;
            if (f > mrefr.n2 - 1) f = mrefr.n2 - 1;
            k  = (int)f;
            k1 = k + 1 < mrefr.n2 ? k + 1 : k;
            w  = f - k;
            h  = (1.0 - w) * mrefr.v[3 * k + 2] + w * mrefr.v[3 * k1 + 2];
            v2 = (1.0 - w) * mrefr.v[3 * k + 1] + w * mrefr.v[3 * k1 + 1];
            v  = below < h || !(v2 > 0.0) ? v1 : v2;
        } else {
            v = v0 + grad * below;
        }
        v      = v < q.vmin ? q.vmin : v > q.vmax ? q.vmax : v;
        vst[c] = v;
        m0[q.unk[c]] = -log(v);
    }

    /* the inversion: a ladder of weights, or one */
    memcpy(fit.m, m0, (size_t)q.nu * sizeof *m0);
    curve = calloc((size_t)nlambda * 3, sizeof *curve);
    if (curve == NULL) goto oom;
    if (niter == 0) {
        q.mu = 0.0;
        if (fbt_invert(&q, m0, 0.0, &fit) != 0) goto lost;
        nlambda  = 0;
        ensemble = 0;
    } else {
        unit = fbt_lambda_unit(&q, m0);
        if (unit < 0.0) goto lost;
        q.mu = damp * unit;
        if (lambda > 0.0) {
            chosen  = lambda;
            nlambda = 0;
            if (fbt_invert(&q, m0, chosen * unit, &fit) != 0) goto lost;
        } else {
            double *lx = malloc((size_t)nlambda * sizeof *lx), *ly = malloc((size_t)nlambda * sizeof *ly);

            ms = malloc((size_t)nlambda * (size_t)q.nu * sizeof *ms);
            if (!lx || !ly || !ms) {
                free(lx);
                free(ly);
                goto oom;
            }
            best = -1;
            for (i = 0; i < nlambda; i++) {
                double rel = lmax * pow(lmin / lmax, (double)i / (nlambda - 1));

                if (fbt_invert(&q, m0, rel * unit, &fit) != 0) {
                    free(lx);
                    free(ly);
                    goto lost;
                }
                memcpy(ms + (size_t)i * (size_t)q.nu, fit.m, (size_t)q.nu * sizeof *ms);
                curve[3 * i]     = rel;
                curve[3 * i + 1] = fit.rms;
                curve[3 * i + 2] = fit.rough;
                lx[i]            = log(fit.misfit + 1e-12);
                ly[i]            = log(fit.rough + 1e-3);
                if (best < 0 && fit.chi2 <= 1.0 && strcmp(choose, "chi") == 0) best = i;
            }
            if (strcmp(choose, "chi") != 0) best = corner_of(lx, ly, nlambda);
            else if (best < 0) best = nlambda - 1;
            free(lx);
            free(ly);
            chosen = curve[3 * best];
            /* the chosen rung again from itself, for its times and hits */
            memcpy(fit.m, ms + (size_t)best * (size_t)q.nu, (size_t)q.nu * sizeof *ms);
            q.niter = 0;
            if (fbt_invert(&q, m0, chosen * unit, &fit) != 0) goto lost;
            q.niter = niter;
        }
    }

    /* the ensemble: the start scaled four ways at the chosen weight,
     * and the start itself at a third and three times it */
    vp     = calloc((size_t)ncell, sizeof *vp);
    full   = calloc((size_t)ncell, sizeof *full);
    spread = calloc((size_t)ncell, sizeof *spread);
    mean   = calloc((size_t)ncell, sizeof *mean);
    m2     = calloc((size_t)ncell, sizeof *m2);
    s0     = malloc((size_t)q.nu * sizeof *s0);
    if (!vp || !full || !spread || !mean || !m2 || !s0) goto oom;
    for (j = 0; j < (ensemble ? 7 : 1); j++) {
        const double *m = fit.m;

        if (j > 0) {
            double weight = chosen * (j == 5 ? 1.0 / 3.0 : j == 6 ? 3.0 : 1.0);
            int    u;

            if (one.m == NULL && fbt_fit_init(&one, &q) != 0) goto oom;
            for (u = 0; u < q.nu; u++) {
                double z = ((q.cell[u] % g.nz) + 0.5) / g.nz, f = 1.0;

                if (j == 1) f = 0.75;
                if (j == 2) f = 1.33;
                if (j == 3) f = 0.7 + 0.6 * z;
                if (j == 4) f = 1.3 - 0.6 * z;
                s0[u] = m0[u] - log(f);
            }
            memcpy(one.m, s0, (size_t)q.nu * sizeof *s0);
            if (fbt_invert(&q, s0, weight * unit, &one) != 0) goto lost;
            m = one.m;
        }
        nens++;
        for (i = 0; i < q.nu; i++) {
            double v = exp(-m[i]), d;

            c        = q.cell[i];
            d        = v - mean[c];
            mean[c] += d / nens;
            m2[c]   += d * (v - mean[c]);
        }
    }

    /* what is supported */
    for (c = 0; c < ncell; c++) {
        if (!g.ground[c]) continue;
        full[c]   = exp(-fit.m[q.unk[c]]);
        spread[c] = nens > 1 ? sqrt(m2[c] / nens) / mean[c] : 0.0;
        if (niter == 0 || (fit.hits[c] >= minhit && (!ensemble || spread[c] <= maxspread))) {
            vp[c] = full[c];
            nsup++;
        }
    }
    /* a second start's section: a cell the two disagree on is not reported */
    if (agree != NULL) {
        if (read_field(agree, "agree=", &magree, NULL) != 0) { rc = 1; goto done; }
        if (magree.n1 != g.nz || magree.n2 != g.nx || fabs(magree.d1 - dz) > 1e-4 * dz ||
            fabs(magree.d2 - dx) > 1e-4 * dx || fabs(magree.o2 - (g.x0 + 0.5 * dx)) > 1e-3 * dx) {
            rc = refuse("agree= is a full= section on this run's grid: the same picks, topo=, dx=, dz= and zmax=");
            goto done;
        }
        for (c = 0; c < ncell; c++) {
            double other = magree.v[c];

            if (!(vp[c] > 0.0)) continue;
            if (!(other > 0.0) || fabs(vp[c] - other) > maxdiff * 0.5 * (vp[c] + other)) {
                vp[c] = 0.0;
                nsup--;
            }
        }
    }

    /* air takes the value below it, for the modelling tools */
    for (j = 0; j < g.nx; j++) {
        double v = 0.0;

        for (i = g.nz - 1; i >= 0; i--) {
            if (full[j * g.nz + i] > 0.0) v = full[j * g.nz + i];
            else full[j * g.nz + i] = v;
        }
    }

    memset(ax, 0, sizeof ax);
    ax[0].n     = g.nz;
    ax[0].d     = dz;
    ax[0].o     = 0.5 * dz;
    ax[0].label = "Depth";
    ax[0].unit  = "m";
    ax[1].n     = g.nx;
    ax[1].d     = dx;
    ax[1].o     = g.x0 + 0.5 * dx;
    ax[1].label = "Distance";
    ax[1].unit  = "m";

    out = gbcli_open_output(&a, 1, &e);
    if (out == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    if (gbcli_stamp(out, gb_tool_find(PROG), &a, 1, &e) != 0 || gb_format_set(out, GB_NATIVE_FLOAT, &e) != 0 ||
        gb_axis_set(out, 1, ax[0], &e) != 0 || gb_axis_set(out, 2, ax[1], &e) != 0 ||
        gb_put_float(out, "top_elevation", top, &e) != 0 ||
        gb_put_float(out, "fbtomo_rms", fit.rms, &e) != 0 ||
        gb_put_float(out, "fbtomo_chi2", fit.chi2, &e) != 0 ||
        gb_put_float(out, "fbtomo_lambda", chosen, &e) != 0 ||
        gb_put_int(out, "fbtomo_picks", p.n, &e) != 0) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    if ((rc = write_floats(out, vp, (size_t)ncell)) != 0) goto done;

    if (side[FULL] && (rc = side_floats(side[FULL], &a, ax, full, top, "start model for FWI, not masked"))) goto done;
    if (side[START] && (rc = side_floats(side[START], &a, ax, vst, top, "start model"))) goto done;
    if (side[SPREAD] && (rc = side_floats(side[SPREAD], &a, ax, spread, top, "relative spread"))) goto done;
    if (side[COVER]) {
        for (c = 0; c < ncell; c++) mean[c] = fit.hits[c];
        if ((rc = side_floats(side[COVER], &a, ax, mean, top, "picks through each cell"))) goto done;
    }
    if (side[PRED]) {
        double *t = malloc((size_t)p.n * 5 * sizeof *t);

        if (t == NULL) goto oom;
        for (i = 0; i < p.n; i++) {
            t[5 * i]     = xs[i];
            t[5 * i + 1] = xr[i];
            t[5 * i + 2] = p.t[i];
            t[5 * i + 3] = fit.tp[i];
            t[5 * i + 4] = p.t[i] - fit.tp[i];
        }
        rc = side_table(side[PRED], &a, t, 5, p.n, "xs,xr,time,predicted,residual");
        free(t);
        if (rc) goto done;
    }
    if (side[LCURVE]) {
        if (nlambda == 0) {
            curve = realloc(curve, 3 * sizeof *curve);
            if (curve == NULL) goto oom;
            curve[0] = chosen;
            curve[1] = fit.rms;
            curve[2] = fit.rough;
        }
        if ((rc = side_table(side[LCURVE], &a, curve, 3, nlambda ? nlambda : 1, "lambda,rms,roughness"))) goto done;
    }

    /* the refraction rows of jointvs, one per cell and depth where the
     * section is half supported or more about it */
    if (side[JVS]) {
        double  win = gbcli_float(&a, "jvswin", 2.0 * dz), wx = gbcli_float(&a, "jvsx", 5.0 * dx);
        double  depth[32], *cl = NULL, *rows = NULL;
        char    list[512];
        char   *tok;
        int     nd = 0, ncl, k, nr = 0;
        int64_t m;

        snprintf(list, sizeof list, "%s", gbcli_str(&a, "jvsdepth", ""));
        for (tok = strtok(list, ","); tok != NULL && nd < 32; tok = strtok(NULL, ",")) {
            char *end;

            depth[nd] = strtod(tok, &end);
            if (end == tok || *end != '\0' || !(depth[nd] > 0.0)) {
                rc = refuse("jvsdepth= is a list of depths below the surface, m, above zero");
                goto done;
            }
            nd++;
        }
        cl = act_slurp_path(cells, PROG, "jvscells=", &m);
        if (cl == NULL) { rc = 1; goto done; }
        ncl  = (int)(m / 5);
        rows = malloc((size_t)(ncl * nd + 1) * 7 * sizeof *rows);
        if (rows == NULL) { free(cl); goto oom; }
        for (k = 0; k < ncl; k++) {
            double x = cl[5 * k + 2];

            if (sf.has_line) x = (cl[5 * k + 2] - sf.x0) * sf.ux + (cl[5 * k + 3] - sf.y0) * sf.uy;
            for (j = 0; j < nd; j++) {
                double sv = 0.0, ss = 0.0;
                int    n = 0, have = 0;

                for (c = 0; c < ncell; c++) {
                    double xc = g.x0 + (c / g.nz + 0.5) * dx;
                    double below = (c % g.nz + 0.5) * dz - (top - elev_at(&sf, xc));

                    if (!g.ground[c] || fabs(xc - x) > wx || below < 0.0 || fabs(below - depth[j]) > win) continue;
                    n++;
                    if (!(vp[c] > 0.0)) continue;
                    have++;
                    sv += vp[c];
                    ss += spread[c];
                }
                if (have == 0 || 2 * have < n) continue;
                rows[7 * nr]     = 0.0;
                rows[7 * nr + 1] = sv / have;
                rows[7 * nr + 2] = fmax(0.05, nens > 1 ? ss / have : 0.1);
                rows[7 * nr + 3] = 4.0;
                rows[7 * nr + 4] = 0.0;
                rows[7 * nr + 5] = k;
                rows[7 * nr + 6] = depth[j];
                nr++;
            }
        }
        rc = side_table(side[JVS], &a, rows, 7, nr, "f,value,sigma,type,mode,cell,depth");
        fprintf(stderr, PROG ": %d refraction rows from %d cells and %d depths\n", nr, ncl, nd);
        free(cl);
        free(rows);
        if (rc) goto done;
    }

    if (start == NULL && refr == NULL) fprintf(stderr, PROG ": start v0 = %.0f m/s, gradient %.3g 1/s\n", v0, grad);
    fprintf(stderr, PROG ": %d picks on %d x %d cells; lambda %.3g, rms %.3g ms, chi2 %.3g; %.0f%% of the ground "
            "supported\n", p.n, g.nz, g.nx, chosen, 1e3 * fit.rms, fit.chi2,
            nground ? 100.0 * (double)nsup / (double)nground : 0.0);
    goto done;
lost:
    rc = refuse("the paths could not be run: out of memory, or a receiver no path reaches");
    goto done;
oom:
    rc = refuse("out of memory");
done:
    free(tab);
    free(xs);
    free(xr);
    free(s0);
    free(m0);
    free(mm);
    free(curve);
    free(ms);
    free(vp);
    free(full);
    free(spread);
    free(mean);
    free(magree.v);
    free(m2);
    free(vst);
    free(mstart.v);
    free(mrefr.v);
    free(sf.x);
    free(sf.z);
    free(p.t);
    free(p.dist);
    free(p.src);
    free(p.rec);
    free(p.sz);
    free(p.sx);
    free(p.rz);
    free(p.rx);
    free(p.order);
    free(p.first);
    fbt_fit_free(&fit);
    fbt_fit_free(&one);
    fbt_problem_free(&q);
    fbt_grid_free(&g);
    gb_close(in, &e);
    if (rc != 0) gb_discard(out);
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
