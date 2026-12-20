/* the statics tool: source and receiver statics to a datum, one shift per trace, from the near-surface model.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: Lawton (1989), Geophysics 54:1289-1296, and Cox (1999),
 *     Static Corrections for Seismic Reflection Surveys, SEG: the
 *     weathered layer's thickness from its delay time and the static to
 *     a datum through it.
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

#define PROG "statics"
#define SPEC "docs/specs/refraction-statics-v1.md sect. 5"

/* the header rows read, in this order */
static const char *const ROWS[] = {"sx", "sy", "gx", "gy", "selev", "gelev",
                                   "scalco", "scalel"};
#define NROWS 8

/* a station along the line: its position and elevation */
typedef struct {
    double s, e;
} stn;

static int by_s(const void *pa, const void *pb)
{
    const stn *a = pa;
    const stn *b = pb;

    return (a->s > b->s) - (a->s < b->s);
}

/* a SEG-Y scalar applied: negative divides, positive multiplies, 0 is
 * none. */
static double scaled(double v, double sc)
{
    if (sc < 0.0) return v / -sc;
    if (sc > 0.0) return v * sc;
    return v;
}

/* the value at x of a field sampled n times from o every d, linear
 * between samples and held at the ends; stride picks a column. */
static double on_grid(const double *f, int64_t n, int stride, double o,
                      double d, double x)
{
    double  u = (x - o) / d, w;
    int64_t i;

    if (n == 1 || u <= 0.0) return f[0];
    if (u >= (double)(n - 1)) return f[(n - 1) * stride];
    i = (int64_t)floor(u);
    w = u - (double)i;
    return (1.0 - w) * f[i * stride] + w * f[(i + 1) * stride];
}

/* the value at x of y sampled at increasing xs (n of them, stride
 * apart in both), linear between and held at the ends. */
static double on_points(const double *xs, const double *ys, int64_t n,
                        int stride, double x)
{
    int64_t lo = 0, hi = n - 1;
    double  w;

    if (x <= xs[0]) return ys[0];
    if (x >= xs[(n - 1) * stride]) return ys[(n - 1) * stride];
    while (hi - lo > 1) {
        int64_t mid = (lo + hi) / 2;

        if (xs[mid * stride] <= x) lo = mid;
        else                       hi = mid;
    }
    w = (x - xs[lo * stride]) / (xs[hi * stride] - xs[lo * stride]);
    return (1.0 - w) * ys[lo * stride] + w * ys[hi * stride];
}

/* every sample of a header table as doubles, int or real. */
static double *slurp_any(gb_file *f, const char *what, int64_t *n)
{
    gb_error e;
    int32_t *iv;
    double  *v;
    int64_t  m = gb_size(f), i;
    ssize_t  got;

    if (gb_format_get(f) != GB_NATIVE_INT) return act_slurp(f, PROG, what, n);
    gb_error_clear(&e);
    iv = malloc((size_t)(m > 0 ? m : 1) * sizeof *iv);
    v  = malloc((size_t)(m > 0 ? m : 1) * sizeof *v);
    if (iv == NULL || v == NULL) {
        fprintf(stderr, "%s: out of memory reading %s\n", PROG, what);
        free(iv);
        free(v);
        return NULL;
    }
    got = gb_read_ints(f, iv, (size_t)m, &e);
    if (got < (ssize_t)m) {
        fprintf(stderr, "%s: %s ended early\n", PROG, what);
        free(iv);
        free(v);
        return NULL;
    }
    for (i = 0; i < m; i++) v[i] = (double)iv[i];
    free(iv);
    *n = m;
    return v;
}

int gb_tool_statics(int argc, char **argv)
{
    gb_args     a;
    gb_error    e;
    gb_file    *f   = NULL;
    gb_file    *out = NULL;
    gb_file    *po  = NULL;
    double     *mod = NULL, *hdr = NULL, *dir = NULL, *res = NULL;
    double     *fd  = NULL;
    stn        *rs  = NULL;
    const char *ppath = NULL;
    double      lx0, ly0, lux, luy, mo, md, v1c = 0.0, vrc = 0.0;
    double      datum = 0.0, flen = 0.0, smin = HUGE_VAL, smax = -HUGE_VAL;
    int64_t     nm, nh, nrow, ntr, ndir = 0, t, i, j, nr = 0, nthin = 0;
    int         row[NROWS], sdep = -1, hasv1, hasdir, hasvr, flat, dbl;
    int         k, rc = 0;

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

    hasv1  = gbcli_has(&a, "v1");
    hasdir = gbcli_has(&a, "direct");
    hasvr  = gbcli_has(&a, "vr");
    flat   = gbcli_has(&a, "datum");
    if (!gbcli_has(&a, "line") || !gbcli_has(&a, "model")) {
        fprintf(stderr, "%s: line= and model= must be given: geometry's "
                "table of stations, whose line_x0, line_y0, line_ux and "
                "line_uy set the positions along the line, and "
                "delaytime's model (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if (hasv1 == hasdir) {
        fprintf(stderr, "%s: give one of v1=, the weathered layer's "
                "velocity in m/s, and direct=, directvel's table of it "
                "along the line (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if (flat == gbcli_has(&a, "fdatum")) {
        fprintf(stderr, "%s: give one of datum=, a flat datum's elevation "
                "in metres, and fdatum=, the length in metres the "
                "receivers' elevations are averaged over for a floating "
                "datum (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    v1c   = gbcli_float(&a, "v1", 0.0);
    vrc   = gbcli_float(&a, "vr", 0.0);
    datum = gbcli_float(&a, "datum", 0.0);
    flen  = gbcli_float(&a, "fdatum", 0.0);
    if ((hasv1 && !(v1c > 0.0)) || (hasvr && !(vrc > 0.0)) ||
        (!flat && !(flen > 0.0))) {
        fprintf(stderr, "%s: v1=, vr= and fdatum= are above zero (%s)\n",
                PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }

    /* the model: delay, v2, depth on its grid along the line */
    f = gb_open_read(gbcli_str(&a, "model", NULL), &e);
    if (f == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    if (gb_axis_get(f, 1).n != 3) {
        fprintf(stderr, "%s: model= is delaytime's output, n1 = 3 (delay, "
                "v2, depth), not n1 = %d (%s)\n", PROG, gb_axis_get(f, 1).n,
                SPEC);
        rc = 1;
        goto done;
    }
    mo  = gb_axis_get(f, 2).o;
    md  = gb_axis_get(f, 2).d;
    dbl = act_is_double(f);
    mod = act_slurp(f, PROG, "model=", &nm);
    gb_close(f, &e);
    f = NULL;
    if (mod == NULL) { rc = 1; goto done; }
    nm /= 3;

    /* the line, from the keys of geometry's table */
    f = gb_open_header(gbcli_str(&a, "line", NULL), &e);
    if (f == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    if (!gb_get_float(f, "line_x0", &lx0) || !gb_get_float(f, "line_y0", &ly0) ||
        !gb_get_float(f, "line_ux", &lux) || !gb_get_float(f, "line_uy", &luy)) {
        fprintf(stderr, "%s: line= carries no line_x0, line_y0, line_ux "
                "and line_uy; geometry writes them on its table of "
                "stations (%s)\n", PROG, SPEC);
        rc = 1;
        goto done;
    }
    gb_close(f, &e);
    f = NULL;

    /* V1 along the line, from directvel's rows (xs, v1, ...) */
    if (hasdir) {
        f = gb_open_read(gbcli_str(&a, "direct", NULL), &e);
        if (f == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
        if (gb_axis_get(f, 1).n != 5) {
            fprintf(stderr, "%s: direct= is directvel's output, n1 = 5 (xs, "
                    "v1, t0, n, rms), not n1 = %d (%s)\n", PROG,
                    gb_axis_get(f, 1).n, SPEC);
            rc = 1;
            goto done;
        }
        dir = act_slurp(f, PROG, "direct=", &ndir);
        gb_close(f, &e);
        f = NULL;
        if (dir == NULL) { rc = 1; goto done; }
        ndir /= 5;
        for (i = 0; i < ndir; i++)
            if (!(dir[5 * i + 1] > 0.0) ||
                (i > 0 && !(dir[5 * i] > dir[5 * (i - 1)]))) {
                fprintf(stderr, "%s: direct= holds a V1 not above zero, or "
                        "sources not in increasing xs, as directvel writes "
                        "them (%s)\n", PROG, SPEC);
                rc = 1;
                goto done;
            }
        if (ndir == 0) {
            fprintf(stderr, "%s: direct= holds no source (%s)\n", PROG, SPEC);
            rc = 1;
            goto done;
        }
    }

    /* the header table, by position: a row per key, a column per
     * trace */
    f = gb_open_read(gbcli_input(&a, 0), &e);
    if (f == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    nrow = gb_axis_get(f, 1).n;
    for (k = 0; k < NROWS; k++) row[k] = -1;
    for (i = 0; i < nrow; i++) {
        char        key[24];
        const char *name;

        snprintf(key, sizeof key, "key%lld", (long long)(i + 1));
        if (!gb_get_string(f, key, &name)) continue;
        for (k = 0; k < NROWS; k++)
            if (strcmp(name, ROWS[k]) == 0) row[k] = (int)i;
        if (strcmp(name, "sdepth") == 0) sdep = (int)i;
    }
    for (k = 0; k < NROWS; k++)
        if (row[k] < 0) {
            fprintf(stderr, "%s: the header table names no row %s; one that "
                    "geometry filled names sx, sy, gx, gy, selev, gelev, "
                    "scalco and scalel (%s)\n", PROG, ROWS[k], SPEC);
            rc = 1;
            goto done;
        }
    hdr = slurp_any(f, "the header table", &nh);
    gb_close(f, &e);
    f = NULL;
    if (hdr == NULL) { rc = 1; goto done; }
    ntr = nrow > 0 ? nh / nrow : 0;
    if (sdep >= 0)
        for (t = 0; t < ntr; t++)
            if (hdr[t * nrow + sdep] != 0.0) {
                fprintf(stderr, "%s: trace %lld has its source below the "
                        "surface (sdepth); a buried source's static is not "
                        "taken (%s)\n", PROG, (long long)(t + 1), SPEC);
                rc = 1;
                goto done;
            }

    /* per trace: the source's and the receiver's position along the
     * line and elevation; the receivers also as stations for the
     * floating datum. */
    res = malloc((size_t)(ntr > 0 ? ntr : 1) * 6 * sizeof *res);
    rs  = malloc((size_t)(ntr > 0 ? ntr : 1) * sizeof *rs);
    fd  = malloc((size_t)(ntr > 0 ? ntr : 1) * 2 * sizeof *fd);
    if (res == NULL || rs == NULL || fd == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    for (t = 0; t < ntr; t++) {
        const double *h  = hdr + t * nrow;
        double        co = h[row[6]], ce = h[row[7]];
        double        sx = scaled(h[row[0]], co), sy = scaled(h[row[1]], co);
        double        gx = scaled(h[row[2]], co), gy = scaled(h[row[3]], co);

        res[6 * t + 0] = (sx - lx0) * lux + (sy - ly0) * luy;
        res[6 * t + 1] = scaled(h[row[4]], ce);
        res[6 * t + 2] = (gx - lx0) * lux + (gy - ly0) * luy;
        res[6 * t + 3] = scaled(h[row[5]], ce);
        rs[t].s = res[6 * t + 2];
        rs[t].e = res[6 * t + 3];
    }

    /* the floating datum: the receivers, one per position, each with
     * the mean elevation of those within fdatum/2 along the line. */
    if (!flat && ntr > 0) {
        qsort(rs, (size_t)ntr, sizeof *rs, by_s);
        for (t = 0; t < ntr; t++)
            if (nr == 0 || rs[t].s > rs[nr - 1].s) rs[nr++] = rs[t];
        for (i = 0; i < nr; i++) {
            double  sum = 0.0;
            int64_t n = 0;

            for (j = 0; j < nr; j++)
                if (fabs(rs[j].s - rs[i].s) <= 0.5 * flen) {
                    sum += rs[j].e;
                    n++;
                }
            fd[2 * i]     = rs[i].s;
            fd[2 * i + 1] = sum / (double)n;
        }
    }

    for (t = 0; t < ntr; t++) {
        double st[2];

        for (k = 0; k < 2; k++) {
            double x  = res[6 * t + 2 * k], el = res[6 * t + 2 * k + 1];
            double dl = on_grid(mod, nm, 3, mo, md, x);
            double v2 = on_grid(mod + 1, nm, 3, mo, md, x);
            double v1 = hasv1 ? v1c : on_points(dir, dir + 1, ndir, 5, x);
            double vr = hasvr ? vrc : v2;
            double ed = flat ? datum : on_points(fd, fd + 1, nr, 2, x);
            double h  = 0.0;

            if (v2 > v1) h = dl * v1 * v2 / sqrt(v2 * v2 - v1 * v1);
            else         nthin++;
            if (!(vr > 0.0)) {
                fprintf(stderr, "%s: V2 of the model is not above zero at "
                        "%.1f m along the line, and no vr= is given (%s)\n",
                        PROG, x, SPEC);
                rc = 1;
                goto done;
            }
            st[k] = -(h / v1 + (el - h - ed) / vr);
            if (st[k] < smin) smin = st[k];
            if (st[k] > smax) smax = st[k];
        }
        res[6 * t + 4] = st[0];
        res[6 * t + 5] = st[1];
    }

    if (gbcli_output_named(&a, "partout", &ppath, &e) != 0) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    out = gbcli_open_output(&a, 1, &e);
    if (out == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    if (gbcli_stamp(out, gb_tool_find(PROG), &a, 1, &e) != 0 ||
        gb_format_set(out, dbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT,
                      &e) != 0) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    {
        gb_axis tr = {0, 1.0, 0.0, "Trace", NULL};

        tr.n = (int)ntr;
        if (gb_axis_set(out, 1, tr, &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }
    for (t = 0; t < ntr && rc == 0; t++) {
        double v = res[6 * t + 4] + res[6 * t + 5];
        float  w = (float)v;

        if ((dbl ? gb_write_doubles(out, &v, 1, &e)
                 : gb_write_floats(out, &w, 1, &e)) < 0)
            rc = gbcli_fail(PROG, &e);
    }
    if (rc == 0 && ppath != NULL) {
        gb_axis c  = {2, 1.0, 0.0, "Part", NULL};
        gb_axis tr = {0, 1.0, 0.0, "Trace", NULL};

        tr.n = (int)ntr;
        po = gb_open_write(ppath, &e);
        if (po == NULL ||
            gbcli_stamp(po, gb_tool_find(PROG), &a, 1, &e) != 0 ||
            gb_format_set(po, dbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT,
                          &e) != 0 ||
            gb_axis_set(po, 1, c, &e) != 0 || gb_axis_set(po, 2, tr, &e) != 0 ||
            gb_put_string(po, "statics_parts", "source,receiver", &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
        for (t = 0; t < ntr && rc == 0; t++) {
            double v[2] = {res[6 * t + 4], res[6 * t + 5]};
            float  w[2] = {(float)v[0], (float)v[1]};

            if ((dbl ? gb_write_doubles(po, v, 2, &e)
                     : gb_write_floats(po, w, 2, &e)) < 0)
                rc = gbcli_fail(PROG, &e);
        }
    }
    if (rc == 0)
        fprintf(stderr, "%s: %lld traces; the stations' statics from %.2f "
                "to %.2f ms; %lld stations with V2 not above V1, given no "
                "weathered layer\n", PROG, (long long)ntr, 1e3 * smin,
                1e3 * smax, (long long)nthin);

done:
    free(mod);
    free(hdr);
    free(dir);
    free(res);
    free(rs);
    free(fd);
    gb_close(f, &e);
    if (rc != 0) {
        gb_discard(out);
        gb_discard(po);
    }
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(po, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
