/* the directvel tool: the direct wave's velocity per source and along the line, from near-offset first breaks.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: Huber (1964), Annals of Mathematical Statistics 35:73-101,
 *     the weights of the reweighted least squares.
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

#define PROG "directvel"
#define SPEC "docs/specs/refraction-statics-v1.md sect. 3"
#define NCOL 5

/* a pick: its source's position, distance and time, and its row */
typedef struct {
    double  xs, d, t;
    int64_t row;
} pick;

/* by source, then by row, so each source's picks are summed in the
 * table's order on every machine whatever its qsort does with ties:
 * the same table gives the same bytes. */
static int by_source(const void *pa, const void *pb)
{
    const pick *a = pa;
    const pick *b = pb;

    if (a->xs < b->xs) return -1;
    if (a->xs > b->xs) return 1;
    return (a->row > b->row) - (a->row < b->row);
}

static int by_value(const void *pa, const void *pb)
{
    double a = *(const double *)pa;
    double b = *(const double *)pb;

    return (a > b) - (a < b);
}

/* t = t0 + d s by least squares niter times, each pass reweighting
 * the picks by huber's weights of width hw, as delaytime does (a row
 * scaled by its weight). 0 with (t0, s, rms), -1 when the distances
 * are all one. w is scratch of n. */
static int fit_line(const pick *p, int64_t n, int niter, double hw,
                    double *w, double *t0, double *s, double *rms)
{
    double  a = 0.0, b = 0.0, ss = 0.0;
    int64_t i;
    int     it;

    for (i = 0; i < n; i++) w[i] = 1.0;
    for (it = 0; it < niter; it++) {
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, r0 = 0.0, r1 = 0.0, dm, det;

        /* the weighted normal equations about the weighted mean
         * distance, so a line far from zero loses no digits. */
        for (i = 0; i < n; i++) {
            double q = w[i] * w[i];

            s0 += q;
            s1 += q * p[i].d;
        }
        dm = s1 / s0;
        for (i = 0; i < n; i++) {
            double q = w[i] * w[i];
            double x = p[i].d - dm;

            s2 += q * x * x;
            r0 += q * p[i].t;
            r1 += q * x * p[i].t;
        }
        det = s2;
        if (!(det > 0.0)) return -1;
        b = r1 / det;
        a = r0 / s0 - b * dm;
        for (i = 0; i < n; i++) {
            double r = fabs(p[i].t - a - b * p[i].d);

            w[i] = r <= hw ? 1.0 : sqrt(hw / r);
        }
    }
    for (i = 0; i < n; i++) {
        double r = p[i].t - a - b * p[i].d;

        ss += r * r;
    }
    *t0  = a;
    *s   = b;
    *rms = sqrt(ss / (double)n);
    return 0;
}

int gb_tool_directvel(int argc, char **argv)
{
    gb_args  a;
    gb_error e;
    gb_file *in  = NULL;
    gb_file *out = NULL;
    double  *tab = NULL;
    double  *w   = NULL;
    double  *res = NULL;
    double  *win = NULL;
    pick    *pk  = NULL;
    double   hw, vmin = HUGE_VAL, vmax = 0.0;
    int64_t  n1, np, nt, nk, i, j, ns = 0, nfew = 0, nbad = 0, nsrc = 0;
    int      niter, nmin, nmed, dbl, rc = 0;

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

    niter = gbcli_int(&a, "niter", 6);
    hw    = gbcli_float(&a, "huber", 0.004);
    nmin  = gbcli_int(&a, "nmin", 3);
    nmed  = gbcli_int(&a, "nmed", 1);
    if (niter < 1 || !(hw > 0.0) || nmin < 2 || nmed < 1 || nmed % 2 == 0) {
        fprintf(stderr, "%s: niter= is 1 or more, huber= above zero, nmin= "
                "2 or more and nmed= odd and positive (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }

    in = gb_open_read(gbcli_input(&a, 0), &e);
    if (in == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    dbl = act_is_double(in);
    n1  = gb_axis_get(in, 1).n;
    if (n1 != 3 && n1 != 4) {
        fprintf(stderr, "%s: the picks are n1 = 4 (xs, xr, distance, time) "
                "or 3 (xs, xr, time), not n1 = %lld (%s)\n", PROG,
                (long long)n1, SPEC);
        rc = 1;
        goto done;
    }
    tab = act_slurp(in, PROG, "the picks", &nt);
    if (tab == NULL) { rc = 1; goto done; }
    np = nt / n1;

    pk  = malloc((size_t)(np > 0 ? np : 1) * sizeof *pk);
    w   = malloc((size_t)(np > 0 ? np : 1) * sizeof *w);
    res = malloc((size_t)(np > 0 ? np : 1) * NCOL * sizeof *res);
    win = malloc((size_t)nmed * sizeof *win);
    if (pk == NULL || w == NULL || res == NULL || win == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    /* a pick with no time or no distance above zero is left out, as
     * delaytime leaves it out. */
    for (i = 0, nk = 0; i < np; i++) {
        const double *r = tab + i * n1;
        double        d = n1 == 4 ? r[2] : fabs(r[1] - r[0]);
        double        t = r[n1 - 1];

        if (!isfinite(r[0]) || !isfinite(r[1]) || !isfinite(d) ||
            !isfinite(t) || !(d > 0.0) || !(t > 0.0))
            continue;
        pk[nk].xs  = r[0];
        pk[nk].d   = d;
        pk[nk].t   = t;
        pk[nk].row = i;
        nk++;
    }
    qsort(pk, (size_t)nk, sizeof *pk, by_source);

    for (i = 0; i < nk; i = j) {
        double t0, s, rms;

        for (j = i + 1; j < nk && pk[j].xs == pk[i].xs; j++) {}
        nsrc++;
        if (j - i < nmin) { nfew++; continue; }
        if (fit_line(pk + i, j - i, niter, hw, w, &t0, &s, &rms) != 0 ||
            !(s > 0.0)) {
            nbad++;
            continue;
        }
        res[NCOL * ns + 0] = pk[i].xs;
        res[NCOL * ns + 1] = 1.0 / s;
        res[NCOL * ns + 2] = t0;
        res[NCOL * ns + 3] = (double)(j - i);
        res[NCOL * ns + 4] = rms;
        ns++;
    }
    if (ns == 0) {
        fprintf(stderr, "%s: no source fitted of %lld: %lld with fewer than "
                "nmin=%d picks, %lld with its picks at one distance or a "
                "slope not above zero (%s)\n", PROG, (long long)nsrc,
                (long long)nfew, nmin, (long long)nbad, SPEC);
        rc = 1;
        goto done;
    }

    /* the running median of V1 along the line, its window shrinking
     * evenly at the ends so it stays centred; the raw values are read
     * from w, which the fits no longer need. */
    for (i = 0; i < ns; i++) w[i] = res[NCOL * i + 1];
    for (i = 0; i < ns; i++) {
        int64_t h = nmed / 2, k;

        if (h > i) h = i;
        if (h > ns - 1 - i) h = ns - 1 - i;
        for (k = 0; k < 2 * h + 1; k++) win[k] = w[i - h + k];
        qsort(win, (size_t)(2 * h + 1), sizeof *win, by_value);
        res[NCOL * i + 1] = win[h];
        if (win[h] < vmin) vmin = win[h];
        if (win[h] > vmax) vmax = win[h];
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
        gb_axis c = {NCOL, 1.0, 0.0, "Column", NULL};
        gb_axis r = {0, 1.0, 0.0, "Source", NULL};

        r.n = (int)ns;
        if (gb_axis_set(out, 1, c, &e) != 0 ||
            gb_axis_set(out, 2, r, &e) != 0 ||
            gb_put_string(out, "directvel_columns", "xs,v1,t0,n,rms",
                          &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }
    if (dbl) {
        if (gb_write_doubles(out, res, (size_t)(NCOL * ns), &e) < 0)
            rc = gbcli_fail(PROG, &e);
    } else {
        float *f = malloc((size_t)(NCOL * ns) * sizeof *f);

        if (f == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        for (i = 0; i < NCOL * ns; i++) f[i] = (float)res[i];
        if (gb_write_floats(out, f, (size_t)(NCOL * ns), &e) < 0)
            rc = gbcli_fail(PROG, &e);
        free(f);
    }
    if (rc == 0)
        fprintf(stderr, "%s: %lld of %lld sources fitted from %lld picks "
                "(%lld with no time or no distance above zero left out), "
                "%lld with fewer than nmin=%d picks, %lld with no slope "
                "above zero; V1 %.1f to %.1f m/s\n", PROG, (long long)ns,
                (long long)nsrc, (long long)nk, (long long)(np - nk),
                (long long)nfew, nmin, (long long)nbad, vmin, vmax);

done:
    free(tab);
    free(pk);
    free(w);
    free(res);
    free(win);
    gb_close(in, &e);
    if (rc != 0) gb_discard(out);
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
