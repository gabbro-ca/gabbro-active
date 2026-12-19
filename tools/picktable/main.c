/* the picktable tool: first breaks joined to the source and receiver positions, as a table of picks.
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
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gb/file.h"
#include "gbcli.h"
#include "gbutil.h"
#include "table.h"
#include "tools.h"

#define PROG "picktable"
#define SPEC "docs/specs/refraction-statics-v1.md sect. 2"

/* the position file a parameter names, its size held to the readings
 * it may take: one value for each of na, or for each of nb. */
static double *positions(const gb_args *a, const char *key, int64_t na,
                         const char *ra, int64_t nb, const char *rb,
                         int64_t *n)
{
    const char *path = gbcli_str(a, key, NULL);
    char        what[16];
    double     *v;

    snprintf(what, sizeof what, "%s=", key);
    v = act_slurp_path(path, PROG, what, n);
    if (v == NULL) return NULL;
    if (*n != na && *n != nb) {
        if (na == nb && strcmp(ra, rb) == 0)
            fprintf(stderr, "%s: %s holds %lld values; it takes one per "
                    "%s (%lld) (%s)\n", PROG, what, (long long)*n, ra,
                    (long long)na, SPEC);
        else
            fprintf(stderr, "%s: %s holds %lld values; it takes one per "
                    "%s (%lld) or one per %s (%lld) (%s)\n", PROG, what,
                    (long long)*n, ra, (long long)na, rb, (long long)nb,
                    SPEC);
        free(v);
        return NULL;
    }
    return v;
}

int gb_tool_picktable(int argc, char **argv)
{
    gb_args     a;
    gb_error    e;
    gb_file    *in  = NULL;
    gb_file    *out = NULL;
    double     *pk  = NULL;
    double     *xs  = NULL;
    double     *xr  = NULL;
    double     *ds  = NULL;
    double     *row = NULL;
    double      dmin, dmax;
    int64_t     n1, n2, ntr, ngath, nxs, nxr, nds, t, kept = 0;
    int64_t     nopick = 0, outside = 0, npk;
    int         dbl, empty, rc = 0;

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

    if (!gbcli_has(&a, "xs") || !gbcli_has(&a, "xr")) {
        fprintf(stderr, "%s: xs= and xr= must be given: the sources' and "
                "the receivers' positions along the line (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    dmin  = gbcli_float(&a, "dmin", 0.0);
    dmax  = gbcli_has(&a, "dmax") ? gbcli_float(&a, "dmax", 0.0) : HUGE_VAL;
    empty = strcmp(gbcli_str(&a, "none", "refuse"), "empty") == 0;
    if (!(dmax >= dmin)) {
        fprintf(stderr, "%s: dmax= is below dmin=; the distances kept run "
                "from dmin= to dmax= (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }

    in = gb_open_read(gbcli_input(&a, 0), &e);
    if (in == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    dbl = act_is_double(in);
    n1  = gb_axis_get(in, 1).n;
    n2  = gb_ndim(in) >= 2 ? gb_axis_get(in, 2).n : 1;
    if (n1 < 1) {
        fprintf(stderr, "%s: the picks hold no row on axis 1\n", PROG);
        rc = 1;
        goto done;
    }
    ntr   = gb_size(in) / n1;
    ngath = n2 > 0 ? ntr / n2 : 0;

    pk = act_slurp(in, PROG, "the picks", &npk);
    if (pk == NULL) { rc = 1; goto done; }
    xs = positions(&a, "xs", ngath, "gather", ntr, "trace", &nxs);
    if (xs == NULL) { rc = 1; goto done; }
    xr = positions(&a, "xr", ntr, "trace", n2, "trace of a gather", &nxr);
    if (xr == NULL) { rc = 1; goto done; }
    if (gbcli_has(&a, "dist")) {
        ds = positions(&a, "dist", ntr, "trace", ntr, "trace", &nds);
        if (ds == NULL) { rc = 1; goto done; }
    }

    row = malloc((size_t)(ntr > 0 ? ntr : 1) * 4 * sizeof *row);
    if (row == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    for (t = 0; t < ntr; t++) {
        double tt = pk[t * n1];
        double s  = xs[nxs == ntr ? t : t / n2];
        double r  = xr[nxr == ntr ? t : t % n2];
        double d  = ds != NULL ? ds[t] : fabs(r - s);

        if (!isfinite(tt) || tt <= 0.0) { nopick++; continue; }
        if (!isfinite(s) || !isfinite(r) || !isfinite(d) ||
            d < dmin || d > dmax) {
            outside++;
            continue;
        }
        row[4 * kept + 0] = s;
        row[4 * kept + 1] = r;
        row[4 * kept + 2] = d;
        row[4 * kept + 3] = tt;
        kept++;
    }
    if (kept == 0 && !empty) {
        fprintf(stderr, "%s: no pick kept of %lld traces: %lld with no "
                "pick, %lld outside dmin= to dmax= or with a position "
                "not finite; widen the distances, or none=empty writes a "
                "table of no rows (%s)\n", PROG, (long long)ntr,
                (long long)nopick, (long long)outside, SPEC);
        rc = 1;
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
        gb_axis c = {4, 1.0, 0.0, "Column", NULL};
        gb_axis p = {0, 1.0, 0.0, "Pick", NULL};

        p.n = (int)kept;
        if (gb_axis_set(out, 1, c, &e) != 0 ||
            gb_axis_set(out, 2, p, &e) != 0 ||
            gb_put_string(out, "picktable_columns", "xs,xr,dist,time",
                          &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }
    if (dbl) {
        if (gb_write_doubles(out, row, (size_t)(4 * kept), &e) < 0)
            rc = gbcli_fail(PROG, &e);
    } else {
        int64_t i;
        float  *f = malloc((size_t)(kept > 0 ? 4 * kept : 1) * sizeof *f);

        if (f == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        for (i = 0; i < 4 * kept; i++) f[i] = (float)row[i];
        if (gb_write_floats(out, f, (size_t)(4 * kept), &e) < 0)
            rc = gbcli_fail(PROG, &e);
        free(f);
    }
    if (rc == 0)
        fprintf(stderr, "%s: %lld of %lld traces kept, %lld with no pick, "
                "%lld outside the distances%s\n", PROG, (long long)kept,
                (long long)ntr, (long long)nopick, (long long)outside,
                kept == 0 ? "; none=empty, so a table of no rows" : "");

done:
    free(pk);
    free(xs);
    free(xr);
    free(ds);
    free(row);
    gb_close(in, &e);
    if (rc != 0) gb_discard(out);
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
