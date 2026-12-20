/* the plusminus tool: delay times and the refractor's velocity by the plus-minus method, where reciprocal shots exist.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: Hagedoorn (1959), Geophysical Prospecting 7:158-182,
 *     the plus and minus times of reciprocal shots.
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

#define PROG "plusminus"
#define SPEC "docs/specs/refraction-statics-v1.md sect. 4"
#define NCOL 4

/* a pick by station: its source's and receiver's, and its time */
typedef struct {
    int64_t s, r;
    double  t;
} spick;

/* a value a pair gives a receiver station */
typedef struct {
    int64_t g;
    double  d, v;           /* half the plus time; V2, or 0 for none */
} contrib;

static int by_value(const void *pa, const void *pb)
{
    double a = *(const double *)pa;
    double b = *(const double *)pb;

    return (a > b) - (a < b);
}

static int by_pick(const void *pa, const void *pb)
{
    const spick *a = pa;
    const spick *b = pb;

    if (a->s != b->s) return (a->s > b->s) - (a->s < b->s);
    return (a->r > b->r) - (a->r < b->r);
}

static int by_station(const void *pa, const void *pb)
{
    const contrib *a = pa;
    const contrib *b = pb;

    return (a->g > b->g) - (a->g < b->g);
}

/* the median of v[0..n) as numpy takes it, the mean of the middle
 * two of an even count; v is sorted in place. */
static double median(double *v, int64_t n)
{
    qsort(v, (size_t)n, sizeof *v, by_value);
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

/* the station of position x: the index of the cluster of positions
 * within tol that holds it, by bisection on the clusters' first
 * positions in order. */
static int64_t station_of(const double *pos, int64_t n, double x)
{
    int64_t lo = 0, hi = n - 1;

    while (lo < hi) {
        int64_t mid = (lo + hi + 1) / 2;

        if (pos[mid] <= x) lo = mid;
        else               hi = mid - 1;
    }
    return lo;
}

/* the time of source a at receiver station r, or NAN: the mean of the
 * picks of that pair, which sit together after the sort. */
static double time_of(const spick *p, const int64_t *first, int64_t a,
                      int64_t r)
{
    int64_t lo = first[a], hi = first[a + 1], n = 0;
    double  sum = 0.0;

    while (lo < hi) {
        int64_t mid = (lo + hi) / 2;

        if (p[mid].r < r) lo = mid + 1;
        else              hi = mid;
    }
    for (; lo < first[a + 1] && p[lo].r == r; lo++, n++) sum += p[lo].t;
    return n > 0 ? sum / (double)n : NAN;
}

int gb_tool_plusminus(int argc, char **argv)
{
    gb_args  a;
    gb_error e;
    gb_file *in  = NULL;
    gb_file *out = NULL;
    double  *tab = NULL, *all = NULL, *pos = NULL, *mod = NULL;
    double  *gx = NULL, *gm = NULL, *res = NULL, *tmp = NULL;
    int64_t *first = NULL, *gs = NULL;
    spick   *pk = NULL;
    contrib *cb = NULL;
    double   tol, md0 = 0.0, mdd = 1.0;
    int64_t  n1, nt, np, nk = 0, nall, nst = 0, nsrc, i, j, k;
    int64_t  ncb = 0, cap = 0, npair = 0, nrow = 0, nmod = 0;
    int      nwin, dbl, rc = 0;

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

    tol  = gbcli_float(&a, "tol", 1.0);
    nwin = gbcli_int(&a, "nwin", 5);
    if (!(tol >= 0.0) || nwin < 3 || nwin % 2 == 0) {
        fprintf(stderr, "%s: tol= is not below zero and nwin= is odd and 3 "
                "or more (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if (gbcli_has(&a, "model")) {
        gb_file *m = gb_open_read(gbcli_str(&a, "model", NULL), &e);

        if (m == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
        if (gb_axis_get(m, 1).n != 3) {
            fprintf(stderr, "%s: model= is delaytime's output, n1 = 3 "
                    "(delay, v2, depth), not n1 = %d (%s)\n", PROG,
                    gb_axis_get(m, 1).n, SPEC);
            gb_close(m, &e);
            rc = 1;
            goto done;
        }
        md0 = gb_axis_get(m, 2).o;
        mdd = gb_axis_get(m, 2).d;
        mod = act_slurp(m, PROG, "model=", &nmod);
        gb_close(m, &e);
        if (mod == NULL) { rc = 1; goto done; }
        nmod /= 3;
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

    /* the stations: every position of a kept pick, sorted, and the
     * positions within tol of a cluster's first joined to it. */
    all = malloc((size_t)(2 * np + 1) * sizeof *all);
    pos = malloc((size_t)(2 * np + 1) * sizeof *pos);
    pk  = malloc((size_t)(np + 1) * sizeof *pk);
    if (all == NULL || pos == NULL || pk == NULL) goto oom;
    for (i = 0, nall = 0; i < np; i++) {
        const double *r = tab + i * n1;
        double        t = r[n1 - 1];

        if (!isfinite(r[0]) || !isfinite(r[1]) || !isfinite(t) || !(t > 0.0))
            continue;
        all[nall++] = r[0];
        all[nall++] = r[1];
    }
    qsort(all, (size_t)nall, sizeof *all, by_value);
    for (i = 0; i < nall; i++)
        if (nst == 0 || all[i] - pos[nst - 1] > tol) pos[nst++] = all[i];
    for (i = 0; i < np; i++) {
        const double *r = tab + i * n1;
        double        t = r[n1 - 1];

        if (!isfinite(r[0]) || !isfinite(r[1]) || !isfinite(t) || !(t > 0.0))
            continue;
        pk[nk].s = station_of(pos, nst, r[0]);
        pk[nk].r = station_of(pos, nst, r[1]);
        pk[nk].t = t;
        nk++;
    }
    qsort(pk, (size_t)nk, sizeof *pk, by_pick);

    /* the sources: the stations that fire, each with its picks from
     * first[s] to first[s + 1] in the sorted picks. */
    first = malloc((size_t)(nst + 1) * sizeof *first);
    if (first == NULL) goto oom;
    for (i = 0, j = 0; i <= nst; i++) {
        while (j < nk && pk[j].s < i) j++;
        first[i] = j;
    }
    for (i = 0, nsrc = 0; i < nst; i++) nsrc += first[i + 1] > first[i];

    /* every pair of sources a < b with a reciprocal time, and every
     * receiver station between them with a pick from each. */
    gx  = malloc((size_t)(nst + 1) * sizeof *gx);
    gm  = malloc((size_t)(nst + 1) * sizeof *gm);
    gs  = malloc((size_t)(nst + 1) * sizeof *gs);
    tmp = malloc((size_t)(nst + 1) * sizeof *tmp);
    if (gx == NULL || gm == NULL || gs == NULL || tmp == NULL) goto oom;
    for (i = 0; i < nst; i++) {
        if (first[i + 1] == first[i]) continue;
        for (j = i + 1; j < nst; j++) {
            double  tab1, tba, tr;
            int64_t ia, ib, ng = 0, q;

            if (first[j + 1] == first[j]) continue;
            tab1 = time_of(pk, first, i, j);
            tba  = time_of(pk, first, j, i);
            if (isnan(tab1) && isnan(tba)) continue;
            tr = isnan(tab1) ? tba : isnan(tba) ? tab1 : 0.5 * (tab1 + tba);
            npair++;
            /* the receivers of both, between them: a merge of two
             * lists sorted by station, each pair of a station's picks
             * taken by its mean. */
            ia = first[i];
            ib = first[j];
            while (ia < first[i + 1] && ib < first[j + 1]) {
                int64_t g;
                double  ta, tb;

                if (pk[ia].r < pk[ib].r) { ia++; continue; }
                if (pk[ia].r > pk[ib].r) { ib++; continue; }
                g = pk[ia].r;
                ta = time_of(pk, first, i, g);
                tb = time_of(pk, first, j, g);
                while (ia < first[i + 1] && pk[ia].r == g) ia++;
                while (ib < first[j + 1] && pk[ib].r == g) ib++;
                if (g <= i || g >= j) continue;
                gs[ng] = g;
                gx[ng] = ta + tb - tr;
                gm[ng] = ta - tb;
                ng++;
            }
            if (ncb + ng > cap) {
                contrib *c;

                cap = 2 * (ncb + ng) + 64;
                c   = realloc(cb, (size_t)cap * sizeof *cb);
                if (c == NULL) goto oom;
                cb = c;
            }
            for (q = 0; q < ng; q++) {
                int64_t h = nwin / 2, w, lo;
                double  sx = 0.0, sxx = 0.0, sxy = 0.0, m, x0;

                if (h > q) h = q;
                if (h > ng - 1 - q) h = ng - 1 - q;
                cb[ncb].g = gs[q];
                cb[ncb].d = 0.5 * gx[q];
                cb[ncb].v = 0.0;
                if (2 * h + 1 >= 3) {
                    /* the minus time's slope by least squares about
                     * the window's mean position. */
                    lo = q - h;
                    for (w = 0; w < 2 * h + 1; w++) sx += pos[gs[lo + w]];
                    x0 = sx / (double)(2 * h + 1);
                    for (w = 0; w < 2 * h + 1; w++) {
                        double x = pos[gs[lo + w]] - x0;

                        sxx += x * x;
                        sxy += x * gm[lo + w];
                    }
                    m = sxy / sxx;
                    if (sxx > 0.0 && m > 0.0) cb[ncb].v = 2.0 / m;
                }
                ncb++;
            }
        }
    }
    if (npair == 0) {
        fprintf(stderr, "%s: no pair of the %lld sources has a reciprocal "
                "time, a pick of each at the other's position within tol= "
                "metres; the method needs shots at receivers (%s)\n", PROG,
                (long long)nsrc, SPEC);
        rc = 1;
        goto done;
    }

    /* each receiver station's medians over its pairs */
    qsort(cb, (size_t)ncb, sizeof *cb, by_station);
    res = malloc((size_t)(ncb + 1) * NCOL * sizeof *res);
    if (res == NULL) goto oom;
    for (i = 0; i < ncb; i = j) {
        int64_t nv = 0;

        for (j = i; j < ncb && cb[j].g == cb[i].g; j++) {}
        for (k = i; k < j; k++) tmp[k - i] = cb[k].d;
        res[NCOL * nrow + 0] = pos[cb[i].g];
        res[NCOL * nrow + 1] = median(tmp, j - i);
        for (k = i; k < j; k++)
            if (cb[k].v > 0.0) tmp[nv++] = cb[k].v;
        res[NCOL * nrow + 2] = nv > 0 ? median(tmp, nv) : 0.0;
        res[NCOL * nrow + 3] = (double)(j - i);
        nrow++;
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
        gb_axis r = {0, 1.0, 0.0, "Receiver", NULL};

        r.n = (int)nrow;
        if (gb_axis_set(out, 1, c, &e) != 0 ||
            gb_axis_set(out, 2, r, &e) != 0 ||
            gb_put_string(out, "plusminus_columns", "x,delay,v2,n",
                          &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }
    if (dbl) {
        if (gb_write_doubles(out, res, (size_t)(NCOL * nrow), &e) < 0)
            rc = gbcli_fail(PROG, &e);
    } else {
        float *f = malloc((size_t)(NCOL * nrow + 1) * sizeof *f);

        if (f == NULL) goto oom;
        for (i = 0; i < NCOL * nrow; i++) f[i] = (float)res[i];
        if (gb_write_floats(out, f, (size_t)(NCOL * nrow), &e) < 0)
            rc = gbcli_fail(PROG, &e);
        free(f);
    }
    if (rc != 0) goto done;
    fprintf(stderr, "%s: %lld receivers from %lld pairs of reciprocal "
            "sources (%lld sources, %lld picks)\n", PROG, (long long)nrow,
            (long long)npair, (long long)nsrc, (long long)nk);

    /* the model's delays where these are, as delaytime interpolates
     * them: linear between its nodes, held at its ends. */
    if (mod != NULL && nrow > 0) {
        double ss = 0.0, big = 0.0, sv = 0.0;
        int64_t nv = 0;

        for (i = 0; i < nrow; i++) {
            double  x = res[NCOL * i], f = (x - md0) / mdd, w, dm, vm, dd;
            int64_t q;

            if (nmod == 1 || f <= 0.0) { q = 0; w = 0.0; }
            else if (f >= (double)(nmod - 1)) { q = nmod - 2; w = 1.0; }
            else { q = (int64_t)floor(f); w = f - (double)q; }
            if (nmod == 1) {
                dm = mod[0];
                vm = mod[1];
            } else {
                dm = (1.0 - w) * mod[3 * q] + w * mod[3 * (q + 1)];
                vm = (1.0 - w) * mod[3 * q + 1] + w * mod[3 * (q + 1) + 1];
            }
            dd   = res[NCOL * i + 1] - dm;
            ss  += dd * dd;
            big  = fabs(dd) > big ? fabs(dd) : big;
            if (res[NCOL * i + 2] > 0.0 && vm > 0.0) {
                double r = res[NCOL * i + 2] / vm - 1.0;

                sv += r * r;
                nv++;
            }
        }
        fprintf(stderr, "%s: against model=: delays differ by %.3f ms rms, "
                "%.3f ms at most, over %lld receivers; V2 by %.2f percent "
                "rms over %lld\n", PROG, 1e3 * sqrt(ss / (double)nrow),
                1e3 * big, (long long)nrow,
                nv > 0 ? 100.0 * sqrt(sv / (double)nv) : 0.0,
                (long long)nv);
    }
    goto done;

oom:
    fprintf(stderr, "%s: out of memory\n", PROG);
    rc = 1;
done:
    free(tab);
    free(all);
    free(pos);
    free(mod);
    free(gx);
    free(gm);
    free(gs);
    free(tmp);
    free(res);
    free(first);
    free(pk);
    free(cb);
    gb_close(in, &e);
    if (rc != 0) gb_discard(out);
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
