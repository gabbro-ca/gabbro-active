/* the line's surface for the tomography tools, read from surface=: a profile of (distance, elevation) rows or a geometry station table.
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

#include "gb/file.h"
#include "table.h"
#include "fa_surf.h"

/* a station's point, for the sort by s */
typedef struct {
    double  s, z;
    int64_t row;
} spoint;

/* by s, then row, so the first row of each s leads its run whatever
 * qsort does with ties */
static int by_s(const void *pa, const void *pb)
{
    const spoint *a = pa;
    const spoint *b = pb;

    if (a->s < b->s) return -1;
    if (a->s > b->s) return 1;
    return (a->row > b->row) - (a->row < b->row);
}

int fa_read_surface(const char *path, const char *prog, const char *spec,
                    double **px, double **pe, int64_t *np, fa_line *line)
{
    gb_error e;
    gb_file *f;
    double  *t = NULL, *x = NULL, *z = NULL;
    spoint  *p = NULL;
    int64_t  nt = 0, nr, i, n = 0;
    int      n1, rc = 1;

    *px = NULL;
    *pe = NULL;
    *np = 0;
    line->have = 0;
    line->x0 = line->y0 = line->ux = line->uy = 0.0;
    gb_error_clear(&e);
    f = gb_open_read(path, &e);
    if (f == NULL) {
        fprintf(stderr, "%s: surface=: %s (%s)\n", prog, gb_error_msg(&e), spec);
        return 1;
    }
    n1 = gb_axis_get(f, 1).n;
    if (n1 != 2 && n1 != 6) {
        fprintf(stderr, "%s: surface= is rows of (distance, elevation), n1 = 2, or a geometry "
                "station table, n1 = 6, not n1 = %d (%s)\n", prog, n1, spec);
        goto done;
    }
    if (n1 == 6)
        line->have = gb_get_float(f, "line_x0", &line->x0) &&
                     gb_get_float(f, "line_y0", &line->y0) &&
                     gb_get_float(f, "line_ux", &line->ux) &&
                     gb_get_float(f, "line_uy", &line->uy);
    t = act_slurp(f, prog, "surface=", &nt);
    if (t == NULL) goto done;
    nr = nt / n1;
    x  = malloc((size_t)(nr > 0 ? nr : 1) * sizeof *x);
    z  = malloc((size_t)(nr > 0 ? nr : 1) * sizeof *z);
    p  = malloc((size_t)(nr > 0 ? nr : 1) * sizeof *p);
    if (x == NULL || z == NULL || p == NULL) {
        fprintf(stderr, "%s: out of memory reading surface= (%s)\n", prog, spec);
        goto done;
    }

    /* the profile: every row finite, the distances rising */
    if (n1 == 2) {
        for (i = 0; i < nr; i++) {
            x[i] = t[2 * i];
            z[i] = t[2 * i + 1];
            if (!isfinite(x[i]) || !isfinite(z[i]) || (i > 0 && !(x[i] > x[i - 1]))) break;
        }
        if (nr < 2 || i < nr) {
            fprintf(stderr, "%s: surface= holds two rows or more of (distance, elevation), each "
                    "finite, the distances rising (%s)\n", prog, spec);
            goto done;
        }
        n = nr;
    }

    /* the station table: (s, z) of the finite rows, sorted by s, the
     * first row of each s kept */
    if (n1 == 6) {
        int64_t m = 0;

        for (i = 0; i < nr; i++) {
            double s = t[6 * i + 3], el = t[6 * i + 2];

            if (!isfinite(s) || !isfinite(el)) continue;
            p[m].s   = s;
            p[m].z   = el;
            p[m].row = i;
            m++;
        }
        if (m > 1) qsort(p, (size_t)m, sizeof *p, by_s);
        for (i = 0; i < m; i++) {
            if (n > 0 && !(p[i].s > x[n - 1])) continue;
            x[n] = p[i].s;
            z[n] = p[i].z;
            n++;
        }
        if (n < 2) {
            fprintf(stderr, "%s: surface= as a geometry station table holds %lld station%s of "
                    "finite s and z at distinct s, where the profile needs two or more (%s)\n",
                    prog, (long long)n, n == 1 ? "" : "s", spec);
            goto done;
        }
    }
    *px = x;
    *pe = z;
    *np = n;
    x   = NULL;
    z   = NULL;
    rc  = 0;

done:
    free(t);
    free(x);
    free(z);
    free(p);
    gb_close(f, &e);
    return rc;
}
