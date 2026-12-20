/* the small tables of the refraction tools, read whole as doubles.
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
#include <stdio.h>
#include <stdlib.h>

#include "table.h"

int act_is_real(const gb_file *f)
{
    gb_format t = gb_format_get(f);

    return t == GB_NATIVE_FLOAT || t == GB_XDR_FLOAT ||
           t == GB_ASCII_FLOAT  || t == GB_NATIVE_DOUBLE;
}

int act_is_double(const gb_file *f)
{
    return gb_format_get(f) == GB_NATIVE_DOUBLE;
}

double *act_slurp(gb_file *f, const char *prog, const char *what,
                  int64_t *n)
{
    gb_error e;
    double  *v;
    float   *s = NULL;
    int64_t  m, i;
    ssize_t  got;

    gb_error_clear(&e);
    if (!act_is_real(f)) {
        fprintf(stderr, "%s: %s is %s; float or double only, run dd "
                "first\n", prog, what, gb_format_name(gb_format_get(f)));
        return NULL;
    }
    m = gb_size(f);
    v = malloc((size_t)(m > 0 ? m : 1) * sizeof *v);
    if (v == NULL) {
        fprintf(stderr, "%s: out of memory reading %s\n", prog, what);
        return NULL;
    }
    if (act_is_double(f)) {
        got = gb_read_doubles(f, v, (size_t)m, &e);
    } else {
        s = malloc((size_t)(m > 0 ? m : 1) * sizeof *s);
        if (s == NULL) {
            fprintf(stderr, "%s: out of memory reading %s\n", prog, what);
            free(v);
            return NULL;
        }
        got = gb_read_floats(f, s, (size_t)m, &e);
        for (i = 0; got >= 0 && i < (int64_t)got; i++) v[i] = (double)s[i];
        free(s);
    }
    if (got < 0) {
        fprintf(stderr, "%s: %s: %s\n", prog, what, gb_error_msg(&e));
        free(v);
        return NULL;
    }
    if ((int64_t)got < m) {
        fprintf(stderr, "%s: %s ended early\n", prog, what);
        free(v);
        return NULL;
    }
    *n = m;
    return v;
}

double *act_slurp_path(const char *path, const char *prog, const char *what,
                       int64_t *n)
{
    gb_error e;
    gb_file *f;
    double  *v;

    gb_error_clear(&e);
    f = gb_open_read(path, &e);
    if (f == NULL) {
        fprintf(stderr, "%s: %s: %s\n", prog, what, gb_error_msg(&e));
        return NULL;
    }
    v = act_slurp(f, prog, what, n);
    gb_close(f, &e);
    return v;
}
