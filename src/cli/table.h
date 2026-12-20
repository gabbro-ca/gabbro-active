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
#ifndef ACT_TABLE_H
#define ACT_TABLE_H

#include <stdint.h>
#include "gb/file.h"

/* 1 when f holds float or double samples, the two the tools take. */
int act_is_real(const gb_file *f);

/* 1 when f holds double samples, so an output keeps double. */
int act_is_double(const gb_file *f);

/* every sample of f, read from where f stands, as doubles in a buffer
 * the caller frees: *n of them. a file of another type, or one that
 * ends early, is refused on stderr naming prog and what, the role the
 * file has in the call (xs=, the model), and null comes back. */
double *act_slurp(gb_file *f, const char *prog, const char *what,
                  int64_t *n);

/* open the file a parameter names and read it whole (act_slurp); null
 * with the refusal printed when it cannot be read. */
double *act_slurp_path(const char *path, const char *prog, const char *what,
                       int64_t *n);

#endif /* ACT_TABLE_H */
