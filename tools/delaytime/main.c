/* the delaytime tool: a refractor's delay times and velocity along a line from head-wave picks, by regularised least squares.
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
#include "gbcli.h"
#include "tools.h"

/* the least squares live in this sibling's python package (its
 * module delaytime, in the package the launcher names); this shim
 * validates the call against the registry and execs it. */
int gb_tool_delaytime(int argc, char **argv)
{
    return gbcli_python_tool("delaytime", "delaytime", 0, argc, argv);
}
