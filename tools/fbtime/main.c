/* the fbtime tool: first-arrival times through a 2-D Vp grid with topography, by fast marching or shortest paths, at the picks of a pick table.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: after the core's ttfield, its march in two dimensions; fast
 *     marching after Sethian (1996), Proceedings of the National Academy
 *     of Sciences 93(4):1591-1595, doi:10.1073/pnas.93.4.1591, with the
 *     second-order upwind stencil of Sethian (1999), Level Set Methods and
 *     Fast Marching Methods, Cambridge University Press; the discrete
 *     adjoint of the march after the adjoint-state method of Leung and
 *     Qian (2006), Communications in Mathematical Sciences 4(1):249-266,
 *     doi:10.4310/CMS.2006.v4.n1.a10; rays widened to their Fresnel
 *     volumes after Schuster and Quintus-Bosz (1993), Geophysics
 *     58(9):1314-1323, doi:10.1190/1.1443514, and Watanabe, Matsuoka and
 *     Ashida (1999), SEG Technical Program Expanded Abstracts 1999,
 *     1402-1405, doi:10.1190/1.1820777.
 */
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "gb/file.h"
#include "gbcli.h"
#include "gbutil.h"
#include "table.h"
#include "tools.h"
#include "fa_core.h"
#include "fa_paths.h"
#include "fa_picks.h"
#include "fa_surf.h"

#define PROG  "fbtime"
#define SPEC  "docs/specs/first-arrival-tomography-v1.md sect. 2"
#define SPEC3 "docs/specs/first-arrival-tomography-v1.md sect. 3"
#define SPEC4 "docs/specs/first-arrival-tomography-v1.md sect. 4"
#define SPEC6 "docs/specs/first-arrival-tomography-v1.md sect. 6"
#define SPEC9 "docs/specs/first-arrival-tomography-v1.md sect. 9"
#define SPEC10 "docs/specs/first-arrival-tomography-v1.md sect. 10"
#define EDGE  1e-9      /* [spacings] the slack of a station on the grid's first row */

/* a station: its position along the line and its depth */
typedef struct {
    double x, z;
} stn;

/* every sample of the grid as doubles, whatever real type it holds:
 * null with the refusal printed otherwise. */
static double *slurp_grid(gb_file *f, int64_t *n)
{
    gb_error  e;
    gb_format fm = gb_format_get(f);
    int64_t   m  = gb_size(f), i;
    size_t    k  = (size_t)(m > 0 ? m : 1);
    ssize_t   got;
    double   *v;
    void     *b;

    if (act_is_real(f)) return act_slurp(f, PROG, "the velocity grid", n);
    if (fm != GB_NATIVE_INT && fm != GB_NATIVE_SHORT && fm != GB_NATIVE_UCHAR) {
        fprintf(stderr, "%s: the velocity grid is %s, which holds no real values (%s)\n",
                PROG, gb_format_name(fm), SPEC);
        return NULL;
    }
    gb_error_clear(&e);
    v = malloc(k * sizeof *v);
    b = malloc(k * gb_esize(f));
    if (v == NULL || b == NULL) {
        fprintf(stderr, "%s: out of memory reading the velocity grid\n", PROG);
        free(v);
        free(b);
        return NULL;
    }
    if (fm == GB_NATIVE_INT)        got = gb_read_ints(f, b, (size_t)m, &e);
    else if (fm == GB_NATIVE_SHORT) got = gb_read_shorts(f, b, (size_t)m, &e);
    else                            got = gb_read_uchars(f, b, (size_t)m, &e);
    if (got < (ssize_t)m) {
        fprintf(stderr, "%s: the velocity grid %s\n", PROG,
                got < 0 ? gb_error_msg(&e) : "ended early");
        free(v);
        free(b);
        return NULL;
    }
    for (i = 0; i < m; i++)
        v[i] = fm == GB_NATIVE_INT   ? (double)((const int32_t *)b)[i] :
               fm == GB_NATIVE_SHORT ? (double)((const int16_t *)b)[i] :
                                       (double)((const uint8_t *)b)[i];
    free(b);
    *n = m;
    return v;
}

/* a station at x of elevation el (NaN for the surface) placed in the
 * grid: 0, or 1 with the refusal printed, naming who and its row. */
static int place(const fa_grid *g, const fa_surf *sf, const char *who, int64_t row,
                 double x, double el, stn *s)
{
    double zx, z = 0.0;
    double zb = g->oz + (double)(g->nz - 1) * g->dz;

    switch (fa_place(g, sf, x, el, 0.0, &z, &zx)) {
    case FA_PLACE_OK:
        /* a surface above the grid's first row holds no time there (sect. 9) */
        if (z < g->oz - EDGE * g->dz) {
            fprintf(stderr, "%s: the %s of row %lld, at x = %g m and elevation %g m, lies above "
                    "the grid's first row, at elevation %g m (%s)\n", PROG, who,
                    (long long)(row + 1), x, -z + 0.0, -g->oz + 0.0, SPEC9);
            return 1;
        }
        s->x = x;
        s->z = z;
        return 0;
    case FA_PLACE_OFF:
        fprintf(stderr, "%s: the %s of row %lld, at x = %g m, lies outside the grid's x range, "
                "%g to %g m (%s)\n", PROG, who, (long long)(row + 1), x, g->ox,
                g->ox + (double)(g->nx - 1) * g->dx, SPEC);
        return 1;
    case FA_PLACE_NOSURF:
        fprintf(stderr, "%s: the %s of row %lld, at x = %g m, has no ground in its column "
                "(%s)\n", PROG, who, (long long)(row + 1), x, SPEC);
        return 1;
    case FA_PLACE_AIR:
        fprintf(stderr, "%s: the %s of row %lld, at x = %g m and elevation %g m, is in the air: "
                "the surface there is at elevation %g m (%s)\n", PROG, who,
                (long long)(row + 1), x, el, -zx + 0.0, SPEC);
        return 1;
    default:
        fprintf(stderr, "%s: the %s of row %lld, at x = %g m and elevation %g m, lies below the "
                "grid's last row, at elevation %g m (%s)\n", PROG, who, (long long)(row + 1),
                x, el, -zb + 0.0, SPEC);
        return 1;
    }
}

/* the model's top_elevation key on a grid output, when the model has one */
static int put_top(gb_file *f, int has, double top, gb_error *e)
{
    return has ? gb_put_float(f, "top_elevation", top, e) : 0;
}

/* n doubles to f in its type, float or double. */
static int write_as(gb_file *f, int dbl, const double *v, int64_t n, gb_error *e)
{
    float  *s;
    int64_t i;
    int     rc;

    if (dbl) return gb_write_doubles(f, v, (size_t)n, e) < 0 ? -1 : 0;
    s = malloc((size_t)(n > 0 ? n : 1) * sizeof *s);
    if (s == NULL) return gb_error_set(e, GB_E_NOMEM, "out of memory writing");
    for (i = 0; i < n; i++) s[i] = (float)v[i];
    rc = gb_write_floats(f, s, (size_t)n, e) < 0 ? -1 : 0;
    free(s);
    return rc;
}

/* frechetout=: each pick's triplets (row, node, weight), the picks in
 * row order, double; fbtime_failed names the rows whose ray failed,
 * from 0, comma-separated. */
static int write_frechet(gb_file *f, int64_t np, const double *tri, const int64_t *toff,
                         const int64_t *tcnt, const unsigned char *rfail, int64_t ntri,
                         int64_t nfail, gb_error *e)
{
    gb_axis c = {3, 1.0, 0.0, "Column", NULL};
    gb_axis k = {0, 1.0, 0.0, "Share", NULL};
    size_t  cap = (size_t)nfail * 22 + 1, used = 0;
    char   *names;
    int64_t i;
    int     rc;

    if (ntri > INT_MAX)
        return gb_error_set(e, GB_E_RANGE, "frechetout= holds at most %d shares, not %lld (%s)",
                            INT_MAX, (long long)ntri, SPEC3);
    k.n   = (int)ntri;
    names = malloc(cap);
    if (names == NULL) return gb_error_set(e, GB_E_NOMEM, "out of memory writing frechetout=");
    names[0] = '\0';
    for (i = 0; i < np; i++)
        if (rfail[i])
            used += (size_t)snprintf(names + used, cap - used, "%s%lld", used > 0 ? "," : "",
                                     (long long)i);
    rc = gb_format_set(f, GB_NATIVE_DOUBLE, e) != 0 || gb_axis_set(f, 1, c, e) != 0 ||
         gb_axis_set(f, 2, k, e) != 0 ||
         gb_put_string(f, "fbtime_columns", "row,node,weight", e) != 0 ||
         gb_put_string(f, "fbtime_failed", names, e) != 0 ? -1 : 0;
    free(names);
    for (i = 0; rc == 0 && i < np; i++)
        if (tcnt[i] > 0 && gb_write_doubles(f, tri + 3 * toff[i], (size_t)(3 * tcnt[i]), e) < 0)
            rc = -1;
    return rc;
}

int gb_tool_fbtime(int argc, char **argv)
{
    gb_args        a;
    gb_error       e, ebad;
    gb_file       *in  = NULL;
    gb_file       *pf  = NULL;
    gb_file       *out = NULL;
    gb_file       *fo  = NULL;
    gb_file       *co  = NULL;
    gb_file       *ro  = NULL;
    gb_file       *go  = NULL;
    double        *slo = NULL;
    double        *tab = NULL;
    double        *fld = NULL;
    double        *cov = NULL;
    double        *tri = NULL;
    double        *wts = NULL, *gbuf = NULL, *gtot = NULL, *grx = NULL, *grz = NULL, *gwt = NULL;
    double        *rf  = NULL, *ux = NULL, *uz = NULL, *zs = NULL, *px = NULL, *pe = NULL;
    unsigned char *gnd = NULL, *rfail = NULL;
    int64_t       *top = NULL, *map = NULL, *srow = NULL;
    int64_t       *beg = NULL, *list = NULL, *src = NULL, *toff = NULL, *tcnt = NULL;
    int64_t       *uid = NULL, *kr = NULL, *ks = NULL, *rrow = NULL;
    stn           *st  = NULL, *sp = NULL;
    double        *kx  = NULL, *kz = NULL;
    fa_work      **ws  = NULL;
    fa_pwork     **pws = NULL;
    fa_row        *rows = NULL;
    fa_grid        g;
    const char    *ppath, *fpath = NULL, *cpath = NULL, *rpath = NULL, *gpath = NULL, *wpath;
    const char    *spath, *solver;
    const char    *bsec = NULL;
    double         r0, air, fresnel, mem, topel = 0.0;
    int            hastop = 0, paths, star;
    int64_t        nv, nt, n1, np = 0, n = 0, nsrc = 0, ng = 0, nchunk, c0, i, k;
    int64_t        ntri = 0, tcap = 0, nfail = 0, nw = 0, nrs = 0, nsp = 0;
    fa_line        ln;
    fa_surf        sf;
    fa_edgetab     et;
    int            order, dbl, gdbl, tcol, trace, nthr = 1, rc = 0;

    memset(&g, 0, sizeof g);
    memset(&sf, 0, sizeof sf);
    fa_edgetab_init(&et);
    gb_error_clear(&e);
    gb_error_clear(&ebad);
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

    order   = gbcli_int(&a, "order", 2);
    r0      = gbcli_float(&a, "r0", 6.0);
    air     = gbcli_float(&a, "air", 0.0);
    fresnel = gbcli_float(&a, "fresnel", 0.0);
    ppath   = gbcli_str(&a, "picks", NULL);
    spath   = gbcli_str(&a, "surface", NULL);
    solver  = gbcli_str(&a, "solver", "march");
    star    = gbcli_int(&a, "star", 5);
    mem     = gbcli_float(&a, "mem", 2000.0);
    paths   = strcmp(solver, "paths") == 0;
    if (ppath == NULL) {
        fprintf(stderr, "%s: picks= must be given, the pick table of n1 = 3, 4, 6 or 7 (%s)\n",
                PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if ((order != 1 && order != 2) || !(r0 >= 1.0) || !isfinite(r0)) {
        fprintf(stderr, "%s: order= is 1 or 2, and r0= at least 1 (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if (!(air >= 0.0) || !isfinite(air)) {
        fprintf(stderr, "%s: air= is 0 or more and finite, so that every ground node has a "
                "velocity above zero (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }

    /* the solver: fast marching, or shortest paths, which have neither
     * the march's stencil and start, nor its adjoint, nor the Fresnel
     * volumes of its rays (sect. 10); the registry refuses a solver= of
     * another name */
    {
        const char *why = NULL;

        if (star < 1 || star > FA_STAR_MAX)
            why = "star= is 1 to 10";
        else if (!(mem > 0.0) || !isfinite(mem))
            why = "mem= is above zero, in MB";
        else if (paths && gbcli_has(&a, "order"))
            why = "order= is the march's stencil; give solver=march";
        else if (paths && gbcli_has(&a, "r0"))
            why = "r0= is the march's start; give solver=march";
        else if (paths && gbcli_has(&a, "gradout"))
            why = "gradout= is the adjoint of the march; give solver=march";
        else if (paths && gbcli_has(&a, "wts"))
            why = "wts= weights gradout=, the adjoint of the march; give solver=march";
        else if (paths && gbcli_has(&a, "fresnel"))
            why = "fresnel= widens the march's rays; give solver=march";
        if (why != NULL) {
            fprintf(stderr, "%s: %s (%s)\n", PROG, why, SPEC10);
            gbcli_free(&a);
            return 1;
        }
    }
    if (gbcli_output_named(&a, "fieldout", &fpath, &e) != 0 ||
        gbcli_output_named(&a, "covout", &cpath, &e) != 0 ||
        gbcli_output_named(&a, "frechetout", &rpath, &e) != 0 ||
        gbcli_output_named(&a, "gradout", &gpath, &e) != 0) {
        gbcli_free(&a);
        return gbcli_fail(PROG, &e);
    }
    trace = cpath != NULL || rpath != NULL;
    wpath = gbcli_str(&a, "wts", NULL);
    if (wpath != NULL && gpath == NULL) {
        fprintf(stderr, "%s: wts= weights the picks of gradout=, which must be given too (%s)\n",
                PROG, SPEC4);
        gbcli_free(&a);
        return 1;
    }
    if (!(fresnel >= 0.0) || !isfinite(fresnel)) {
        fprintf(stderr, "%s: fresnel= is 0, the thin rays, or a frequency above zero in Hz (%s)\n",
                PROG, SPEC6);
        gbcli_free(&a);
        return 1;
    }
    if (fresnel > 0.0 && !trace) {
        fprintf(stderr, "%s: fresnel= widens the rows of covout= and frechetout=, one of which "
                "must be given too (%s)\n", PROG, SPEC6);
        gbcli_free(&a);
        return 1;
    }

    /* the grid: depth on axis 1, distance on axis 2 */
    in = gb_open_read(gbcli_input(&a, 0), &e);
    if (in == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    {
        gb_axis az = gb_axis_get(in, 1), ax = gb_axis_get(in, 2);

        g.nz = az.n; g.dz = az.d; g.oz = az.o;
        g.nx = ax.n; g.dx = ax.d; g.ox = ax.o;
        /* o1 is depth below the key's elevation, taken as 0 when the key is missing */
        if (gb_get_float(in, "top_elevation", &topel)) {
            hastop = 1;
            g.oz  -= topel;
        }
    }
    n = g.nz * g.nx;
    if (gb_size(in) != n || g.nz < 2 || g.nx < 2 || !(g.dz > 0.0) || !(g.dx > 0.0) ||
        !isfinite(g.dz) || !isfinite(g.dx) || !isfinite(g.oz) || !isfinite(g.ox)) {
        fprintf(stderr, "%s: the velocity is one grid, depth on axis 1 and distance on axis 2, "
                "two nodes or more on each, each spacing above zero, each origin and top_elevation, "
                "when given, finite (%s)\n", PROG, SPEC);
        rc = 1;
        goto done;
    }
    gdbl = act_is_double(in);
    slo  = slurp_grid(in, &nv);
    if (slo == NULL) { rc = 1; goto done; }
    gnd = malloc((size_t)n);
    top = malloc((size_t)g.nx * sizeof *top);
    zs  = malloc((size_t)g.nx * sizeof *zs);
    if (gnd == NULL || top == NULL || zs == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    if (fa_ground(&g, slo, air, gnd, top, &e) != 0) {
        fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC);
        rc = 1;
        goto done;
    }
    for (i = 0; i < n; i++) {
        slo[i] = gnd[i] ? 1.0 / slo[i] : 0.0;
        ng    += gnd[i];
    }

    /* the surface: the grid's own, or with surface= its profile, at or
     * above each column's first ground node (sect. 9) */
    if (spath == NULL) {
        fa_grid_zs(&g, top, zs);
    } else {
        if (fa_read_surface(spath, PROG, SPEC9, &px, &pe, &nsp, &ln) != 0) {
            rc = 1;
            goto done;
        }
        if (fa_profile_zs(&g, px, pe, nsp, top, zs, &e) != 0) {
            fprintf(stderr, "%s: surface=: %s (%s)\n", PROG, gb_error_msg(&e), SPEC9);
            rc = 1;
            goto done;
        }
    }
    sf.zs = zs;
    sf.px = px;
    sf.pe = pe;
    sf.np = nsp;

    /* the picks, and each row's source and receiver in the grid */
    pf = gb_open_read(ppath, &e);
    if (pf == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    n1   = gb_axis_get(pf, 1).n;
    tcol = fa_pick_tcol(n1);
    if (tcol < 0) {
        fprintf(stderr, "%s: the picks are n1 = 3 (xs, xr, time), 4 (xs, xr, distance, time), 6 "
                "(xs, es, xr, er, distance, time) or 7 (the same and the time's uncertainty), not "
                "n1 = %lld (%s)\n", PROG, (long long)n1, SPEC);
        rc = 1;
        goto done;
    }
    dbl  = act_is_double(pf);
    tab  = act_slurp(pf, PROG, "picks=", &nt);
    if (tab == NULL) { rc = 1; goto done; }
    np   = nt / n1;
    st   = malloc((size_t)(np > 0 ? 2 * np : 1) * sizeof *st);
    kx   = malloc((size_t)(np > 0 ? np : 1) * sizeof *kx);
    kz   = malloc((size_t)(np > 0 ? np : 1) * sizeof *kz);
    map  = malloc((size_t)(np > 0 ? np : 1) * sizeof *map);
    src  = malloc((size_t)(np > 0 ? np : 1) * sizeof *src);
    list = malloc((size_t)(np > 0 ? np : 1) * sizeof *list);
    if (st == NULL || kx == NULL || kz == NULL || map == NULL || src == NULL || list == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    for (i = 0; i < np; i++) {
        fa_pick pk;

        fa_pick_get(tab + i * n1, n1, &pk);
        if (place(&g, &sf, "source", i, pk.xs, pk.es, &st[2 * i]) != 0 ||
            place(&g, &sf, "receiver", i, pk.xr, pk.er, &st[2 * i + 1]) != 0) {
            rc = 1;
            goto done;
        }
        kx[i] = st[2 * i].x;
        kz[i] = st[2 * i].z;
    }

    /* the picks' weights for gradout=, one per pick in row order */
    if (wpath != NULL) {
        wts = act_slurp_path(wpath, PROG, "wts=", &nw);
        if (wts == NULL) { rc = 1; goto done; }
        if (nw != np) {
            fprintf(stderr, "%s: wts= holds %lld values, where picks= has %lld picks (%s)\n",
                    PROG, (long long)nw, (long long)np, SPEC4);
            rc = 1;
            goto done;
        }
        for (i = 0; i < np; i++)
            if (!isfinite(wts[i])) {
                fprintf(stderr, "%s: the weight of row %lld in wts= is %g, not finite (%s)\n",
                        PROG, (long long)(i + 1), wts[i], SPEC4);
                rc = 1;
                goto done;
            }
    }

    /* the distinct sources, numbered in the order they first appear */
    nsrc = fa_sources(kx, kz, np, src);
    if (nsrc < 0) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    sp   = malloc((size_t)(nsrc > 0 ? nsrc : 1) * sizeof *sp);
    srow = malloc((size_t)(nsrc > 0 ? nsrc : 1) * sizeof *srow);
    beg  = calloc((size_t)(nsrc + 1), sizeof *beg);
    if (sp == NULL || srow == NULL || beg == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    for (i = np - 1; i >= 0; i--) {
        sp[src[i]]   = st[2 * i];
        srow[src[i]] = i;
        beg[src[i] + 1]++;
    }
    for (k = 0; k < nsrc; k++) beg[k + 1] += beg[k];
    for (k = 0; k < nsrc; k++) map[k] = beg[k];
    for (i = 0; i < np; i++) list[map[src[i]]++] = i;

    /* with fresnel=, the distinct receivers, numbered in the order they
     * first appear (kr[i] row i's), each source's among them or -1
     * (ks), and a row of each for its refusal (rrow): the receivers
     * and then the sources numbered together, so a source on a
     * receiver's station takes its number (sect. 6) */
    if (fresnel > 0.0) {
        int64_t nu = np + nsrc;

        ux   = malloc((size_t)(nu > 0 ? nu : 1) * sizeof *ux);
        uz   = malloc((size_t)(nu > 0 ? nu : 1) * sizeof *uz);
        uid  = malloc((size_t)(nu > 0 ? nu : 1) * sizeof *uid);
        ks   = malloc((size_t)(nsrc > 0 ? nsrc : 1) * sizeof *ks);
        kr   = malloc((size_t)(np > 0 ? np : 1) * sizeof *kr);
        rrow = malloc((size_t)(np > 0 ? np : 1) * sizeof *rrow);
        if (ux == NULL || uz == NULL || uid == NULL || ks == NULL || kr == NULL || rrow == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        for (i = 0; i < np; i++) {
            ux[i] = st[2 * i + 1].x;
            uz[i] = st[2 * i + 1].z;
        }
        for (k = 0; k < nsrc; k++) {
            ux[np + k] = sp[k].x;
            uz[np + k] = sp[k].z;
        }
        if (fa_sources(ux, uz, nu, uid) < 0) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        for (i = 0; i < np; i++) {
            kr[i] = uid[i];
            if (kr[i] == nrs) rrow[nrs++] = i;
        }
        for (k = 0; k < nsrc; k++) ks[k] = uid[np + k] < nrs ? uid[np + k] : -1;
    }

    /* gradout='s receivers and weights in the order of the lists, so a
     * source's run of them is beg[s] on */
    if (gpath != NULL) {
        grx = malloc((size_t)(np > 0 ? np : 1) * sizeof *grx);
        grz = malloc((size_t)(np > 0 ? np : 1) * sizeof *grz);
        gwt = malloc((size_t)(np > 0 ? np : 1) * sizeof *gwt);
        if (grx == NULL || grz == NULL || gwt == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        for (k = 0; k < np; k++) {
            grx[k] = st[2 * list[k] + 1].x;
            grz[k] = st[2 * list[k] + 1].z;
            gwt[k] = wts != NULL ? wts[list[k]] : 1.0;
        }
    }

    /* one marcher per thread; a field per thread, or per source of a
     * chunk of as many when the fields are written, in source order.
     * the rays of a chunk's picks, and with gradout= each source's
     * gradient, are kept until the chunk is done and then summed in
     * source order, so the bytes are the same at any thread count
     * (sect. 3 and 4) */
#ifdef _OPENMP
    nthr = omp_get_max_threads();
#endif
    if (nthr > nsrc) nthr = (int)nsrc;
    if (nthr < 1) nthr = 1;
    nchunk = fpath != NULL || trace || gpath != NULL ? nthr : (nsrc > 0 ? nsrc : 1);

    /* the paths' estimate against mem=, before their arrays: the edge
     * table, and each thread's work and field (sect. 10) */
    if (paths) {
        double mbt = (double)(fa_paths_bytes(&g, star) - fa_pwork_bytes(&g, star)) / 1048576.0;
        double mbw = ((double)fa_pwork_bytes(&g, star) + 8.0 * (double)n) / 1048576.0;
        double mb  = mbt + (double)nthr * mbw;

        if (mb > mem) {
            fprintf(stderr, "%s: solver=paths needs about %.0f MB, %.0f MB for the edge table and "
                    "%.0f MB a thread for %d thread%s, more than mem=%g (%s)\n", PROG, mb, mbt,
                    mbw, nthr, nthr == 1 ? "" : "s", mem, SPEC10);
            rc = 1;
            goto done;
        }
    }
    ws  = calloc((size_t)nthr, sizeof *ws);
    pws = calloc((size_t)nthr, sizeof *pws);
    fld = malloc((size_t)nthr * (size_t)n * sizeof *fld);
    if (ws == NULL || pws == NULL || fld == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    if (gpath != NULL) {
        gbuf = malloc((size_t)nthr * (size_t)n * sizeof *gbuf);
        gtot = calloc((size_t)n, sizeof *gtot);
        if (gbuf == NULL || gtot == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
    }
    if (trace) {
        rows  = calloc((size_t)(np > 0 ? np : 1), sizeof *rows);
        rfail = calloc((size_t)(np > 0 ? np : 1), 1);
        toff  = calloc((size_t)(np > 0 ? np : 1), sizeof *toff);
        tcnt  = calloc((size_t)(np > 0 ? np : 1), sizeof *tcnt);
        cov   = cpath != NULL ? calloc((size_t)n, sizeof *cov) : NULL;
        if (rows == NULL || rfail == NULL || toff == NULL || tcnt == NULL ||
            (cpath != NULL && cov == NULL)) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        for (i = 0; i < np; i++) fa_row_init(&rows[i]);
    }
    for (k = 0; k < nthr; k++) {
        if (paths) pws[k] = fa_pwork_new(&g, star);
        else       ws[k]  = fa_work_new(&g);
        if (paths ? pws[k] == NULL : ws[k] == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
    }
    if (fresnel > 0.0 &&
        (rf = malloc((size_t)(nrs > 0 ? nrs : 1) * (size_t)n * sizeof *rf)) == NULL) {
        fprintf(stderr, "%s: out of memory for the fields of %lld receivers (%s)\n", PROG,
                (long long)nrs, SPEC6);
        rc = 1;
        goto done;
    }

    /* the outputs open before the work, so a refusal there costs none */
    out = gbcli_open_output(&a, 1, &e);
    if (out == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    if (gbcli_stamp(out, gb_tool_find(PROG), &a, 1, &e) != 0 || gb_copy_meta(pf, out, &e) != 0) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    if (fpath != NULL) {
        gb_axis az = gb_axis_get(in, 1), ax = gb_axis_get(in, 2);
        gb_axis as = {0, 1.0, 0.0, "Source", NULL};

        if (nsrc > INT_MAX) {
            fprintf(stderr, "%s: fieldout= holds at most %d sources (%s)\n", PROG, INT_MAX, SPEC);
            rc = 1;
            goto done;
        }
        as.n = (int)nsrc;
        fo   = gb_open_write(fpath, &e);
        if (fo == NULL || gbcli_stamp(fo, gb_tool_find(PROG), &a, 1, &e) != 0 ||
            gb_format_set(fo, gdbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT, &e) != 0 ||
            gb_axis_set(fo, 1, az, &e) != 0 || gb_axis_set(fo, 2, ax, &e) != 0 ||
            gb_axis_set(fo, 3, as, &e) != 0 || gb_put_string(fo, "fbtime_unit", "s", &e) != 0 ||
            put_top(fo, hastop, topel, &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }
    if (cpath != NULL) {
        gb_axis az = gb_axis_get(in, 1), ax = gb_axis_get(in, 2);

        co = gb_open_write(cpath, &e);
        if (co == NULL || gbcli_stamp(co, gb_tool_find(PROG), &a, 1, &e) != 0 ||
            gb_format_set(co, gdbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT, &e) != 0 ||
            gb_axis_set(co, 1, az, &e) != 0 || gb_axis_set(co, 2, ax, &e) != 0 ||
            gb_put_string(co, "fbtime_unit", "m", &e) != 0 || put_top(co, hastop, topel, &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }
    if (rpath != NULL) {
        ro = gb_open_write(rpath, &e);
        if (ro == NULL || gbcli_stamp(ro, gb_tool_find(PROG), &a, 1, &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }
    if (gpath != NULL) {
        gb_axis az = gb_axis_get(in, 1), ax = gb_axis_get(in, 2);

        go = gb_open_write(gpath, &e);
        if (go == NULL || gbcli_stamp(go, gb_tool_find(PROG), &a, 1, &e) != 0 ||
            gb_format_set(go, gdbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT, &e) != 0 ||
            gb_axis_set(go, 1, az, &e) != 0 || gb_axis_set(go, 2, ax, &e) != 0 ||
            gb_put_string(go, "fbtime_unit", "m", &e) != 0 || put_top(go, hastop, topel, &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }

    /* the paths' edges, once for the model and shared by the threads */
    if (paths && fa_edges(&g, slo, gnd, &sf, star, &et, &e) != 0) {
        fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC10);
        rc = 1;
        goto done;
    }

    /* with fresnel=, every receiver's field first, in parallel, each
     * into its own place in rf; the first that fails is named */
    if (rf != NULL) {
        int64_t q, bad = -1;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nthr)
#endif
        for (q = 0; q < nrs; q++) {
            gb_error es;
            int      th = 0;
            stn      r  = st[2 * rrow[q] + 1];

#ifdef _OPENMP
            th = omp_get_thread_num();
#endif
            gb_error_clear(&es);
            if (fa_march(&g, slo, gnd, &sf, r.x, r.z, order, r0, ws[th],
                         rf + (size_t)q * (size_t)n, &es) != 0) {
#ifdef _OPENMP
#pragma omp critical
#endif
                {
                    if (bad < 0 || q < bad) {
                        bad  = q;
                        ebad = es;
                    }
                }
            }
        }
        if (bad >= 0) {
            fprintf(stderr, "%s: the receiver of row %lld: %s (%s)\n", PROG,
                    (long long)(rrow[bad] + 1), gb_error_msg(&ebad), SPEC6);
            rc = 1;
            goto done;
        }
    }

    /* the sources in parallel, each chunk's fields written in order;
     * the first source that fails of the first chunk that holds one is
     * named, the same at any thread count. with covout= or frechetout=
     * each pick's ray is traced down its source's field, its row kept
     * by its place in the source's list; with gradout= the march's
     * adjoint gives the source's gradient, kept by its place in the
     * chunk */
    for (c0 = 0; c0 < nsrc && rc == 0; c0 += nchunk) {
        int64_t c1  = c0 + nchunk < nsrc ? c0 + nchunk : nsrc, s, q;
        int64_t bad = -1;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nthr)
#endif
        for (s = c0; s < c1; s++) {
            gb_error    es;
            double     *t;
            const char *sec = NULL;
            int64_t     p;
            int         th = 0, fail;

#ifdef _OPENMP
            th = omp_get_thread_num();
#endif
            t = fld + (size_t)(fpath != NULL ? s - c0 : th) * (size_t)n;
            gb_error_clear(&es);

            /* the paths' times, or with the march a source on a
             * receiver's station takes its field, marched once, unless
             * gradout= needs the march itself */
            if (paths) {
                fail = fa_paths(&g, &et, sp[s].x, sp[s].z, pws[th], t, &es) != 0;
                sec  = SPEC10;
            } else if (rf != NULL && ks[s] >= 0 && gpath == NULL) {
                memcpy(t, rf + (size_t)ks[s] * (size_t)n, (size_t)n * sizeof *t);
                fail = 0;
            } else {
                fail = fa_march(&g, slo, gnd, &sf, sp[s].x, sp[s].z, order, r0, ws[th], t,
                                &es) != 0;
            }
            for (p = beg[s]; !fail && p < beg[s + 1]; p++) {
                int64_t row = list[p];
                double  rx  = st[2 * row + 1].x, rz = st[2 * row + 1].z;

                if (paths) {
                    tab[row * n1 + tcol] = fa_path_time(&g, &et, pws[th], rx, rz);
                    if (trace && fa_path_ray(&g, &et, pws[th], rx, rz, &rows[p], &es) != 0)
                        fail = 1;
                    continue;
                }
                tab[row * n1 + tcol] = fa_sample(&g, t, rx, rz);
                if (trace &&
                    fa_ray(&g, t, gnd, &sf, rx, rz, sp[s].x, sp[s].z, r0, &rows[p], &es) != 0)
                    fail = 1;
                if (!fail && rf != NULL &&
                    fa_fresnel_row(&g, t, rf + (size_t)kr[row] * (size_t)n, gnd, sp[s].x, sp[s].z,
                                   st[2 * row + 1].x, st[2 * row + 1].z, tab[row * n1 + tcol],
                                   fresnel, rows[p].len, &rows[p], &es) != 0) {
                    fail = 1;
                    sec  = SPEC6;
                }
            }
            if (!fail && gpath != NULL) {
                double *gs = gbuf + (size_t)(s - c0) * (size_t)n;

                memset(gs, 0, (size_t)n * sizeof *gs);
                if (fa_adjoint(&g, slo, gnd, t, ws[th], beg[s + 1] - beg[s], grx + beg[s],
                               grz + beg[s], gwt + beg[s], gs, &es) != 0) {
                    fail = 1;
                    sec  = SPEC4;
                }
            }
            if (fail) {
#ifdef _OPENMP
#pragma omp critical
#endif
                {
                    if (bad < 0 || s < bad) {
                        bad  = s;
                        ebad = es;
                        bsec = sec;
                    }
                }
            }
        }
        if (bad >= 0) {
            fprintf(stderr, "%s: the source of row %lld: %s (%s)\n", PROG,
                    (long long)(srow[bad] + 1), gb_error_msg(&ebad),
                    bsec != NULL ? bsec : trace ? SPEC3 : SPEC);
            rc = 1;
            break;
        }
        for (k = c0; fo != NULL && k < c1; k++)
            if (write_as(fo, gdbl, fld + (size_t)(k - c0) * (size_t)n, n, &e) != 0) {
                rc = gbcli_fail(PROG, &e);
                break;
            }

        /* the chunk's gradients into the sum, in source order */
        for (k = c0; gtot != NULL && rc == 0 && k < c1; k++) {
            const double *gs = gbuf + (size_t)(k - c0) * (size_t)n;

            for (i = 0; i < n; i++) gtot[i] += gs[i];
        }

        /* the chunk's rows into the coverage and the triplets, in
         * source order and within a source in row order */
        for (q = beg[c0]; trace && rc == 0 && q < beg[c1]; q++) {
            fa_row *r   = &rows[q];
            int64_t row = list[q], m;

            for (m = 0; cov != NULL && m < r->n; m++) cov[r->node[m]] += r->w[m];
            rfail[row] = (unsigned char)r->failed;
            nfail     += r->failed;
            if (rpath != NULL) {
                if (ntri + r->n > tcap) {
                    int64_t cap = 2 * tcap > ntri + r->n ? 2 * tcap : ntri + r->n + 1024;
                    double *pt  = realloc(tri, (size_t)cap * 3 * sizeof *pt);

                    if (pt == NULL) {
                        fprintf(stderr, "%s: out of memory keeping frechetout=\n", PROG);
                        rc = 1;
                        break;
                    }
                    tri  = pt;
                    tcap = cap;
                }
                toff[row] = ntri;
                tcnt[row] = r->n;
                for (m = 0; m < r->n; m++) {
                    tri[3 * (ntri + m)]     = (double)row;
                    tri[3 * (ntri + m) + 1] = (double)r->node[m];
                    tri[3 * (ntri + m) + 2] = r->w[m];
                }
                ntri += r->n;
            }
            fa_row_free(r);
        }
    }
    if (rc == 0 && write_as(out, dbl, tab, nt, &e) != 0) rc = gbcli_fail(PROG, &e);
    if (rc == 0 && co != NULL && write_as(co, gdbl, cov, n, &e) != 0) rc = gbcli_fail(PROG, &e);
    if (rc == 0 && go != NULL && write_as(go, gdbl, gtot, n, &e) != 0) rc = gbcli_fail(PROG, &e);
    if (rc == 0 && ro != NULL &&
        write_frechet(ro, np, tri, toff, tcnt, rfail, ntri, nfail, &e) != 0)
        rc = gbcli_fail(PROG, &e);
    if (rc == 0)
        fprintf(stderr, "%s: %lld pick%s from %lld source%s through a grid of %lld by %lld "
                "nodes, %lld of them ground\n", PROG, (long long)np, np == 1 ? "" : "s",
                (long long)nsrc, nsrc == 1 ? "" : "s", (long long)g.nz, (long long)g.nx,
                (long long)ng);
    if (rc == 0 && paths)
        fprintf(stderr, "%s: by shortest paths of star=%d, %lld edges taken (%s)\n", PROG, star,
                (long long)et.nedge, SPEC10);
    if (rc == 0 && trace)
        fprintf(stderr, "%s: %lld of %lld rays failed and were replaced by the straight segment "
                "from receiver to source (%s)\n", PROG, (long long)nfail, (long long)np, SPEC3);
    if (rc == 0 && rf != NULL)
        fprintf(stderr, "%s: the rows widened to their Fresnel volumes at %g Hz, from the fields "
                "of %lld receiver station%s (%s)\n", PROG, fresnel, (long long)nrs,
                nrs == 1 ? "" : "s", SPEC6);

done:
    if (ws != NULL)
        for (k = 0; k < nthr; k++) fa_work_free(ws[k]);
    if (pws != NULL)
        for (k = 0; k < nthr; k++) fa_pwork_free(pws[k]);
    free(ws);
    free(pws);
    fa_edgetab_free(&et);
    free(fld);
    free(slo);
    free(tab);
    free(gnd);
    free(top);
    free(zs);
    free(px);
    free(pe);
    free(map);
    free(srow);
    free(beg);
    free(list);
    free(src);
    free(st);
    free(sp);
    free(kx);
    free(kz);
    if (rows != NULL)
        for (i = 0; i < np; i++) fa_row_free(&rows[i]);
    free(rows);
    free(rfail);
    free(toff);
    free(tcnt);
    free(cov);
    free(tri);
    free(wts);
    free(gbuf);
    free(gtot);
    free(grx);
    free(grz);
    free(gwt);
    free(rf);
    free(ux);
    free(uz);
    free(uid);
    free(kr);
    free(ks);
    free(rrow);
    gb_close(in, &e);
    gb_close(pf, &e);
    if (rc != 0) {
        gb_discard(out);
        gb_discard(fo);
        gb_discard(co);
        gb_discard(ro);
        gb_discard(go);
    }
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(fo, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(co, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(ro, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(go, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
