/* the fbtomo tool: first-arrival tomography, a 2-D Vp grid under a line with topography from a pick table.
 *
 * Written by Aaron Girard, Center for Wave Phenomena,
 * Colorado School of Mines, December 2026.
 *
 * Copyright 2026 The gabbro authors
 *
 * SPDX-License-Identifier: Apache-2.0
 * SPDX-FileCopyrightText: 2026 The gabbro authors
 * Provenance: original work.
 * Algorithm: regularized first-arrival tomography after Zelt and Barton
 *     (1998), Journal of Geophysical Research 103(B4):7187-7210,
 *     doi:10.1029/97JB03536, the smoothing relaxed from strong to weak;
 *     CGLS on the augmented system after the core's raytomo, the solver
 *     after Paige and Saunders (1982), ACM Transactions on Mathematical
 *     Software 8(1):43-71, doi:10.1145/355984.355989; the weights of
 *     outlying picks after Huber (1964), Annals of Mathematical
 *     Statistics 35:73-101; rays widened to their Fresnel volumes after
 *     Schuster and Quintus-Bosz (1993), Geophysics 58(9):1314-1323,
 *     doi:10.1190/1.1443514, and Watanabe, Matsuoka and Ashida (1999),
 *     SEG Technical Program Expanded Abstracts 1999, 1402-1405,
 *     doi:10.1190/1.1820777; the gradient by the adjoint state of the
 *     march after Leung and Qian (2006), Communications in
 *     Mathematical Sciences 4(1):249-266, doi:10.4310/CMS.2006.v4.n1.a10,
 *     and Taillandier, Noble, Chauris and Calandra (2009), Geophysics
 *     74(6):WCB1-WCB10, doi:10.1190/1.3250266, minimized by a
 *     quasi-Newton method of limited memory, the two-loop recursion of
 *     Nocedal (1980), Mathematics of Computation 35(151):773-782,
 *     doi:10.1090/S0025-5718-1980-0572855-7, and Liu and Nocedal
 *     (1989), Mathematical Programming 45(1-3):503-528,
 *     doi:10.1007/BF01589116, with the line search of sufficient
 *     decrease of Armijo (1966), Pacific Journal of Mathematics
 *     16(1):1-3, doi:10.2140/pjm.1966.16.1; the start's top layer
 *     taken as shown by the criterion of Schwarz (1978), The Annals
 *     of Statistics 6(2):461-464, doi:10.1214/aos/1176344136; the
 *     weight at the L-curve's corner after Hansen (1992), SIAM
 *     Review 34(4):561-580, doi:10.1137/1034115, its rule and the
 *     fill of the refractor's nodes ported from this repository's
 *     earlier fbtomo, PR #17.
 */
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gb/file.h"
#include "gbcli.h"
#include "gbutil.h"
#include "table.h"
#include "tools.h"
#include "../fbtime/fa_core.h"
#include "../fbtime/fa_paths.h"
#include "../fbtime/fa_picks.h"
#include "../fbtime/fa_surf.h"
#include "inv.h"
#include "trust.h"

#define PROG   "fbtomo"
#define SPEC   "docs/specs/first-arrival-tomography-v1.md sect. 5"
#define SPEC2  "docs/specs/first-arrival-tomography-v1.md sect. 2"
#define SPEC3  "docs/specs/first-arrival-tomography-v1.md sect. 3"
#define SPEC6  "docs/specs/first-arrival-tomography-v1.md sect. 6"
#define SPEC7  "docs/specs/first-arrival-tomography-v1.md sect. 7"
#define SPEC8  "docs/specs/first-arrival-tomography-v1.md sect. 8"
#define SPEC9  "docs/specs/first-arrival-tomography-v1.md sect. 9"
#define SPEC10 "docs/specs/first-arrival-tomography-v1.md sect. 10"
#define SPEC11 "docs/specs/first-arrival-tomography-v1.md sect. 11"
#define SPEC12 "docs/specs/first-arrival-tomography-v1.md sect. 12"
#define EDGE  1e-9      /* [spacings] the slack of a point on an edge */
#define MB    1048576.0 /* [bytes] a MB of the memory estimate */
#define MOST  0.9       /* the covered share the rule of both ways leaves out for its note */
#define NDEP  32        /* jvsdepth='s depths at most */
#define GTOL  1e-6      /* [spacings, m] agree='s axes and its top_elevation against the run's */

/* the defaults of sect. 5 */
#define D_LAM0   100.0
#define D_LAMMIN 3.0
#define D_HV     0.5

static const char *plural(int64_t n)
{
    return n == 1 ? "" : "s";
}

/* the start line's clause of the direct waves' gradient (sect. 5): its
 * segment's picks and two lines, the top layer's thickness hl, and the
 * breaks the picks show, the outer ones' x_c */
static void direct_clause(const fi_direct *dl, double hl)
{
    int64_t k;

    fprintf(stderr, "the direct waves' gradient fitted to the %lld picks to %.6g m (t = d / %.6g "
            "m/s there, then t = %.6g ms + d / %.6g m/s; n ln(SSR_joint / SSR_two) = %.4g, above "
            "2 ln n = %.4g), a top layer %.4g m thick, ", (long long)dl->nseg, dl->xc, dl->v1,
            1e3 * dl->ti, dl->v2, dl->stat, dl->thr, hl);
    if (dl->nbrk < 2)
        fprintf(stderr, "the only break the picks show");
    else
        fprintf(stderr, "the innermost of the %lld breaks the picks show, the other%s at ",
                (long long)dl->nbrk, plural(dl->nbrk - 1));
    for (k = 0; k + 1 < dl->nbrk; k++)
        fprintf(stderr, "%s%.6g%s", k == 0 ? "" : k + 2 == dl->nbrk ? " and " : ", ", dl->xo[k],
                k + 2 == dl->nbrk ? " m" : "");
}

/* the depth of the profile's surface at x, linear between its points
 * and held at the end ones beyond them */
static double surf_at(const double *px, const double *pe, int64_t n, double x)
{
    return -fa_profile_elev(px, pe, n, x);
}

/* start='s velocity at (z, x) of its own frame: bilinear between the
 * four nodes about the point, the point held to the grid and an axis of
 * one node taken as the same everywhere along it; a node not finite or
 * not above zero (air) is read as the first node below it in its
 * column that is, and dropped when none is. NaN when all four are. */
static double start_at(const double *v, int64_t n1, int64_t n2, double d1, double d2,
                       double o1, double o2, double z, double x)
{
    double  u = n2 > 1 ? (x - o2) / d2 : 0.0, w = n1 > 1 ? (z - o1) / d1 : 0.0;
    double  fu, fw, cw[4], sum = 0.0, acc = 0.0;
    int64_t i1, i2, c1[4], c2[4];
    int     k;

    u  = u < 0.0 ? 0.0 : u > (double)(n2 - 1) ? (double)(n2 - 1) : u;
    w  = w < 0.0 ? 0.0 : w > (double)(n1 - 1) ? (double)(n1 - 1) : w;
    i2 = (int64_t)floor(u);
    i1 = (int64_t)floor(w);
    if (i2 > n2 - 2) i2 = n2 > 1 ? n2 - 2 : 0;
    if (i1 > n1 - 2) i1 = n1 > 1 ? n1 - 2 : 0;
    fu = n2 > 1 ? u - (double)i2 : 0.0;
    fw = n1 > 1 ? w - (double)i1 : 0.0;
    c1[0] = i1;     c2[0] = i2;     cw[0] = (1.0 - fw) * (1.0 - fu);
    c1[1] = i1 + 1; c2[1] = i2;     cw[1] = fw * (1.0 - fu);
    c1[2] = i1;     c2[2] = i2 + 1; cw[2] = (1.0 - fw) * fu;
    c1[3] = i1 + 1; c2[3] = i2 + 1; cw[3] = fw * fu;
    for (k = 0; k < 4; k++) {
        int64_t a = c1[k];

        if (!(cw[k] > 0.0)) continue;
        while (a < n1 && !(isfinite(v[c2[k] * n1 + a]) && v[c2[k] * n1 + a] > 0.0)) a++;
        if (a >= n1) continue;
        acc += cw[k] * v[c2[k] * n1 + a];
        sum += cw[k];
    }
    return sum > 0.0 ? acc / sum : NAN;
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

/* an output named by a parameter, opened and stamped before the work,
 * or null with nothing to open */
static gb_file *open_side(const char *path, const gb_args *a, gb_error *e, int *rc)
{
    gb_file *f;

    if (path == NULL) return NULL;
    f = gb_open_write(path, e);
    if (f == NULL || gbcli_stamp(f, gb_tool_find(PROG), a, 1, e) != 0) {
        *rc = gbcli_fail(PROG, e);
        gb_discard(f);
        gb_close(f, e);
        return NULL;
    }
    return f;
}

/* a grid's axes, type and unit (none when null) on f: the solver's
 * grid, depth on axis 1 below the highest surface elevation top, which
 * the top_elevation key carries (sect. 1) */
static int grid_axes(gb_file *f, const fa_grid *g, double top, int dbl, const char *unit,
                     gb_error *e)
{
    gb_axis az = {0, 0.0, 0.0, "Depth", "m"}, ax = {0, 0.0, 0.0, "Distance", "m"};

    az.n = (int)g->nz;
    az.d = g->dz;
    az.o = g->oz + top;
    ax.n = (int)g->nx;
    ax.d = g->dx;
    ax.o = g->ox;
    return gb_format_set(f, dbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT, e) != 0 ||
           gb_axis_set(f, 1, az, e) != 0 || gb_axis_set(f, 2, ax, e) != 0 ||
           gb_put_float(f, "top_elevation", top, e) != 0 ||
           (unit != NULL && gb_put_string(f, "fbtomo_unit", unit, e) != 0) ? -1 : 0;
}

/* a vector of n values on axis 1 */
static int vec_axes(gb_file *f, int64_t n, int dbl, const char *label, const char *unit,
                    gb_error *e)
{
    gb_axis a1 = {0, 1.0, 0.0, NULL, NULL};

    a1.n     = (int)n;
    a1.label = label;
    return gb_format_set(f, dbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT, e) != 0 ||
           gb_axis_set(f, 1, a1, e) != 0 ||
           (unit != NULL && gb_put_string(f, "fbtomo_unit", unit, e) != 0) ? -1 : 0;
}

/* lcurveout='s table: (lambda, chi2, roughness) by n rungs (sect. 11) */
static int rung_axes(gb_file *f, int n, int dbl, gb_error *e)
{
    gb_axis c = {3, 1.0, 0.0, "Column", NULL};
    gb_axis r = {0, 1.0, 0.0, "Rung", NULL};

    r.n = n;
    return gb_format_set(f, dbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT, e) != 0 ||
           gb_axis_set(f, 1, c, e) != 0 || gb_axis_set(f, 2, r, e) != 0 ||
           gb_put_string(f, "fbtomo_columns", "lambda,chi2,roughness", e) != 0 ? -1 : 0;
}

/* jvsout='s table: jointvs' seven columns by n rows (sect. 12) */
static int jvs_axes(gb_file *f, int64_t n, int dbl, gb_error *e)
{
    gb_axis c = {7, 1.0, 0.0, "Column", NULL};
    gb_axis r = {0, 1.0, 0.0, "Row", NULL};

    r.n = (int)n;
    return gb_format_set(f, dbl ? GB_NATIVE_DOUBLE : GB_NATIVE_FLOAT, e) != 0 ||
           gb_axis_set(f, 1, c, e) != 0 || gb_axis_set(f, 2, r, e) != 0 ||
           gb_put_string(f, "fbtomo_columns", "f,value,sigma,type,mode,cell,depth", e) != 0 ?
           -1 : 0;
}

/* jvsdepth='s comma list into dep: 1 to NDEP depths, each above zero
 * and finite; their count, or -1 */
static int depth_list(const char *s, double *dep)
{
    const char *p = s;
    int         n = 0;

    for (;;) {
        char  *end;
        double v = strtod(p, &end);

        if (end == p || n == NDEP || !(v > 0.0) || !isfinite(v)) return -1;
        dep[n++] = v;
        if (*end == '\0') return n;
        if (*end != ',') return -1;
        p = end + 1;
    }
}

/* a pick's two stations, for the search of reciprocal pairs */
typedef struct {
    double  ax, az, bx, bz;
    int64_t k;
} pair_key;

static int cmp4(double a0, double a1, double a2, double a3, double b0, double b1, double b2,
                double b3)
{
    if (a0 != b0) return a0 < b0 ? -1 : 1;
    if (a1 != b1) return a1 < b1 ? -1 : 1;
    if (a2 != b2) return a2 < b2 ? -1 : 1;
    if (a3 != b3) return a3 < b3 ? -1 : 1;
    return 0;
}

static int by_pair(const void *pa, const void *pb)
{
    const pair_key *a = pa;
    const pair_key *b = pb;
    int             c = cmp4(a->ax, a->az, a->bx, a->bz, b->ax, b->az, b->bx, b->bz);

    return c != 0 ? c : (a->k > b->k) - (a->k < b->k);
}

/* the reciprocal pairs among the kept picks: each pick (a, b), a
 * before b by x then depth, with a pick (b, a), the first in row order
 * when there are several. their count, the rms of the differences and
 * those beyond 3 sqrt(sig_ab^2 + sig_ba^2); -1 when out of memory. */
static int reciprocal(const fi_picks *p, int64_t *npair, double *rms, int64_t *nbig)
{
    pair_key *key = malloc((size_t)(p->n > 0 ? p->n : 1) * sizeof *key);
    double    ss  = 0.0;
    int64_t   k;

    *npair = 0;
    *nbig  = 0;
    *rms   = 0.0;
    if (key == NULL) return -1;
    for (k = 0; k < p->n; k++) {
        key[k].ax = p->sx[k];
        key[k].az = p->sz[k];
        key[k].bx = p->rx[k];
        key[k].bz = p->rz[k];
        key[k].k  = k;
    }
    qsort(key, (size_t)p->n, sizeof *key, by_pair);
    for (k = 0; k < p->n; k++) {
        int64_t lo = 0, hi = p->n, j;
        double  d;

        if (cmp4(p->sx[k], p->sz[k], 0.0, 0.0, p->rx[k], p->rz[k], 0.0, 0.0) >= 0) continue;
        while (lo < hi) {
            int64_t mid = lo + (hi - lo) / 2;

            if (cmp4(key[mid].ax, key[mid].az, key[mid].bx, key[mid].bz,
                     p->rx[k], p->rz[k], p->sx[k], p->sz[k]) < 0) lo = mid + 1;
            else                                                  hi = mid;
        }
        if (lo >= p->n || cmp4(key[lo].ax, key[lo].az, key[lo].bx, key[lo].bz,
                               p->rx[k], p->rz[k], p->sx[k], p->sz[k]) != 0) continue;
        j  = key[lo].k;
        d  = p->t[k] - p->t[j];
        ss += d * d;
        (*npair)++;
        if (fabs(d) > 3.0 * sqrt(p->sig[k] * p->sig[k] + p->sig[j] * p->sig[j])) (*nbig)++;
    }
    if (*npair > 0) *rms = sqrt(ss / (double)*npair);
    free(key);
    return 0;
}

int gb_tool_fbtomo(int argc, char **argv)
{
    gb_args        a;
    gb_error       e;
    gb_file       *pf = NULL, *stf = NULL, *rff = NULL;
    gb_file       *out = NULL, *ro = NULL, *mo = NULL, *so = NULL, *go = NULL, *lco = NULL;
    gb_file       *sdo = NULL, *cvo = NULL, *seo = NULL, *cko = NULL, *mko = NULL, *wyo = NULL;
    gb_file       *agf = NULL, *jcf = NULL, *fuo = NULL, *jvo = NULL;
    double        *agv = NULL, *jcl = NULL, *jcs = NULL, *jrow = NULL;
    double        *tab = NULL, *px = NULL, *pe = NULL, *ind = NULL, *colz = NULL, *zs = NULL;
    double        *stv = NULL, *s0 = NULL, *sc = NULL, *buf = NULL, *dd = NULL, *chi2 = NULL;
    double        *res = NULL, *rall = NULL, *pz = NULL, *grad = NULL, *rfv = NULL, *lct = NULL;
    double        *mean = NULL, *sd = NULL, *cov = NULL, *sec = NULL, *chk = NULL, *msk = NULL;
    double        *way = NULL;
    double        *zpc = NULL, *vfile = NULL, *cchi2 = NULL, *echi2 = NULL;
    unsigned char *gnd = NULL, *keep = NULL;
    int64_t       *top = NULL;
    fi_picks       pk;
    fi_opts        o;
    fi_trace       tr;
    fi_direct      dl;
    fi_map         m;
    fi_ladder      ld;
    fa_grid        g;
    ft_opts        eo;
    ft_start       st;
    ft_etrace      et;
    ft_ctrace      ct;
    const char    *spath, *stpath, *frame, *method, *solver, *rpath = NULL, *mpath = NULL;
    const char    *opath = NULL, *rfpath, *choose, *lcpath = NULL;
    const char    *gpath = NULL, *sdpath = NULL, *cvpath = NULL, *sepath = NULL, *ckpath = NULL;
    const char    *mkpath = NULL, *wypath = NULL;
    const char    *agpath, *jcpath, *jdlist, *fupath = NULL, *jvpath = NULL;
    double         covmin, sdmax, chkmin, maxdiff, jwin, jwx, jdep[NDEP];
    double         dx, zmax, xmin = HUGE_VAL, xmax = -HUGE_VAL, emax = -HUGE_VAL, emin = HUGE_VAL;
    double         v0 = 0.0, gr = 0.0, s1d = 0.0, s2d = 0.0, s1o = 0.0, s2o = 0.0, stop = 0.0;
    int64_t        ncell, n1, nt, ns, np = 0, nk = 0, n, i, k, ix, iz, ng = 0, na = 0;
    int64_t        nzero = 0, nbadt = 0, nmoved = 0, nmrow = 0, npair = 0, nbig = 0;
    int64_t        sn1 = 0, sn2 = 0, nst = 0, ntc = 0;
    fa_line        ln;
    fa_surf        surf;
    double         rms = 0.0, hl = 0.0, v0b = 0.0, gb = 0.0, zx = 0.0;
    double         v1, ro2 = 0.0, rd2 = 0.0;
    int64_t        rn2 = 0, nuse = 0, njc = 0, njr = 0, nmask = 0, mcnt[5];
    int            dbl, ground = 0, nsol, rc = 0, twoway, direct, two = 0, dfirst = 1;
    int            fitted, rule, need, njd = 0;

    memset(&pk, 0, sizeof pk);
    memset(&o, 0, sizeof o);
    memset(&tr, 0, sizeof tr);
    memset(&dl, 0, sizeof dl);
    memset(&m, 0, sizeof m);
    memset(&ld, 0, sizeof ld);
    memset(&g, 0, sizeof g);
    memset(&surf, 0, sizeof surf);
    memset(&eo, 0, sizeof eo);
    memset(&st, 0, sizeof st);
    memset(&et, 0, sizeof et);
    memset(&ct, 0, sizeof ct);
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

    /* the parameters, every one checked before a file is opened */
    spath     = gbcli_str(&a, "surface", NULL);
    stpath    = gbcli_str(&a, "start", NULL);
    frame     = gbcli_str(&a, "frame", "elevation");
    method    = gbcli_str(&a, "method", "rays");
    solver    = gbcli_str(&a, "solver", "march");
    direct    = gbcli_bool(&a, "direct", 1);
    dx        = gbcli_float(&a, "dx", NAN);
    zmax      = gbcli_float(&a, "zmax", NAN);
    ncell     = gbcli_int(&a, "ncell", 4);
    o.method  = FI_RAYS;
    o.star    = gbcli_int(&a, "star", 5);
    o.niter   = gbcli_int(&a, "niter", 10);
    o.order   = 2;
    o.nsub    = gbcli_int(&a, "nsub", 5);
    o.sigma   = gbcli_float(&a, "sigma", 0.002);
    o.huber   = gbcli_float(&a, "huber", 0.0);
    o.lam0    = gbcli_float(&a, "lam0", D_LAM0);
    o.lamfac  = gbcli_float(&a, "lamfac", 2.0);
    o.lammin  = gbcli_float(&a, "lammin", D_LAMMIN);
    o.hv      = gbcli_float(&a, "hv", D_HV);
    o.eps     = gbcli_float(&a, "eps", 0.0);
    o.vmin    = gbcli_float(&a, "vmin", 200.0);
    o.vmax    = gbcli_float(&a, "vmax", 6000.0);
    o.maxdv   = gbcli_float(&a, "maxdv", 0.2);
    o.mem_mb  = gbcli_float(&a, "mem", 2000.0);
    o.fresnel = gbcli_float(&a, "fresnel", 0.0);
    eo.nens   = gbcli_int(&a, "nens", 1);
    eo.seed   = gbcli_int(&a, "seed", 1);
    eo.pert   = gbcli_float(&a, "pert", 0.1);
    eo.lx     = gbcli_float(&a, "lx", NAN);
    eo.lz     = gbcli_float(&a, "lz", NAN);
    eo.square = gbcli_int(&a, "checker", 0);
    eo.chkamp = gbcli_float(&a, "chkamp", 0.1);
    eo.chimax = gbcli_float(&a, "chimax", 5.0);
    covmin    = gbcli_float(&a, "covmin", 1.0);
    sdmax     = gbcli_float(&a, "sdmax", 0.05);
    chkmin    = gbcli_float(&a, "chkmin", 0.5);
    twoway    = gbcli_bool(&a, "twoway", 1);
    rfpath    = gbcli_str(&a, "refractor", NULL);
    v1        = gbcli_float(&a, "v1", NAN);
    choose    = gbcli_str(&a, "choose", "none");
    ld.n      = gbcli_int(&a, "nlambda", 8);
    ld.lmax   = gbcli_float(&a, "lmax", 100.0);
    ld.lmin   = gbcli_float(&a, "lmin", 1.0);
    agpath    = gbcli_str(&a, "agree", NULL);
    maxdiff   = gbcli_float(&a, "maxdiff", 0.2);
    jcpath    = gbcli_str(&a, "jvscells", NULL);
    jdlist    = gbcli_str(&a, "jvsdepth", NULL);
    jwin      = gbcli_float(&a, "jvswin", NAN);
    jwx       = gbcli_float(&a, "jvsx", NAN);
    fitted    = stpath == NULL && rfpath == NULL;
    rule      = strcmp(choose, "lcurve") == 0 ? FI_CHOOSE_LCURVE :
                strcmp(choose, "chi") == 0 ? FI_CHOOSE_CHI : FI_CHOOSE_NONE;
    if (spath == NULL) {
        fprintf(stderr, "%s: surface= must be given, the profile of (distance, elevation) rows, "
                "n1 = 2 (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if (isnan(dx) || isnan(zmax)) {
        fprintf(stderr, "%s: dx= and zmax= must be given, the grid's spacing and its depth "
                "below the lowest surface, in metres (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if (ncell < 1 || !(dx > 0.0) || !isfinite(dx) || !(zmax > 0.0) || !isfinite(zmax)) {
        fprintf(stderr, "%s: ncell= is 1 or more, and dx= and zmax= above zero (%s)\n",
                PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if (o.niter < 0 || !(o.sigma > 0.0) || !isfinite(o.sigma) || !(o.maxdv > 0.0) ||
        !isfinite(o.maxdv) || !(o.lamfac >= 1.0) || !isfinite(o.lamfac) || !(o.lam0 >= 0.0) ||
        !isfinite(o.lam0) || !(o.lammin >= 0.0) || !isfinite(o.lammin) || !(o.hv >= 0.0) ||
        !isfinite(o.hv) || !(o.eps >= 0.0) || !isfinite(o.eps) || !(o.huber >= 0.0) ||
        !isfinite(o.huber) || !(o.vmin > 0.0) || !(o.vmax > o.vmin) || !isfinite(o.vmax) ||
        !(o.mem_mb > 0.0) || !isfinite(o.mem_mb)) {
        fprintf(stderr, "%s: niter= is 0 or more, sigma= and maxdv= above zero, lamfac= 1 or "
                "more, lam0=, lammin=, hv=, eps= and huber= not below zero, 0 < vmin= < vmax=, "
                "and mem= above zero (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }
    if (strcmp(method, "rays") != 0 && strcmp(method, "adjoint") != 0) {
        fprintf(stderr, "%s: method= is rays or adjoint, not %s (%s)\n", PROG, method, SPEC);
        gbcli_free(&a);
        return 1;
    }
    o.method = strcmp(method, "adjoint") == 0 ? FI_ADJOINT : FI_RAYS;
    if (!(o.fresnel >= 0.0) || !isfinite(o.fresnel)) {
        fprintf(stderr, "%s: fresnel= is 0, the thin rays, or a frequency above zero in Hz (%s)\n",
                PROG, SPEC6);
        gbcli_free(&a);
        return 1;
    }

    /* the solver of every forward: fast marching, or shortest paths,
     * which have neither the march's adjoint nor the Fresnel volumes of
     * its rays (sect. 10); the registry refuses a solver= of another
     * name */
    o.solver = strcmp(solver, "paths") == 0 ? FI_PATHS : FI_MARCH;
    {
        const char *why = NULL;

        if (o.star < 1 || o.star > FA_STAR_MAX)
            why = "star= is 1 to 10";
        else if (o.solver == FI_PATHS && o.method == FI_ADJOINT)
            why = "method=adjoint is the adjoint of the march; give solver=march";
        else if (o.solver == FI_PATHS && gbcli_has(&a, "fresnel"))
            why = "fresnel= widens the march's rays; give solver=march";
        if (why != NULL) {
            fprintf(stderr, "%s: %s (%s)\n", PROG, why, SPEC10);
            gbcli_free(&a);
            return 1;
        }
    }
    if (o.method == FI_ADJOINT && (o.fresnel > 0.0 || o.nsub < 1)) {
        fprintf(stderr, "%s: method=adjoint traces no rays to widen, so fresnel= is 0, and its "
                "nsub= is 1 or more (%s)\n", PROG, SPEC7);
        gbcli_free(&a);
        return 1;
    }
    if (o.method == FI_RAYS && gbcli_has(&a, "nsub")) {
        fprintf(stderr, "%s: nsub= is method=adjoint's quasi-Newton steps per update, and "
                "method=rays takes none (%s)\n", PROG, SPEC7);
        gbcli_free(&a);
        return 1;
    }
    if (strcmp(frame, "elevation") != 0 && strcmp(frame, "ground") != 0) {
        fprintf(stderr, "%s: frame= is elevation or ground, not %s (%s)\n", PROG, frame, SPEC);
        gbcli_free(&a);
        return 1;
    }
    ground = strcmp(frame, "ground") == 0;
    if (gbcli_has(&a, "direct") && stpath != NULL) {
        fprintf(stderr, "%s: direct= chooses where the fitted start takes its surface speed, and "
                "start= gives the start itself, so direct= has no use with it (%s)\n", PROG, SPEC);
        gbcli_free(&a);
        return 1;
    }

    /* the layered start from delaytime's refractor, and the weight's
     * ladder (sect. 11) */
    {
        const char *why = NULL;

        if (rfpath != NULL && stpath != NULL)
            why = "start= and refractor= are two start models; give one";
        else if (rfpath != NULL && !gbcli_has(&a, "v1"))
            why = "refractor= is delaytime's model and needs v1=, the velocity above it, m/s";
        else if (rfpath != NULL && (!(v1 > 0.0) || !isfinite(v1)))
            why = "v1= is the velocity above refractor='s depth, above zero and finite, m/s";
        else if (rfpath == NULL && gbcli_has(&a, "v1"))
            why = "v1= is the velocity above refractor='s depth, and has no use without it";
        else if (rfpath != NULL && gbcli_has(&a, "direct"))
            why = "direct= chooses where the fitted start takes its surface speed, and refractor= "
                  "gives the start itself, so direct= has no use with it";
        else if (rule == FI_CHOOSE_NONE && (gbcli_has(&a, "nlambda") || gbcli_has(&a, "lmax") ||
                                            gbcli_has(&a, "lmin") || gbcli_has(&a, "lcurveout")))
            why = "nlambda=, lmax=, lmin= and lcurveout= are the ladder of choose=lcurve and "
                  "choose=chi; choose=none takes lambda from lam0=, lamfac= and lammin=";
        else if (rule != FI_CHOOSE_NONE && (gbcli_has(&a, "lam0") || gbcli_has(&a, "lamfac") ||
                                            gbcli_has(&a, "lammin")))
            why = "lam0=, lamfac= and lammin= are choose=none's schedule; choose=lcurve and "
                  "choose=chi take lambda from their ladder";
        else if (rule != FI_CHOOSE_NONE && (ld.n < 3 || !(ld.lmin > 0.0) ||
                                            !(ld.lmax > ld.lmin) || !isfinite(ld.lmax) ||
                                            o.niter < 1))
            why = "nlambda= is 3 or more, 0 < lmin= < lmax=, and choose= needs niter= of 1 or more";
        if (why != NULL) {
            fprintf(stderr, "%s: %s (%s)\n", PROG, why, SPEC11);
            gbcli_free(&a);
            return 1;
        }
    }
    if (gbcli_output_named(&a, "resout", &rpath, &e) != 0 ||
        gbcli_output_named(&a, "misout", &mpath, &e) != 0 ||
        gbcli_output_named(&a, "startout", &opath, &e) != 0 ||
        gbcli_output_named(&a, "gradout", &gpath, &e) != 0 ||
        gbcli_output_named(&a, "lcurveout", &lcpath, &e) != 0 ||
        gbcli_output_named(&a, "full", &fupath, &e) != 0 ||
        gbcli_output_named(&a, "jvsout", &jvpath, &e) != 0) {
        gbcli_free(&a);
        return gbcli_fail(PROG, &e);
    }
    if (gpath != NULL && o.method != FI_ADJOINT) {
        fprintf(stderr, "%s: gradout= is method=adjoint's, the gradient of its objective, for "
                "tests (%s)\n", PROG, SPEC7);
        gbcli_free(&a);
        return 1;
    }

    /* another run's agreement and jointvs' rows, each option refused
     * without the one it serves (sect. 12); jvswin= and jvsx= two and
     * five node spacings by default */
    {
        const char *why = NULL;

        if (agpath == NULL && gbcli_has(&a, "maxdiff"))
            why = "maxdiff= is agree='s largest difference, and has no use without it";
        else if (agpath != NULL && (!(maxdiff > 0.0) || !isfinite(maxdiff)))
            why = "maxdiff= is above zero and finite: agree= leaves out a node whose two values "
                  "differ by more than maxdiff= times their mean";
        else if (jvpath == NULL && (jcpath != NULL || jdlist != NULL || gbcli_has(&a, "jvswin") ||
                                    gbcli_has(&a, "jvsx")))
            why = "jvscells=, jvsdepth=, jvswin= and jvsx= are jvsout='s rows, and have no use "
                  "without it";
        else if (jvpath != NULL && (jcpath == NULL || jdlist == NULL))
            why = "jvsout= needs jvscells=, jointvs' cells, and jvsdepth=, the depths of its rows";
        else if (jvpath != NULL &&
                 ((gbcli_has(&a, "jvswin") && (!(jwin > 0.0) || !isfinite(jwin))) ||
                  (gbcli_has(&a, "jvsx") && (!(jwx > 0.0) || !isfinite(jwx)))))
            why = "jvswin= and jvsx= are above zero and finite, half the window in depth and along "
                  "the line, in metres";
        else if (jvpath != NULL && (njd = depth_list(jdlist, jdep)) < 0)
            why = "jvsdepth= is a comma list of 1 to 32 depths below the profile in metres, each "
                  "above zero and finite";
        if (why != NULL) {
            fprintf(stderr, "%s: %s (%s)\n", PROG, why, SPEC12);
            gbcli_free(&a);
            return 1;
        }
        if (!gbcli_has(&a, "jvswin")) jwin = 2.0 * dx;
        if (!gbcli_has(&a, "jvsx")) jwx = 5.0 * dx;
    }

    /* the measures of trust (sect. 8): lx= and lz= four and two coarse
     * cells by default */
    if (eo.nens < 1 || !(eo.pert >= 0.0) || !(eo.pert < 1.0) ||
        (gbcli_has(&a, "lx") && (!(eo.lx > 0.0) || !isfinite(eo.lx))) ||
        (gbcli_has(&a, "lz") && (!(eo.lz > 0.0) || !isfinite(eo.lz))) || eo.square < 0 ||
        !(eo.chkamp > 0.0) || !(eo.chkamp < 1.0) || !(covmin >= 0.0) || !isfinite(covmin) ||
        !(sdmax > 0.0) || !isfinite(sdmax) || !isfinite(chkmin)) {
        fprintf(stderr, "%s: nens= is 1 or more, pert= 0 or more and below 1, lx= and lz= above "
                "zero, checker= 0 or more, chkamp= above 0 and below 1, covmin= not below zero, "
                "sdmax= above zero and chkmin= finite (%s)\n", PROG, SPEC8);
        gbcli_free(&a);
        return 1;
    }
    if (!(eo.chimax > 0.0) || !isfinite(eo.chimax)) {
        fprintf(stderr, "%s: chimax= is above zero and finite (%s)\n", PROG, SPEC8);
        gbcli_free(&a);
        return 1;
    }
    if (!gbcli_has(&a, "lx")) eo.lx = 4.0 * (double)ncell * dx;
    if (!gbcli_has(&a, "lz")) eo.lz = 2.0 * (double)ncell * dx;
    if (gbcli_output_named(&a, "sdout", &sdpath, &e) != 0 ||
        gbcli_output_named(&a, "covout", &cvpath, &e) != 0 ||
        gbcli_output_named(&a, "secout", &sepath, &e) != 0 ||
        gbcli_output_named(&a, "chkout", &ckpath, &e) != 0 ||
        gbcli_output_named(&a, "maskout", &mkpath, &e) != 0 ||
        gbcli_output_named(&a, "wayout", &wypath, &e) != 0) {
        gbcli_free(&a);
        return gbcli_fail(PROG, &e);
    }
    if (sepath != NULL && o.method == FI_ADJOINT) {
        fprintf(stderr, "%s: secout= counts the directions of the rays, which method=adjoint does "
                "not trace (%s)\n", PROG, SPEC8);
        gbcli_free(&a);
        return 1;
    }
    if ((gbcli_has(&a, "twoway") || wypath != NULL) && o.method == FI_ADJOINT) {
        fprintf(stderr, "%s: twoway= and wayout= are the ways the rays cross the nodes, which "
                "method=adjoint does not trace, so its mask has no rule of direction (%s)\n",
                PROG, SPEC8);
        gbcli_free(&a);
        return 1;
    }
    if (o.method == FI_ADJOINT) twoway = 0;
    if (sdpath != NULL && eo.nens < 2) {
        fprintf(stderr, "%s: sdout= is the spread of an ensemble, which needs nens= of 2 or more "
                "(%s)\n", PROG, SPEC8);
        gbcli_free(&a);
        return 1;
    }
    if (ckpath != NULL && eo.square < 1) {
        fprintf(stderr, "%s: chkout= is the checkerboard's recovery, which needs checker= of 1 or "
                "more (%s)\n", PROG, SPEC8);
        gbcli_free(&a);
        return 1;
    }

    /* the surface: (distance, elevation) rows, the distances rising,
     * or a geometry station table (sect. 9) */
    if (fa_read_surface(spath, PROG, SPEC, &px, &pe, &ns, &ln) != 0) {
        rc = 1;
        goto done;
    }

    /* the picks */
    pf = gb_open_read(gbcli_input(&a, 0), &e);
    if (pf == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    n1 = gb_axis_get(pf, 1).n;
    if (fa_pick_tcol(n1) < 0) {
        fprintf(stderr, "%s: the picks are n1 = 3 (xs, xr, time), 4 (xs, xr, distance, time), 6 "
                "(xs, es, xr, er, distance, time) or 7 (the same and the time's uncertainty), not "
                "n1 = %lld (%s)\n", PROG, (long long)n1, SPEC);
        rc = 1;
        goto done;
    }
    dbl  = act_is_double(pf);
    tab  = act_slurp(pf, PROG, "the picks", &nt);
    if (tab == NULL) { rc = 1; goto done; }
    np = nt / n1;
    if (np < 1) {
        fprintf(stderr, "%s: the picks hold no row (%s)\n", PROG, SPEC);
        rc = 1;
        goto done;
    }

    /* every station over the surface's x range; the grid spans theirs
     * and two cells more each side, from the highest surface of its
     * columns to zmax= below the lowest, n - 1 of each axis a multiple
     * of ncell= */
    for (i = 0; i < np; i++) {
        fa_pick r;
        int     q;

        fa_pick_get(tab + i * n1, n1, &r);
        for (q = 0; q < 2; q++) {
            double x = q == 0 ? r.xs : r.xr;

            if (!(x >= px[0] - EDGE * dx && x <= px[ns - 1] + EDGE * dx)) {
                fprintf(stderr, "%s: the %s of row %lld, at x = %g m, lies outside surface='s "
                        "x range, %g to %g m (%s)\n", PROG, q == 0 ? "source" : "receiver",
                        (long long)(i + 1), x, px[0], px[ns - 1], SPEC);
                rc = 1;
                goto done;
            }
            if (x < xmin) xmin = x;
            if (x > xmax) xmax = x;
        }
    }
    g.dz = dx;
    g.dx = dx;
    g.ox = xmin - 2.0 * dx;
    g.nx = (int64_t)ceil((xmax - xmin) / dx - 1e-9) + 5;
    g.nx = (g.nx - 1 + ncell - 1) / ncell * ncell + 1;
    colz = malloc((size_t)g.nx * sizeof *colz);
    if (colz == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    for (ix = 0; ix < g.nx; ix++) {
        double el = fa_profile_elev(px, pe, ns, g.ox + (double)ix * dx);

        colz[ix] = -el;
        if (el > emax) emax = el;
        if (el < emin) emin = el;
    }
    g.oz = -emax + 0.0;
    g.nz = (int64_t)ceil((emax - emin + zmax) / dx - 1e-9) + 1;
    g.nz = (g.nz - 1 + ncell - 1) / ncell * ncell + 1;
    if (g.nx > INT_MAX || g.nz > INT_MAX || g.nz > INT64_MAX / g.nx) {
        fprintf(stderr, "%s: a grid of %lld by %lld nodes is too large for an rsf axis (%s)\n",
                PROG, (long long)g.nz, (long long)g.nx, SPEC);
        rc = 1;
        goto done;
    }
    n   = g.nz * g.nx;
    ind = malloc((size_t)n * sizeof *ind);
    gnd = malloc((size_t)n);
    top = malloc((size_t)g.nx * sizeof *top);
    zs  = malloc((size_t)g.nx * sizeof *zs);
    if (ind == NULL || gnd == NULL || top == NULL || zs == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    for (ix = 0; ix < g.nx; ix++)
        for (iz = 0; iz < g.nz; iz++)
            ind[ix * g.nz + iz] = g.oz + (double)iz * dx >= colz[ix] - EDGE * dx ? 1.0 : NAN;
    if (fa_ground(&g, ind, 0.0, gnd, top, &e) != 0) {
        fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC);
        rc = 1;
        goto done;
    }
    for (i = 0; i < n; i++) ng += gnd[i];

    /* the surface the solver tests, the profile at each column, at or
     * above the column's first ground node by the rule above (sect. 9) */
    if (fa_profile_zs(&g, px, pe, ns, top, zs, &e) != 0) {
        fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC9);
        rc = 1;
        goto done;
    }
    surf.zs = zs;
    surf.px = px;
    surf.pe = pe;
    surf.np = ns;

    /* the stations placed (sect. 5, 9): no elevation on the surface,
     * the profile at the columns, one above it by at most d1 put on it
     * and counted, one above it by more refused, one below it buried
     * where it is; then the picks left out and counted */
    keep = calloc((size_t)np, 1);
    pz   = malloc((size_t)(2 * np) * sizeof *pz);
    if (keep == NULL || pz == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    for (i = 0; i < np; i++) {
        fa_pick r;
        int     q, moved = 0;

        fa_pick_get(tab + i * n1, n1, &r);
        for (q = 0; q < 2; q++) {
            double      x  = q == 0 ? r.xs : r.xr;
            double      el = q == 0 ? r.es : r.er, zsx, z = 0.0;
            const char *who = q == 0 ? "source" : "receiver";

            switch (fa_place(&g, &surf, x, el, dx, &z, &zsx)) {
            case FA_PLACE_OK:
                break;
            case FA_PLACE_MOVED:
                moved++;
                break;
            case FA_PLACE_AIR:
                fprintf(stderr, "%s: the %s of row %lld, at x = %g m and elevation %g m, is in "
                        "the air: the surface there is at elevation %g m, more than d1 = %g m "
                        "below it (%s)\n", PROG, who, (long long)(i + 1), x, el, -zsx + 0.0, dx,
                        SPEC);
                rc = 1;
                goto done;
            case FA_PLACE_BELOW:
                fprintf(stderr, "%s: the %s of row %lld, at x = %g m and elevation %g m, lies "
                        "below the grid's last row, at elevation %g m (%s)\n", PROG, who,
                        (long long)(i + 1), x, el,
                        -(g.oz + (double)(g.nz - 1) * dx) + 0.0, SPEC);
                rc = 1;
                goto done;
            default:
                fprintf(stderr, "%s: the %s of row %lld, at x = %g m, lies off the grid (%s)\n",
                        PROG, who, (long long)(i + 1), x, SPEC);
                rc = 1;
                goto done;
            }
            pz[2 * i + q] = z;
        }
        nmoved += moved;
        nmrow  += moved > 0;
        if (r.xs == r.xr || r.dist == 0.0) {
            nzero++;
            continue;
        }
        if (!isfinite(r.t) || !(r.t > 0.0)) {
            nbadt++;
            continue;
        }
        if (n1 == 7 && (!isfinite(r.sig) || !(r.sig > 0.0))) {
            fprintf(stderr, "%s: the uncertainty of row %lld is %g s, not finite and above "
                    "zero (%s)\n", PROG, (long long)(i + 1), r.sig, SPEC);
            rc = 1;
            goto done;
        }
        keep[i] = 1;
        nk++;
    }
    if (nk == 0) {
        fprintf(stderr, "%s: no pick is left to invert: %lld with xs == xr or a distance of 0, "
                "%lld with a time not finite or not above zero (%s)\n", PROG, (long long)nzero,
                (long long)nbadt, SPEC);
        rc = 1;
        goto done;
    }

    /* the kept picks and their distinct sources, numbered in the order
     * they first appear */
    pk.n   = nk;
    pk.sx  = malloc((size_t)nk * sizeof *pk.sx);
    pk.sz  = malloc((size_t)nk * sizeof *pk.sz);
    pk.rx  = malloc((size_t)nk * sizeof *pk.rx);
    pk.rz  = malloc((size_t)nk * sizeof *pk.rz);
    pk.t   = malloc((size_t)nk * sizeof *pk.t);
    pk.sig = malloc((size_t)nk * sizeof *pk.sig);
    pk.src = malloc((size_t)nk * sizeof *pk.src);
    pk.row = malloc((size_t)nk * sizeof *pk.row);
    dd     = malloc((size_t)nk * sizeof *dd);
    if (!pk.sx || !pk.sz || !pk.rx || !pk.rz || !pk.t || !pk.sig || !pk.src || !pk.row || !dd) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    for (i = 0, k = 0; i < np; i++) {
        fa_pick r;

        if (!keep[i]) continue;
        fa_pick_get(tab + i * n1, n1, &r);
        pk.sx[k]  = r.xs;
        pk.sz[k]  = pz[2 * i];
        pk.rx[k]  = r.xr;
        pk.rz[k]  = pz[2 * i + 1];
        pk.t[k]   = r.t;
        pk.sig[k] = n1 == 7 ? r.sig : o.sigma;
        pk.row[k] = i;
        dd[k]     = hypot(pk.rx[k] - pk.sx[k], pk.rz[k] - pk.sz[k]);
        k++;
    }
    pk.nsrc = fa_sources(pk.sx, pk.sz, nk, pk.src);
    if (pk.nsrc < 0 || reciprocal(&pk, &npair, &rms, &nbig) != 0) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }

    /* the inversion grid */
    if (fi_map_make(&g, gnd, &surf, ncell, &m, &e) != 0) {
        fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC);
        rc = 1;
        goto done;
    }
    for (k = 0; k < m.ncz * m.ncx; k++) na += m.active[k];

    /* the start on every coarse node: start= resampled, or the gradient
     * fitted to the picks, v0 + g z' with z' the depth below the
     * surface (0 above it), each held to [vmin, vmax] */
    s0 = malloc((size_t)(m.ncz * m.ncx) * sizeof *s0);
    sc = malloc((size_t)(m.ncz * m.ncx) * sizeof *sc);
    if (s0 == NULL || sc == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }

    /* with an ensemble, what its members perturb: each coarse node's
     * depth below the surface and start='s or refractor='s Vp there
     * before the bounds */
    if (eo.nens > 1) {
        zpc   = malloc((size_t)(m.ncz * m.ncx) * sizeof *zpc);
        vfile = !fitted ? malloc((size_t)(m.ncz * m.ncx) * sizeof *vfile) : NULL;
        if (zpc == NULL || (!fitted && vfile == NULL)) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
    }
    if (stpath != NULL) {
        stf = gb_open_read(stpath, &e);
        if (stf == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
        sn1 = gb_axis_get(stf, 1).n;
        sn2 = gb_axis_get(stf, 2).n;
        s1d = gb_axis_get(stf, 1).d;
        s2d = gb_axis_get(stf, 2).d;
        s1o = gb_axis_get(stf, 1).o;
        s2o = gb_axis_get(stf, 2).o;
        /* o1 is depth below the key's elevation, 0 when the key is missing (sect. 1);
         * a start hung from the surface (frame=ground) has no elevation to read */
        if (!ground && gb_get_float(stf, "top_elevation", &stop)) s1o -= stop;
        if (sn1 < 1 || sn2 < 1 || gb_size(stf) != sn1 * sn2 || (sn1 > 1 && !(s1d > 0.0)) ||
            (sn2 > 1 && !(s2d > 0.0)) || !isfinite(s1o) || !isfinite(s2o)) {
            fprintf(stderr, "%s: start= is one Vp grid, depth on axis 1 and distance on axis 2, "
                    "each spacing above zero, each origin and top_elevation, when given, finite "
                    "(%s)\n", PROG, SPEC);
            rc = 1;
            goto done;
        }
        stv = act_slurp(stf, PROG, "start=", &nst);
        if (stv == NULL) { rc = 1; goto done; }
        for (k = 0; k < nk; k++) {
            int q;

            for (q = 0; q < 2; q++) {
                double x  = q == 0 ? pk.sx[k] : pk.rx[k];
                double z  = q == 0 ? pk.sz[k] : pk.rz[k];
                double zq = ground ? z - surf_at(px, pe, ns, x) : z;
                int    inx = sn2 == 1 || (x >= s2o - EDGE * s2d &&
                                          x <= s2o + (double)(sn2 - 1) * s2d + EDGE * s2d);
                int    inz = sn1 == 1 || (zq >= s1o - dx &&
                                          zq <= s1o + (double)(sn1 - 1) * s1d + dx);

                if (inx && inz) continue;
                fprintf(stderr, "%s: start= does not cover the %s of row %lld, at x = %g m and "
                        "depth %g m%s: it spans x = %g to %g m and depth %g to %g m (%s)\n",
                        PROG, q == 0 ? "source" : "receiver", (long long)(pk.row[k] + 1), x,
                        zq + 0.0, ground ? " below the surface" : "", s2o,
                        s2o + (double)(sn2 - 1) * s2d, s1o, s1o + (double)(sn1 - 1) * s1d, SPEC);
                rc = 1;
                goto done;
            }
        }
    } else if (rfpath != NULL) {
        /* delaytime's model, (delay, v2, depth) by its nodes along the
         * line, a node of no depth or no v2 above v1= filled from its
         * neighbours (sect. 11) */
        int64_t nrf;

        rff = gb_open_read(rfpath, &e);
        if (rff == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
        rn2 = gb_axis_get(rff, 2).n;
        rd2 = gb_axis_get(rff, 2).d;
        ro2 = gb_axis_get(rff, 2).o;
        if (gb_axis_get(rff, 1).n != 3 || rn2 < 1 || gb_size(rff) != 3 * rn2 ||
            (rn2 > 1 && !(rd2 > 0.0)) || !isfinite(ro2) || !isfinite(rd2)) {
            fprintf(stderr, "%s: refractor= is delaytime's model, n1 = 3 (delay, v2, depth) by its "
                    "nodes along the line, their spacing above zero (%s)\n", PROG, SPEC11);
            rc = 1;
            goto done;
        }
        rfv = act_slurp(rff, PROG, "refractor=", &nrf);
        if (rfv == NULL) { rc = 1; goto done; }
        nuse = fi_refractor_fill(rfv, rn2, v1);
        if (nuse == 0) {
            fprintf(stderr, "%s: refractor= has no node with a depth above zero and v2 above v1= "
                    "(%s)\n", PROG, SPEC11);
            rc = 1;
            goto done;
        }
    } else if (fi_start_direct(dd, pk.t, nk, o.vmin, o.vmax, direct, &v0, &gr, &dl, &e) != 0) {
        fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC);
        rc = 1;
        goto done;
    }

    /* with start= or refractor=, the direct waves' two-line fit,
     * nested, for the sizing notes (sect. 5) */
    if (!fitted && fi_direct_nest(dd, pk.t, nk, o.vmin, o.vmax, &dl, &e) != 0) {
        fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC);
        rc = 1;
        goto done;
    }

    /* the top layer's thickness from the intercept time (sect. 5), the
     * reach of the direct waves' gradient in a distinct top layer's
     * start: the slower of it and the joint fit above it, the joint fit
     * below */
    if (dl.layer) hl = dl.ti * dl.v1 * dl.v2 / (2.0 * sqrt(dl.v2 * dl.v2 - dl.v1 * dl.v1));
    if (fitted && direct && dl.layer)
        two = fi_start_pair(&dl, hl, &v0, &gr, &v0b, &gb, &zx, &dfirst);
    for (ix = 0; ix < m.ncx; ix++)
        for (iz = 0; iz < m.ncz; iz++) {
            double xc = g.ox + (double)(ix * ncell) * dx, zc = g.oz + (double)(iz * ncell) * dx;
            double zp = zc - surf_at(px, pe, ns, xc), v;

            if (stv != NULL) {
                v = start_at(stv, sn1, sn2, s1d, s2d, s1o, s2o, ground ? (zp > 0.0 ? zp : 0.0) : zc,
                             xc);
                if (isnan(v)) {
                    fprintf(stderr, "%s: start= has no velocity about x = %g m, depth %g m: "
                            "every node about it is air (%s)\n", PROG, xc, zc + 0.0, SPEC);
                    rc = 1;
                    goto done;
                }
            } else if (rfv != NULL) {
                v = fi_refractor_at(rfv, rn2, ro2, rd2, v1, xc, zp);
            } else {
                double zq = zp > 0.0 ? zp : 0.0;

                if (two > 0) {
                    v = dl.v0j + dl.gj * zq;
                    if (zq < hl && dl.v0s + dl.gs * zq < v) v = dl.v0s + dl.gs * zq;
                } else {
                    v = v0 + gr * zq;
                }
            }
            if (zpc != NULL) zpc[ix * m.ncz + iz] = zp > 0.0 ? zp : 0.0;
            if (vfile != NULL) vfile[ix * m.ncz + iz] = v;
            if (v < o.vmin || v > o.vmax) ntc += m.active[ix * m.ncz + iz];
            v = v < o.vmin ? o.vmin : v > o.vmax ? o.vmax : v;
            s0[ix * m.ncz + iz] = 1.0 / v;
        }

    /* agree=, another run's Vp on this run's grid, every axis within
     * GTOL of a spacing and its top_elevation (0 when missing, sect. 1)
     * within GTOL m: refused before any inversion, where the earlier
     * fbtomo, PR #17, checked it after the run and not o1 (sect. 12) */
    if (agpath != NULL) {
        gb_axis a1, a2;
        double  atop;
        int64_t nag;

        agf = gb_open_read(agpath, &e);
        if (agf == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
        a1 = gb_axis_get(agf, 1);
        a2 = gb_axis_get(agf, 2);
        if (!gb_get_float(agf, "top_elevation", &atop)) atop = 0.0;
        if (a1.n != g.nz || a2.n != g.nx || gb_size(agf) != n ||
            !(fabs(a1.d - dx) <= GTOL * dx) || !(fabs(a2.d - dx) <= GTOL * dx) ||
            !(fabs(a1.o) <= GTOL * dx) || !(fabs(a2.o - g.ox) <= GTOL * dx) ||
            !(fabs(atop - emax) <= GTOL)) {
            fprintf(stderr, "%s: agree= is another run's Vp on this run's grid: n1 = %lld and n2 = "
                    "%lld nodes, d1 = d2 = %g m, o1 = 0, o2 = %g m and top_elevation %g m, each "
                    "within 1e-6 of a spacing and the key within 1e-6 m (%s)\n", PROG,
                    (long long)g.nz, (long long)g.nx, dx, g.ox, emax + 0.0, SPEC12);
            rc = 1;
            goto done;
        }
        agv = act_slurp(agf, PROG, "agree=", &nag);
        if (agv == NULL) { rc = 1; goto done; }
    }

    /* jointvs' cells, n1 = 5 (ix, iy, x, y, elevation), each placed
     * along the line: with surface='s line (sect. 9) its (x, y)
     * projected on it, as the earlier fbtomo, PR #17, did, else x as the
     * distance (sect. 12) */
    if (jcpath != NULL) {
        int64_t ncl;

        jcf = gb_open_read(jcpath, &e);
        if (jcf == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
        njc = gb_axis_get(jcf, 2).n;
        if (gb_axis_get(jcf, 1).n != 5 || njc < 1 || gb_size(jcf) != 5 * njc) {
            fprintf(stderr, "%s: jvscells= is jointvs' cells, n1 = 5 (ix, iy, x, y, elevation) by "
                    "one cell or more (%s)\n", PROG, SPEC12);
            rc = 1;
            goto done;
        }
        jcl = act_slurp(jcf, PROG, "jvscells=", &ncl);
        if (jcl == NULL) { rc = 1; goto done; }
        jcs  = malloc((size_t)njc * sizeof *jcs);
        jrow = malloc((size_t)(7 * njc * njd) * sizeof *jrow);
        if (jcs == NULL || jrow == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        for (k = 0; k < njc; k++)
            jcs[k] = ln.have ? (jcl[5 * k + 2] - ln.x0) * ln.ux + (jcl[5 * k + 3] - ln.y0) * ln.uy :
                     jcl[5 * k + 2];
    }

    /* the outputs open before the work, so a refusal there costs none */
    out = gbcli_open_output(&a, 1, &e);
    if (out == NULL) { rc = gbcli_fail(PROG, &e); goto done; }
    if (gbcli_stamp(out, gb_tool_find(PROG), &a, 1, &e) != 0 ||
        grid_axes(out, &g, emax, dbl, "m/s", &e) != 0) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    ro = open_side(rpath, &a, &e, &rc);
    if (rc != 0) goto done;
    mo = open_side(mpath, &a, &e, &rc);
    if (rc != 0) goto done;
    so = open_side(opath, &a, &e, &rc);
    if (rc != 0) goto done;
    go = open_side(gpath, &a, &e, &rc);
    if (rc != 0) goto done;
    sdo = open_side(sdpath, &a, &e, &rc);
    if (rc != 0) goto done;
    cvo = open_side(cvpath, &a, &e, &rc);
    if (rc != 0) goto done;
    seo = open_side(sepath, &a, &e, &rc);
    if (rc != 0) goto done;
    cko = open_side(ckpath, &a, &e, &rc);
    if (rc != 0) goto done;
    mko = open_side(mkpath, &a, &e, &rc);
    if (rc != 0) goto done;
    wyo = open_side(wypath, &a, &e, &rc);
    if (rc != 0) goto done;
    lco = open_side(lcpath, &a, &e, &rc);
    if (rc != 0) goto done;
    fuo = open_side(fupath, &a, &e, &rc);
    if (rc != 0) goto done;
    jvo = open_side(jvpath, &a, &e, &rc);
    if (rc != 0) goto done;
    if ((ro != NULL && vec_axes(ro, np, dbl, "Pick", "s", &e) != 0) ||
        (fuo != NULL && grid_axes(fuo, &g, emax, 0, "m/s", &e) != 0) ||
        (lco != NULL && rung_axes(lco, ld.n, dbl, &e) != 0) ||
        (so != NULL && grid_axes(so, &g, emax, dbl, "m/s", &e) != 0) ||
        (sdo != NULL && grid_axes(sdo, &g, emax, dbl, "m/s", &e) != 0) ||
        (cvo != NULL && grid_axes(cvo, &g, emax, dbl, "m", &e) != 0) ||
        (seo != NULL && grid_axes(seo, &g, emax, dbl, NULL, &e) != 0) ||
        (wyo != NULL && grid_axes(wyo, &g, emax, dbl, NULL, &e) != 0) ||
        (cko != NULL && grid_axes(cko, &g, emax, dbl, NULL, &e) != 0) ||
        (mko != NULL && grid_axes(mko, &g, emax, dbl, "m/s", &e) != 0)) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    if (go != NULL) {
        /* the gradient on the coarse nodes, the inversion grid's axes */
        fa_grid gc = g;

        gc.nz = m.ncz;
        gc.nx = m.ncx;
        gc.dz = (double)ncell * dx;
        gc.dx = (double)ncell * dx;
        if (grid_axes(go, &gc, emax, dbl, "m/s", &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }

    fprintf(stderr, "%s: %lld picks from %lld sources on a grid of %lld by %lld nodes at %g m, "
            "%lld of them ground, inverted on %lld by %lld nodes every %lld, %lld of them "
            "active\n", PROG, (long long)nk, (long long)pk.nsrc, (long long)g.nz, (long long)g.nx,
            dx, (long long)ng, (long long)m.ncz, (long long)m.ncx, (long long)ncell,
            (long long)na);
    if (nzero + nbadt > 0)
        fprintf(stderr, "%s: %lld pick%s left out: %lld with xs == xr or a distance of 0, %lld "
                "with a time not finite or not above zero (%s)\n", PROG,
                (long long)(nzero + nbadt), plural(nzero + nbadt), (long long)nzero,
                (long long)nbadt, SPEC);
    if (nmoved > 0)
        fprintf(stderr, "%s: %lld station%s of %lld pick%s above the surface by at most d1 = %g m "
                "moved down to it (%s)\n", PROG, (long long)nmoved, plural(nmoved),
                (long long)nmrow, plural(nmrow), dx, SPEC);
    if (npair > 0)
        fprintf(stderr, "%s: %lld reciprocal pair%s, rms difference %.3f ms, %lld beyond 3 sigma "
                "(%s)\n", PROG, (long long)npair, plural(npair), 1e3 * rms, (long long)nbig, SPEC);

    if (stv != NULL)
        fprintf(stderr, "%s: the start from start=, frame=%s, %lld active node%s held to vmin= or "
                "vmax=\n", PROG, frame, (long long)ntc, plural(ntc));
    else if (rfv != NULL) {
        if (nuse < rn2)
            fprintf(stderr, "%s: %lld of %lld refractor= nodes have no depth or no v2 above v1=; "
                    "filled from their neighbours (%s)\n", PROG, (long long)(rn2 - nuse),
                    (long long)rn2, SPEC11);
        fprintf(stderr, "%s: the start from refractor=, v1=%g m/s above its depth below the "
                "surface and its v2 at that depth and below, each linear between its %lld node%s "
                "and held beyond them, %lld active node%s held to vmin= or vmax= (%s)\n", PROG, v1,
                (long long)rn2, plural(rn2), (long long)ntc, plural(ntc), SPEC11);
    } else if (direct && dl.layer) {
        /* the gradient slower at the surface; then the depth where the
         * other becomes the slower within the direct waves' reach h, or
         * the reach, and the joint fit below it (sect. 5) */
        fprintf(stderr, "%s: the start v = %.6g + %.6g z' m/s, z' the depth below the surface, ",
                PROG, v0, gr);
        if (dfirst) {
            direct_clause(&dl, hl);
            if (two == 2)
                fprintf(stderr, ", to z' = %.4g m, where the joint fit becomes the slower, and below "
                        "it v = %.6g + %.6g z' m/s, the joint fit to all %lld picks", zx, v0b, gb,
                        (long long)nk);
            else
                fprintf(stderr, ", to z' = %.4g m, the top layer's thickness from the intercept "
                        "time, and below it v = %.6g + %.6g z' m/s, the joint fit to all %lld picks",
                        hl, v0b, gb, (long long)nk);
        } else {
            fprintf(stderr, "the joint fit to all %lld picks, ", (long long)nk);
            if (two == 2) {
                fprintf(stderr, "but from z' = %.4g m to z' = %.4g m, the top layer's thickness from "
                        "the intercept time, v = %.6g + %.6g z' m/s, the slower there, ", zx, hl, v0b,
                        gb);
                direct_clause(&dl, hl);
            } else {
                fprintf(stderr, "slower than v = %.6g + %.6g z' m/s to z' = %.4g m, the top layer's "
                        "thickness from the intercept time, ", v0b, gb, hl);
                direct_clause(&dl, hl);
            }
        }
        fprintf(stderr, ", %lld active node%s held to vmin= or vmax=\n", (long long)ntc,
                plural(ntc));
    } else
        fprintf(stderr, "%s: the start v = %.6g + %.6g z' m/s, z' the depth below the surface, "
                "fitted to %lld picks, %lld active node%s held to vmin= or vmax=\n", PROG, v0, gr,
                (long long)nk, (long long)ntc, plural(ntc));
    if (fitted && direct && !dl.found)
        fprintf(stderr, "%s: the picks show no direct segment, no break where t = d / v1 below it "
                "and t = t_i + d / v2 above it have v2 > v1 > 0 and t_i above 0 beyond rounding, "
                "so the start is the joint fit to every pick, as direct=n (%s)\n", PROG, SPEC);
    else if (fitted && direct && !dl.layer)
        fprintf(stderr, "%s: the picks show no distinct top layer: one gradient fits them as well "
                "as two lines, given their noise, n ln(SSR_joint / SSR_two) = %.4g not above 2 ln "
                "n = %.4g (Schwarz, 1978; the two lines t = d / %.6g m/s to %.6g m, then t = %.6g "
                "ms + d / %.6g m/s), so the start is the joint fit to every pick, as direct=n "
                "(%s)\n", PROG, dl.stat, dl.thr, dl.v1, dl.xc, 1e3 * dl.ti, dl.v2, SPEC);
    if (dl.layer) {
        /* the sizing notes: the top layer's thickness from the intercept
         * time against the cells' depth, and the march's straight-ray
         * start against the crossover, which the paths have not */
        if ((double)ncell * dx > 0.5 * hl) {
            int64_t nmax = (int64_t)floor(0.5 * hl / dx);

            fprintf(stderr, "%s: the direct waves show a top layer %.3g m thick, h = t_i v1 v2 / "
                    "2 sqrt(v2^2 - v1^2) with v1 = %.6g and v2 = %.6g m/s, and the cells are %g m "
                    "deep, more than h / 2: a smooth model on cells this coarse holds a layer that "
                    "thin too fast, ", PROG, hl, dl.v1, dl.v2, (double)ncell * dx);
            if (nmax >= 1)
                fprintf(stderr, "and an ncell= of at most %lld keeps the cells within h / 2 at "
                        "dx=%g, which lessens that bias but does not remove it (%s)\n",
                        (long long)nmax, dx, SPEC);
            else
                fprintf(stderr, "and at dx=%g even ncell=1 is deeper than h / 2: a dx= of at most "
                        "%g m with ncell=1 keeps the cells within it, which lessens that bias but "
                        "does not remove it (%s)\n", dx, floor(1e3 * 0.5 * hl) / 1e3, SPEC);
        }
        if (o.solver == FI_MARCH && FI_R0 * dx > dl.xc)
            fprintf(stderr, "%s: the march starts each source from straight rays within %g node "
                    "spacings, %g m at dx=%g, past the direct waves' crossover at %.6g m: its "
                    "times there average across the top layer's base, and a dx= of at most %g m "
                    "keeps the start within the crossover (%s)\n", PROG, FI_R0, FI_R0 * dx, dx,
                    dl.xc, floor(1e3 * dl.xc / FI_R0) / 1e3, SPEC2);
    }

    /* the coverage's memory, before any work (sect. 8): member 0's final
     * model marched again, with fresnel= every receiver's field held,
     * and the fine arrays of the measures of trust, agree='s too; the
     * mask is made for maskout= and for jvsout='s rows (sect. 12) */
    need = mko != NULL || jvo != NULL;
    if (cvo != NULL || seo != NULL || need || wyo != NULL) {
        double mbc = ft_coverage_mb(&m, &o, &pk);

        if (mbc < 0.0 && o.solver == FI_PATHS) {
            fprintf(stderr, "%s: the coverage: a grid of %lld nodes is too large for the paths' "
                    "edges (%s)\n", PROG, (long long)n, SPEC10);
            rc = 1;
            goto done;
        }
        if (mbc < 0.0) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        mbc += (agv != NULL ? 9.0 : 8.0) * (double)n * 8.0 / MB;
        if (mbc > o.mem_mb && o.solver == FI_PATHS) {
            fprintf(stderr, "%s: the coverage needs about %.0f MB, more than mem=%g, %.0f MB of it "
                    "the edge table of solver=paths (%s)\n", PROG, mbc, o.mem_mb,
                    (double)(fa_paths_bytes(&m.fine, o.star) - fa_pwork_bytes(&m.fine, o.star)) /
                    MB, SPEC10);
            rc = 1;
            goto done;
        }
        if (mbc > o.mem_mb) {
            fprintf(stderr, "%s: the coverage needs about %.0f MB, more than mem=%g%s (%s)\n",
                    PROG, mbc, o.mem_mb, o.method == FI_RAYS && o.fresnel > 0.0 ?
                    ", with every receiver's field held" : "", SPEC8);
            rc = 1;
            goto done;
        }
    }

    /* with choose=, lambda from the ladder's rung by its rule, then
     * fixed for member 0, every member and the checkerboard (sect. 11) */
    if (rule != FI_CHOOSE_NONE) {
        if ((lct = malloc((size_t)(6 * ld.n) * sizeof *lct)) == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        ld.lam   = lct;
        ld.chi2  = lct + ld.n;
        ld.rough = lct + 2 * ld.n;
        if (fi_ladder_run(&m, &o, &pk, s0, rule, &ld, &e) != 0) {
            fprintf(stderr, "%s: choose='s ladder: %s (%s)\n", PROG, gb_error_msg(&e), SPEC11);
            rc = 1;
            goto done;
        }
        fprintf(stderr, "%s: choose=%s on a ladder of %d weights from lmax=%g to lmin=%g, each rung "
                "%d to %d updates at its weight from the rung before it, with no stop at chi2 1: "
                "chi2 per pick %.4g to %.4g and roughness %.4g to %.4g, the smoothest rung to the "
                "roughest; ", PROG, choose, ld.n, ld.lmax, ld.lmin, ld.nitlo, ld.nithi, ld.chi2[0],
                ld.chi2[ld.n - 1], ld.rough[0], ld.rough[ld.n - 1]);
        if (rule == FI_CHOOSE_LCURVE && ld.found)
            fprintf(stderr, "the L-curve's corner at rung %d", ld.best + 1);
        else if (rule == FI_CHOOSE_LCURVE)
            fprintf(stderr, "no interior rung's curvature, so the middle rung, %d", ld.best + 1);
        else if (ld.found)
            fprintf(stderr, "the smoothest rung of chi2 per pick at most 1, rung %d", ld.best + 1);
        else
            fprintf(stderr, "no rung of chi2 per pick at most 1, so the roughest, rung %d",
                    ld.best + 1);
        fprintf(stderr, " of %d, lambda %.6g, fixed for member 0, every member and the "
                "checkerboard (%s)\n", ld.n, ld.lam[ld.best], SPEC11);
        o.lam0   = ld.lam[ld.best];
        o.lammin = o.lam0;
        o.lamfac = 1.0;
    }

    /* the inversion: member 0, the plain start and the picks */
    chi2   = malloc((size_t)(o.niter + 1) * sizeof *chi2);
    res    = malloc((size_t)nk * sizeof *res);
    if (chi2 == NULL || res == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    tr.chi2 = chi2;
    tr.res  = res;
    if (go != NULL && (grad = malloc((size_t)(m.ncz * m.ncx) * sizeof *grad)) == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    tr.grad = grad;
    if (fi_invert(&m, &o, &pk, s0, sc, &tr, &e) != 0) {
        fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e),
                tr.sect == 6 ? SPEC6 : tr.sect == 10 ? SPEC10 :
                o.method == FI_ADJOINT ? SPEC7 : SPEC);
        rc = 1;
        goto done;
    }
    if (o.fresnel > 0.0) {
        fprintf(stderr, "%s: rays widened to their Fresnel volumes at %g Hz: the run estimated at "
                "%.1f MB, %.1f MB of it the fields of %lld receiver station%s, against mem=%g: ",
                PROG, o.fresnel, tr.mb, tr.mbfld, (long long)tr.nrs, plural(tr.nrs), o.mem_mb);
        if (tr.nchunk > 1)
            fprintf(stderr, "marched %lld at a time in %lld chunks, each source once per chunk "
                    "(%s)\n", (long long)tr.kchunk, (long long)tr.nchunk, SPEC6);
        else
            fprintf(stderr, "held at once (%s)\n", SPEC6);
    }
    if (o.solver == FI_PATHS)
        fprintf(stderr, "%s: every forward by shortest paths of star=%d, %lld edges taken (%s)\n",
                PROG, o.star, (long long)tr.nedge, SPEC10);

    /* member 0's lines */
    {
        double l0 = o.lam0, l1 = o.lam0 * pow(o.lamfac, -(double)(tr.nit > 0 ? tr.nit - 1 : 0));

        l0 = l0 > o.lammin ? l0 : o.lammin;
        l1 = l1 > o.lammin ? l1 : o.lammin;
        if (tr.nit > 0)
            fprintf(stderr, "%s: chi2 %.4g at the start, %.4g after %d update%s, lambda %g to "
                    "%g\n", PROG, chi2[0], chi2[tr.nit], tr.nit, plural(tr.nit), l0, l1);
        else
            fprintf(stderr, "%s: chi2 %.4g at the start, no update\n", PROG, chi2[0]);
    }
    if (o.method == FI_ADJOINT) {
        fprintf(stderr, "%s: %lld node value%s clipped to vmin=%g or vmax=%g m/s and %lld step%s "
                "limited by maxdv=%g, over %lld quasi-Newton step%s in %d update%s (%s)\n", PROG,
                (long long)tr.nclip, plural(tr.nclip), o.vmin, o.vmax, (long long)tr.nlim,
                plural(tr.nlim), o.maxdv, (long long)tr.nstep, plural(tr.nstep), tr.nit,
                plural(tr.nit), SPEC7);
        fprintf(stderr, "%s: %lld evaluation%s of J, each a march and an adjoint of every source, "
                "and %lld trial step%s halved in the line searches (%s)\n", PROG,
                (long long)tr.neval, plural(tr.neval), (long long)tr.nhalf, plural(tr.nhalf),
                SPEC7);
        if (tr.stall)
            fprintf(stderr, "%s: in update %d, step %d, no trial of the line search lowered J, so "
                    "the run stops at the model before it, chi2 %.4g (%s)\n", PROG, tr.stallup,
                    tr.stallit, tr.chi2r, SPEC7);
    } else {
        fprintf(stderr, "%s: %lld node value%s clipped to vmin=%g or vmax=%g m/s and %lld limited "
                "by maxdv=%g over %d update%s (%s)\n", PROG, (long long)tr.nclip,
                plural(tr.nclip), o.vmin, o.vmax, (long long)tr.nlim, o.maxdv, tr.nit,
                plural(tr.nit), SPEC);
        nsol = tr.nit + tr.stall + (tr.nswitch >= 0);
        fprintf(stderr, "%s: %lld of %lld rays failed and were replaced by the straight segment "
                "from receiver to source, over %d update%s (%s)\n", PROG, (long long)tr.nfail,
                (long long)(nk * nsol), nsol, plural(nsol), SPEC3);
        if (tr.nhalf > 0)
            fprintf(stderr, "%s: %lld step%s halved toward the model before it where chi2 rose "
                    "(%s)\n", PROG, (long long)tr.nhalf, plural(tr.nhalf), SPEC);
        if (tr.nswitch >= 0)
            fprintf(stderr, "%s: update %d with Fresnel rows raised chi2 from %.4g to %.4g still "
                    "after %d halvings, so the run went on from the model of update %d with thin "
                    "rays (%s)\n",
                    PROG, tr.nswitch, chi2[tr.nswitch - 1], tr.chi2sw, FI_HALVES, tr.nswitch - 1,
                    SPEC6);
        if (tr.stall)
            fprintf(stderr, "%s: update %d raised chi2 from %.4g to %.4g still after %d halvings, "
                    "so the model of update %d is kept and the run stops (%s)\n", PROG, tr.nit + 1,
                    chi2[tr.nit], tr.chi2r, FI_HALVES, tr.nit, SPEC);
    }

    /* the measures of trust (sect. 8): member 0's final Vp, its
     * coverage, the members after it, the checkerboard on their mean
     * and the mask */
    buf  = malloc((size_t)n * sizeof *buf);
    mean = malloc((size_t)n * sizeof *mean);
    rall = malloc((size_t)np * sizeof *rall);
    if (buf == NULL || mean == NULL || rall == NULL) {
        fprintf(stderr, "%s: out of memory\n", PROG);
        rc = 1;
        goto done;
    }
    ft_vp(&m, sc, buf);
    memcpy(mean, buf, (size_t)n * sizeof *mean);
    if (cvo != NULL || seo != NULL || need || wyo != NULL) {
        int64_t nlow = 0;
        int     wway = wyo != NULL || (need && twoway);

        /* the sectors for secout=, and the ways for wayout= and, with
         * twoway=, the mask */
        cov = malloc((size_t)n * sizeof *cov);
        sec = seo != NULL ? malloc((size_t)n * sizeof *sec) : NULL;
        way = wway ? malloc((size_t)n * sizeof *way) : NULL;
        if (cov == NULL || (seo != NULL && sec == NULL) || (wway && way == NULL)) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        if (ft_coverage(&m, &o, &pk, sc, cov, sec, way, &e) != 0) {
            fprintf(stderr, "%s: the coverage: %s (%s)\n", PROG, gb_error_msg(&e), SPEC8);
            rc = 1;
            goto done;
        }
        for (i = 0; i < n; i++) nlow += m.gnd[i] && ft_written(cov[i], dbl) < covmin * dx;
        if (o.method == FI_ADJOINT)
            fprintf(stderr, "%s: the coverage of member 0's final model, the adjoint of each "
                    "source's march with unit weights: %lld of %lld ground nodes below covmin=%g "
                    "times dx= (%s)\n", PROG, (long long)nlow, (long long)ng, covmin, SPEC8);
        else if (o.fresnel > 0.0)
            fprintf(stderr, "%s: the coverage of member 0's final model, its rays widened to their "
                    "Fresnel volumes at %g Hz: %lld of %lld ground nodes below covmin=%g times dx= "
                    "(%s)\n", PROG, o.fresnel, (long long)nlow, (long long)ng, covmin, SPEC8);
        else
            fprintf(stderr, "%s: the coverage of member 0's final model, its rays: %lld of %lld "
                    "ground nodes below covmin=%g times dx= (%s)\n", PROG, (long long)nlow,
                    (long long)ng, covmin, SPEC8);
    }
    if (eo.nens > 1) {
        if (((sdo != NULL || need) && (sd = malloc((size_t)n * sizeof *sd)) == NULL) ||
            (echi2 = malloc((size_t)eo.nens * sizeof *echi2)) == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        st.vfile  = vfile;
        st.zp     = zpc;
        st.v0     = two > 0 ? dl.v0j : v0;
        st.g      = two > 0 ? dl.gj : gr;
        st.v0b    = dl.v0s;
        st.gb     = dl.gs;
        st.two    = two > 0;
        st.reach  = hl;
        et.chi2lo = et.chi2hi = chi2[tr.nit];
        et.nitlo  = et.nithi = tr.nit;
        et.khi    = 0;
        et.chi2   = echi2;
        echi2[0]  = chi2[tr.nit];
        if (ft_ensemble(&m, &o, &pk, &st, &eo, buf, mean, sd, &et, &e) != 0) {
            fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC8);
            rc = 1;
            goto done;
        }
        fprintf(stderr, "%s: an ensemble of %d members, member k drawn from seed=%lld + k, "
                "members 1 to %d from starts times 1 + phi, phi of rms pert=%g over lx=%g m and "
                "lz=%g m%s, and from their picks plus sigma's noise: final chi2 per pick %.4g to "
                "%.4g, the largest member %d's, after %d to %d updates; used %d of %d, those at or "
                "below chimax=%g, in the mean and the spread (%s)\n", PROG, eo.nens,
                (long long)eo.seed, eo.nens - 1, eo.pert, eo.lx, eo.lz,
                fitted ? ", v0 and g each within pert= of their fit" : "", et.chi2lo,
                et.chi2hi, et.khi, et.nitlo, et.nithi, et.nused, eo.nens, eo.chimax, SPEC8);
        for (k = 0; k < eo.nens; k++)
            if (!(echi2[k] <= eo.chimax))
                fprintf(stderr, "%s: member %lld's final chi2 per pick %.4g is above chimax=%g, so "
                        "it is left out of the mean and the spread (%s)\n", PROG, (long long)k,
                        echi2[k], eo.chimax, SPEC8);
        if (et.nused < 2) {
            fprintf(stderr, "%s: %d of the %d members end above chimax=%g, so fewer than two are "
                    "left for the mean and the spread: a smaller pert=, a larger lamfac= or a "
                    "larger niter= lets the members fit (%s)\n", PROG, eo.nens - et.nused,
                    eo.nens, eo.chimax, SPEC8);
            rc = 1;
            goto done;
        }
        if (o.eps == 0.0 && o.method == FI_ADJOINT)
            fprintf(stderr, "%s: with eps=0 the members' spread where the coverage is low is what "
                    "each member's descent leaves of its start, the roughness moving the model "
                    "there more than the picks do (%s)\n", PROG, SPEC8);
        else if (o.eps == 0.0)
            fprintf(stderr, "%s: with eps=0 the members' spread below the rays is the picks' "
                    "noise alone: the roughness fixes the nodes no ray reaches from the covered "
                    "ones, the same way in every member; eps= above 0 ties each member to its own "
                    "start, so that the spread shows what the picks leave free (%s)\n", PROG,
                    SPEC8);
    }
    if (eo.square > 0) {
        chk   = malloc((size_t)n * sizeof *chk);
        cchi2 = malloc((size_t)(o.niter + 1) * sizeof *cchi2);
        if (chk == NULL || cchi2 == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        ct.chi2 = cchi2;
        if (ft_checker(&m, &o, &pk, &eo, s0, mean, chk, &ct, &e) != 0) {
            fprintf(stderr, "%s: %s (%s)\n", PROG, gb_error_msg(&e), SPEC8);
            rc = 1;
            goto done;
        }
        fprintf(stderr, "%s: a checkerboard, the mean model times 1 +- chkamp=%g in squares of "
                "%lld coarse cells (%g m) a side, its times with sigma's noise from seed=%lld, "
                "inverted from member 0's start: chi2 %.4g at the start, %.4g after %d update%s "
                "(%s)\n", PROG, eo.chkamp, (long long)eo.square,
                (double)(eo.square * ncell) * dx, (long long)eo.seed, cchi2[0], cchi2[ct.nit],
                ct.nit, plural(ct.nit), SPEC8);
    }
    /* the mask, for maskout= and for jvsout='s rows, with agree= one
     * more of its rules (sect. 8 and 12) */
    if (need) {
        if ((msk = malloc((size_t)n * sizeof *msk)) == NULL) {
            fprintf(stderr, "%s: out of memory\n", PROG);
            rc = 1;
            goto done;
        }
        nmask = ft_mask(&m, dbl, mean, cov, covmin * dx, eo.nens > 1 ? sd : NULL, sdmax,
                        eo.square > 0 ? chk : NULL, chkmin, twoway ? way : NULL, agv, maxdiff, msk,
                        mcnt);
    }
    if (mko != NULL) {
        fprintf(stderr, "%s: maskout= leaves out %lld of %lld ground nodes: %lld below covmin=%g "
                "times dx=", PROG, (long long)nmask, (long long)ng, (long long)mcnt[0], covmin);
        if (eo.nens > 1) fprintf(stderr, ", %lld above sdmax=%g", (long long)mcnt[1], sdmax);
        if (eo.square > 0) fprintf(stderr, ", %lld below chkmin=%g", (long long)mcnt[2], chkmin);
        if (twoway) fprintf(stderr, ", %lld not crossed by rays both ways", (long long)mcnt[3]);
        if (agv != NULL)
            fprintf(stderr, ", %lld disagree with agree= by more than maxdiff=%g",
                    (long long)mcnt[4], maxdiff);
        fprintf(stderr, " (%s)\n", SPEC8);
        if (o.method == FI_ADJOINT)
            fprintf(stderr, "%s: method=adjoint's mask has no rule of direction: it does not leave "
                    "out ground crossed from one side only, such as the line beyond the outermost "
                    "shots, where the model can be wrong while the members agree (%s)\n", PROG,
                    SPEC8);
        else if (twoway) {
            int64_t ncov = 0, nwc = 0;

            /* a note when the rule of both ways leaves out nearly all
             * the covered ground, as on a line whose receivers lie on
             * one side of every shot */
            for (i = 0; i < n; i++) {
                if (!m.gnd[i] || ft_written(cov[i], dbl) < covmin * dx) continue;
                ncov++;
                nwc += ft_written(way[i], dbl) < 3.0;
            }
            if (ncov > 0 && (double)nwc >= MOST * (double)ncov)
                fprintf(stderr, "%s: the rule of both ways leaves out %lld of the %lld ground "
                        "nodes the coverage keeps, nearly all: where the receivers lie on one side "
                        "of every shot no node is crossed both ways, and twoway=n leaves the mask "
                        "to its other rules (%s)\n", PROG, (long long)nwc, (long long)ncov, SPEC8);
        }
    }

    /* jvsout='s rows of P refraction, cell by cell and depth by depth,
     * as the earlier fbtomo, PR #17, wrote them for jointvs (sect. 12):
     * the ground nodes within jwx along the line and jwin in depth below
     * the profile, each a spacing's EDGE wider; a row where the mask
     * keeps one or more and half of the window's or more, its value
     * their mean Vp and its sigma their mean spread over Vp, at least
     * 0.05, or 0.1 without an ensemble */
    if (jvo != NULL) {
        for (k = 0; k < njc; k++) {
            double s = jcs[k];
            int    j;

            if (!isfinite(s)) continue;
            for (j = 0; j < njd; j++) {
                double  flo = ceil((s - jwx - EDGE * dx - g.ox) / dx);
                double  fhi = floor((s + jwx + EDGE * dx - g.ox) / dx);
                double  sv = 0.0, ss = 0.0;
                int64_t nwin = 0, nkept = 0, lo, hi;

                if (fhi < 0.0 || flo > (double)(g.nx - 1)) continue;
                lo = flo < 0.0 ? 0 : (int64_t)flo;
                hi = fhi > (double)(g.nx - 1) ? g.nx - 1 : (int64_t)fhi;
                for (ix = lo; ix <= hi; ix++) {
                    if (!(fabs(g.ox + (double)ix * dx - s) <= jwx + EDGE * dx)) continue;
                    for (iz = 0; iz < g.nz; iz++) {
                        double v, zb;

                        i  = ix * g.nz + iz;
                        zb = g.oz + (double)iz * dx - colz[ix];
                        if (!gnd[i] || !(fabs(zb - jdep[j]) <= jwin + EDGE * dx)) continue;
                        nwin++;
                        if (isnan(msk[i])) continue;
                        nkept++;
                        v   = ft_written(msk[i], dbl);
                        sv += v;
                        if (eo.nens > 1) ss += ft_written(sd[i], dbl) / v;
                    }
                }
                if (nkept == 0 || 2 * nkept < nwin) continue;
                jrow[7 * njr]     = 0.0;
                jrow[7 * njr + 1] = sv / (double)nkept;
                jrow[7 * njr + 2] = eo.nens > 1 ? fmax(0.05, ss / (double)nkept) : 0.1;
                jrow[7 * njr + 3] = 4.0;
                jrow[7 * njr + 4] = 0.0;
                jrow[7 * njr + 5] = (double)k;
                jrow[7 * njr + 6] = jdep[j];
                njr++;
            }
        }
        fprintf(stderr, "%s: jvsout= holds %lld of %lld rows, %lld cell%s by %d depth%s: a P row "
                "where the mask keeps a node or more and half or more of the ground nodes within "
                "jvsx=%g m along the line and jvswin=%g m in depth below the profile, Vp their "
                "mean and sigma %s; the cells at %s (%s)\n", PROG, (long long)njr,
                (long long)(njc * njd), (long long)njc, plural(njc), njd, plural(njd), jwx, jwin,
                eo.nens > 1 ? "the larger of 0.05 and their mean sdout= over vp.rsf" :
                "0.1, with no ensemble", ln.have ? "(x - line_x0) line_ux + (y - line_y0) line_uy "
                "along surface='s line" : "their x, column 2, as the distance along the line",
                SPEC12);
    }

    /* the outputs: vp.rsf the ensemble's mean, the side outputs of the
     * runs past member 0 and then member 0's own */
    if (write_as(out, dbl, mean, n, &e) != 0 ||
        (sdo != NULL && write_as(sdo, dbl, sd, n, &e) != 0) ||
        (cvo != NULL && write_as(cvo, dbl, cov, n, &e) != 0) ||
        (seo != NULL && write_as(seo, dbl, sec, n, &e) != 0) ||
        (wyo != NULL && write_as(wyo, dbl, way, n, &e) != 0) ||
        (cko != NULL && write_as(cko, dbl, chk, n, &e) != 0) ||
        (mko != NULL && write_as(mko, dbl, msk, n, &e) != 0)) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    if (fuo != NULL) {
        /* full=: the unmasked mean, each air node the first ground node
         * below it, as the earlier fbtomo, PR #17, filled it for the
         * wave tools, and float for them whatever the table's type
         * (sect. 12) */
        for (ix = 0; ix < g.nx; ix++) {
            double v = 0.0;

            for (iz = g.nz - 1; iz >= 0; iz--) {
                i = ix * g.nz + iz;
                if (gnd[i]) v = mean[i];
                buf[i] = v;
            }
        }
        if (write_as(fuo, 0, buf, n, &e) != 0) { rc = gbcli_fail(PROG, &e); goto done; }
    }
    if (jvo != NULL && (jvs_axes(jvo, njr, dbl, &e) != 0 ||
                        write_as(jvo, dbl, jrow, 7 * njr, &e) != 0)) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    if (so != NULL) {
        ft_vp(&m, s0, buf);
        if (write_as(so, dbl, buf, n, &e) != 0) { rc = gbcli_fail(PROG, &e); goto done; }
    }
    if (ro != NULL) {
        for (i = 0; i < np; i++) rall[i] = NAN;
        for (k = 0; k < nk; k++) rall[pk.row[k]] = res[k];
        if (write_as(ro, dbl, rall, np, &e) != 0) { rc = gbcli_fail(PROG, &e); goto done; }
    }
    if (mo != NULL) {
        if (vec_axes(mo, tr.nit + 1, dbl, "Iteration", NULL, &e) != 0 ||
            write_as(mo, dbl, chi2, tr.nit + 1, &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }
    if (go != NULL && write_as(go, dbl, grad, m.ncz * m.ncx, &e) != 0) {
        rc = gbcli_fail(PROG, &e);
        goto done;
    }
    if (lco != NULL) {
        double *row = lct + 3 * ld.n;

        for (k = 0; k < ld.n; k++) {
            row[3 * k]     = ld.lam[k];
            row[3 * k + 1] = ld.chi2[k];
            row[3 * k + 2] = ld.rough[k];
        }
        if (write_as(lco, dbl, row, 3 * ld.n, &e) != 0) {
            rc = gbcli_fail(PROG, &e);
            goto done;
        }
    }

done:
    fi_map_free(&m);
    free(tab);
    free(px);
    free(pe);
    free(ind);
    free(colz);
    free(zs);
    free(stv);
    free(s0);
    free(sc);
    free(buf);
    free(dd);
    free(chi2);
    free(res);
    free(rall);
    free(grad);
    free(pz);
    free(gnd);
    free(keep);
    free(top);
    free(pk.sx);
    free(pk.sz);
    free(pk.rx);
    free(pk.rz);
    free(pk.t);
    free(pk.sig);
    free(pk.src);
    free(pk.row);
    free(mean);
    free(sd);
    free(cov);
    free(sec);
    free(way);
    free(chk);
    free(msk);
    free(zpc);
    free(vfile);
    free(cchi2);
    free(echi2);
    free(dl.xo);
    free(rfv);
    free(lct);
    free(agv);
    free(jcl);
    free(jcs);
    free(jrow);
    gb_close(pf, &e);
    gb_close(stf, &e);
    gb_close(rff, &e);
    gb_close(agf, &e);
    gb_close(jcf, &e);
    if (rc != 0) {
        gb_discard(out);
        gb_discard(ro);
        gb_discard(mo);
        gb_discard(so);
        gb_discard(go);
        gb_discard(sdo);
        gb_discard(cvo);
        gb_discard(seo);
        gb_discard(cko);
        gb_discard(mko);
        gb_discard(wyo);
        gb_discard(lco);
        gb_discard(fuo);
        gb_discard(jvo);
    }
    if (gb_close(out, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(ro, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(mo, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(so, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(go, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(sdo, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(cvo, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(seo, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(cko, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(mko, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(wyo, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(lco, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(fuo, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    if (gb_close(jvo, &e) != 0 && rc == 0) rc = gbcli_fail(PROG, &e);
    gbcli_free(&a);
    return rc;
}
