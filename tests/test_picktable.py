#!/usr/bin/env python3
# picktable's tests: docs/specs/refraction-statics-v1.md sect. 2.
#
# Written by Aaron Girard, Center for Wave Phenomena,
# Colorado School of Mines, December 2026.
#
# Copyright 2026 The gabbro authors
#
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 The gabbro authors
# Provenance: original work.
'''
picktable's tests, docs/specs/refraction-statics-v1.md sect. 2.

K1, the selection: random first breaks of four gathers of seven
traces, a third with no pick and some not finite, joined to positions
given every way the spec allows (xs= per gather and per trace, xr=
per trace and per spread, dist= given and not) under three distance
ranges, against a numpy statement of the same rule: the same rows in
the same order, exact for double picks, and for float picks the
double result rounded to float, which is what the tool writes.
K2, none=empty: no pick kept writes a table of no rows and says so.
K3, every refusal by its line, each before the output exists.

    tests/test_picktable.py --build build --core <core checkout>
'''
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import Harness                                     # noqa: E402

NS, NR = 4, 7                   # gathers, traces in each


def reference(t, xs, xr, dist, dmin, dmax):
    '''the rows the spec keeps, (xs, xr, dist, time) in trace order.'''
    ntr = t.size
    s   = xs if xs.size == ntr else np.repeat(xs, ntr // xs.size)
    r   = xr if xr.size == ntr else np.tile(xr, ntr // xr.size)
    d   = dist if dist is not None else np.abs(r - s)
    ok  = (np.isfinite(t) & (t > 0) & np.isfinite(s) & np.isfinite(r)
           & np.isfinite(d) & (d >= dmin) & (d <= dmax))
    return np.stack([s[ok], r[ok], d[ok], t[ok]], axis=1)


def k1_selection(h, rng):
    for dtype in ('float64', 'float32'):
        t = rng.uniform(0.01, 0.5, (NS, NR, 3))
        t[..., 0][rng.random((NS, NR)) < 0.33] = 0.0
        t[1, 2, 0] = np.nan
        t = t.astype(dtype)
        fb   = h.write(f'fb_{dtype}.rsf', t)
        tt   = t[..., 0].ravel().astype('f8')
        xsg  = rng.uniform(0, 1000, NS).astype(dtype)
        xst  = rng.uniform(0, 1000, NS * NR).astype(dtype)
        xrt  = rng.uniform(0, 1000, NS * NR).astype(dtype)
        xrs  = rng.uniform(0, 1000, NR).astype(dtype)
        dst  = rng.uniform(0, 600, NS * NR).astype(dtype)
        dst[5] = np.inf
        paths = {name: h.write(f'{name}_{dtype}.rsf', v) for name, v in
                 (('xsg', xsg), ('xst', xst), ('xrt', xrt), ('xrs', xrs), ('dst', dst))}
        for sname, xs in (('xsg', xsg), ('xst', xst)):
            for rname, xr in (('xrt', xrt), ('xrs', xrs)):
                for dname, dist in ((None, None), ('dst', dst)):
                    for dmin, dmax in ((0.0, None), (150.0, None), (100.0, 400.0)):
                        want = reference(tt, xs.astype('f8'), xr.astype('f8'),
                                         None if dist is None else dist.astype('f8'),
                                         dmin, np.inf if dmax is None else dmax)
                        args = [f'xs={paths[sname]}', f'xr={paths[rname]}', f'dmin={dmin}']
                        if dname:
                            args.append(f'dist={paths[dname]}')
                        if dmax is not None:
                            args.append(f'dmax={dmax}')
                        o = h.out()
                        p = h.run(args + ['none=empty', fb, o])
                        tag = f'{dtype} xs {sname} xr {rname} dist {dname} {dmin}..{dmax}'
                        if p.returncode != 0:
                            h.check(f'K1 runs, {tag}', False, p.stderr.decode())
                            continue
                        hd = h.header(o)
                        n2 = int(hd.split('n2=')[1].split()[0])
                        got = (np.zeros((0, 4)) if n2 == 0 else
                               np.asarray(h.read(o).array, 'f8').reshape(-1, 4))
                        want = want.astype(dtype).astype('f8')
                        h.check(f'K1 the rows, {tag}', got.shape == want.shape
                                and np.array_equal(got, want), f'{got.shape} vs {want.shape}')
                        h.check(f'K1 the type kept, {tag}',
                                ('native_double' in hd) == (dtype == 'float64'))
                        h.check(f'K1 the columns named, {tag}',
                                'picktable_columns="xs,xr,dist,time"' in hd)
                        kept = len(want)
                        h.check(f'K1 the count on stderr, {tag}',
                                f'{kept} of {NS * NR} traces kept' in p.stderr.decode(),
                                p.stderr.decode())


def k2_empty(h, rng):
    t  = np.zeros((2, 3, 3), 'f4')
    fb = h.write('fb_zero.rsf', t)
    xs = h.write('xs2.rsf', np.array([0.0, 100.0], 'f4'))
    xr = h.write('xr3.rsf', np.array([0.0, 10.0, 20.0], 'f4'))
    o  = h.out()
    p  = h.run([f'xs={xs}', f'xr={xr}', 'none=empty', fb, o])
    hd = h.header(o) if h.exists(o) else ''
    h.check('K2 none=empty writes a table of no rows',
            p.returncode == 0 and 'n1=4' in hd and 'n2=0' in hd, p.stderr.decode() + hd)
    h.check('K2 and says so', 'none=empty, so a table of no rows' in p.stderr.decode(),
            p.stderr.decode())


def k3_refusals(h, rng):
    t  = rng.uniform(0.1, 0.2, (2, 3, 3)).astype('f4')
    fb = h.write('fb_r.rsf', t)
    xs = h.write('xs_r.rsf', np.array([0.0, 100.0], 'f4'))
    xr = h.write('xr_r.rsf', np.array([0.0, 10.0, 20.0], 'f4'))
    bad = h.write('bad5.rsf', np.zeros(5, 'f4'))
    zero = h.write('fb_z.rsf', np.zeros((2, 3, 3), 'f4'))
    ints = h.write('fb_i.rsf', np.ones((2, 3, 3), 'i4'))
    spec = '(docs/specs/refraction-statics-v1.md sect. 2)'

    def refused(name, args, line):
        o = h.out()
        p = h.run(args + [o])
        err = p.stderr.decode()
        h.check(f'K3 {name}: refused by its line',
                p.returncode == 1 and line in err, err)
        h.check(f'K3 {name}: before the output exists', not h.exists(o))

    refused('xs= of another count', [f'xs={bad}', f'xr={xr}', fb],
            f'picktable: xs= holds 5 values; it takes one per gather (2) or one per trace (6) {spec}')
    refused('xr= of another count', [f'xs={xs}', f'xr={bad}', fb],
            f'picktable: xr= holds 5 values; it takes one per trace (6) or one per trace of a gather (3) {spec}')
    refused('dist= of another count', [f'xs={xs}', f'xr={xr}', f'dist={bad}', fb],
            f'picktable: dist= holds 5 values; it takes one per trace (6) {spec}')
    refused('no xr=', [f'xs={xs}', fb], 'picktable: xs= and xr= must be given')
    refused('dmax= below dmin=', [f'xs={xs}', f'xr={xr}', 'dmin=10', 'dmax=5', fb],
            'picktable: dmax= is below dmin=')
    refused('int picks', [f'xs={xs}', f'xr={xr}', ints],
            'picktable: the picks is native_int; float or double only, run dd first')
    refused('no pick kept', [f'xs={xs}', f'xr={xr}', zero],
            f'picktable: no pick kept of 6 traces: 6 with no pick, 0 outside dmin= to dmax= '
            f'or with a position not finite; widen the distances, or none=empty writes a '
            f'table of no rows {spec}')


def main():
    h   = Harness.from_argv('picktable')
    rng = np.random.default_rng(520)
    k1_selection(h, rng)
    k2_empty(h, rng)
    k3_refusals(h, rng)
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
