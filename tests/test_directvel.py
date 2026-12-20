#!/usr/bin/env python3
# directvel's tests: docs/specs/refraction-statics-v1.md sect. 3.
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
directvel's tests, docs/specs/refraction-statics-v1.md sect. 3.

V1, the fit: twenty sources along a line, V1 from 500 to 900 m/s and
t0 of a few milliseconds, near-offset picks with 1 ms of noise and a
tenth of them stray by 30 to 80 ms, rows shuffled: each source's V1,
t0, count and rms against a numpy statement of the same reweighted
least squares (np.linalg.lstsq on rows scaled by the weights) to
1e-9 relative.
V2, the robustness: V1 within 3 percent at every source of the
unweighted fit to its picks before any was made stray, where the
unweighted fit of the stray picks (niter=1) misses by ten times more
somewhere (2.0 and 34 percent at this seed). Huber's weights bound a
stray pick's pull, they do not remove it: what is left is about the
stray share times the width, 0.1 x 4 ms here, over the picks' spread
of distance.
V3, the running median along the line (nmed=5) against numpy exactly.
V4, what is left out and counted: a pick of no time, a source of two
picks, one of picks at one distance, one of a falling line.
V5, a float table of n1 = 3 gives a float output, the distance taken
as |xr - xs|.
V6, every refusal by its line, before the output exists.

    tests/test_directvel.py --build build --core <core checkout>
'''
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import Harness                                     # noqa: E402

SPEC = '(docs/specs/refraction-statics-v1.md sect. 3)'


def irls(d, t, niter=6, huber=0.004):
    '''delaytime's reweighting on t = t0 + d s: (t0, s, rms).'''
    a = np.stack([np.ones_like(d), d], axis=1)
    w = np.ones_like(t)
    for _ in range(niter):
        m = np.linalg.lstsq(a * w[:, None], t * w, rcond=None)[0]
        r = t - a @ m
        w = np.where(np.abs(r) <= huber, 1.0, np.sqrt(huber / np.maximum(np.abs(r), 1e-300)))
    return m[0], m[1], np.sqrt(np.mean(r ** 2))


def running_median(v, nmed):
    out = np.empty_like(v)
    for i in range(v.size):
        h = min(nmed // 2, i, v.size - 1 - i)
        out[i] = np.median(v[i - h:i + h + 1])
    return out


def line_of_picks(rng, ns=20, stray=0.1):
    xs   = np.arange(ns) * 50.0 + 1000.0
    v1   = 500.0 + 400.0 * (0.5 + 0.5 * np.sin(xs / 300.0))
    t0   = rng.uniform(0.001, 0.004, ns)
    rows = []
    for k in range(ns):
        off = np.concatenate([-np.arange(5, 65, 5.0), np.arange(5, 65, 5.0)])
        t   = t0[k] + np.abs(off) / v1[k] + rng.normal(0, 0.001, off.size)
        bad = rng.random(off.size) < stray
        ts  = t.copy()
        ts[bad] += rng.uniform(0.03, 0.08, bad.sum())
        rows += [(xs[k], xs[k] + o, abs(o), tt, tc) for o, tt, tc in zip(off, ts, t)]
    rows = np.array(rows)
    rows = rows[rng.permutation(len(rows))]
    ## V1 of each source's picks before any was made stray, unweighted
    clean = np.array([1 / np.polyfit(rows[rows[:, 0] == x, 2], rows[rows[:, 0] == x, 4], 1)[0]
                      for x in xs])
    return xs, clean, t0, rows[:, :4]


def run_table(h, rows, args=(), name=None):
    p   = h.write(name or f'tab{h.n}.rsf', rows)
    o   = h.out()
    res = h.run(list(args) + [p, o])
    if res.returncode != 0:
        return None, res
    return np.asarray(h.read(o).array, 'f8').reshape(-1, 5), res


def v1_v3(h, rng):
    xs, v1, t0, rows = line_of_picks(rng)
    got, p = run_table(h, rows)
    first  = f'out{h.n}.rsf'
    h.check('V1 runs', got is not None, p.stderr.decode())
    if got is None:
        return
    want = []
    for x in np.unique(rows[:, 0]):
        sel = rows[:, 0] == x
        ## the tool sums each source's picks in the table's order
        a0, s, rms = irls(rows[sel, 2], rows[sel, 3])
        want.append((x, 1 / s, a0, sel.sum(), rms))
    want = np.array(want)
    err = np.max(np.abs(got - want) / np.maximum(np.abs(want), 1e-12))
    h.check('V1 the fit against numpy to 1e-9', got.shape == want.shape and err < 1e-9,
            f'{got.shape} {want.shape} rel {err:.3e}')
    miss = np.max(np.abs(got[:, 1] / v1 - 1))
    h.check('V2 V1 within 3 percent of the fit before the stray picks', miss < 0.03,
            f'{miss:.4f}')
    one, _ = run_table(h, rows, ['niter=1'])
    miss1 = np.max(np.abs(one[:, 1] / v1 - 1))
    h.check('V2 the unweighted fit misses by ten times more', miss1 > 0.3 and miss1 > 10 * miss,
            f'{miss1:.4f} vs {miss:.4f}')
    med, _ = run_table(h, rows, ['nmed=5'])
    h.check('V3 the running median along the line, exactly',
            np.array_equal(med[:, 1], running_median(got[:, 1], 5))
            and np.array_equal(med[:, [0, 2, 3, 4]], got[:, [0, 2, 3, 4]]))
    hd = h.header(first)
    h.check('V1 the columns named', 'directvel_columns="xs,v1,t0,n,rms"' in hd, hd)
    h.check('V1 the type kept', 'native_double' in hd, hd)


def v4_left_out(h, rng):
    good = [(0.0, 0.0 + d, d, 0.002 + d / 600) for d in (10.0, 20.0, 30.0, 40.0)]
    good.append((0.0, 50.0, 50.0, 0.0))                       # no time
    few  = [(100.0, 110.0, 10.0, 0.02), (100.0, 120.0, 20.0, 0.04)]
    same = [(200.0, 210.0, 10.0, 0.02), (200.0, 190.0, 10.0, 0.021), (200.0, 210.0, 10.0, 0.019)]
    fall = [(300.0, 300.0 + d, d, 0.1 - d / 1000) for d in (10.0, 20.0, 30.0)]
    got, p = run_table(h, np.array(good + few + same + fall))
    err = p.stderr.decode()
    h.check('V4 the one source fitted', got is not None and got.shape == (1, 5)
            and abs(got[0, 1] - 600) < 1e-6, err)
    h.check('V4 the rest counted', '1 of 4 sources fitted from 12 picks (1 with no time or no '
            'distance above zero left out), 1 with fewer than nmin=3 picks, 2 with no slope '
            'above zero' in err, err)


def v5_float(h, rng):
    rows = np.array([(0.0, d, 0.001 + d / 700) for d in (5.0, 10.0, 15.0, 20.0)], 'f4')
    got, p = run_table(h, rows, name='f3.rsf')
    hd = h.header(f'out{h.n}.rsf')
    h.check('V5 n1 = 3 in, the distance |xr - xs|',
            got is not None and abs(got[0, 1] - 700) < 0.05, p.stderr.decode())
    h.check('V5 float in, float out', 'native_float' in hd, hd)


def v6_refusals(h, rng):
    def refused(name, args, rows, line):
        p0 = h.write(f'r{h.n}.rsf', rows)
        o  = h.out()
        p  = h.run(list(args) + [p0, o])
        err = p.stderr.decode()
        h.check(f'V6 {name}: refused by its line', p.returncode == 1 and line in err, err)
        h.check(f'V6 {name}: before the output exists', not h.exists(o))

    ok = np.array([(0.0, d, d, d / 500) for d in (10.0, 20.0, 30.0)])
    bad_args = (f'directvel: niter= is 1 or more, huber= above zero, nmin= 2 or more and '
                f'nmed= odd and positive {SPEC}')
    for args in (['niter=0'], ['huber=0'], ['nmin=1'], ['nmed=4'], ['nmed=0']):
        refused(' '.join(args), args, ok, bad_args)
    refused('n1 = 5', [], np.zeros((3, 5)),
            f'directvel: the picks are n1 = 4 (xs, xr, distance, time) or 3 (xs, xr, time), '
            f'not n1 = 5 {SPEC}')
    refused('no source fitted', ['nmin=4'], ok,
            f'directvel: no source fitted of 1: 1 with fewer than nmin=4 picks, 0 with its '
            f'picks at one distance or a slope not above zero {SPEC}')


def main():
    h   = Harness.from_argv('directvel')
    rng = np.random.default_rng(1964)
    v1_v3(h, rng)
    v4_left_out(h, rng)
    v5_float(h, rng)
    v6_refusals(h, rng)
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
