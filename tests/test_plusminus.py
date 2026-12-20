#!/usr/bin/env python3
# plusminus's tests: docs/specs/refraction-statics-v1.md sect. 4.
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
plusminus's tests, docs/specs/refraction-statics-v1.md sect. 4.

M1, the method exactly: stations every 10 m over 600 m and a shot at
every fourth, head-wave picks beyond 30 m made by the delay-time
equation with the delay varying along the line and the refractor's
slowness rising linearly. The plus time gives every delay to 1e-9 s,
and the minus time's slope, by least squares over a window centred on
evenly spaced receivers, gives V2 to 1e-9 relative, since a quadratic
leaves the slope of a centred window at its middle.
M2, the pairing and the medians: the same line with 0.5 ms of noise, a
tenth of the picks stray, the rows shuffled and the positions jittered
within tol=, against a numpy statement of the same rules to 1e-12.
M3, model=: the stderr line against numpy for a model on its own grid.
M4, a float table of n1 = 4 gives a float output.
M5, every refusal by its line, before the output exists.

    tests/test_plusminus.py --build build --core <core checkout>
'''
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import Harness                                     # noqa: E402

SPEC = '(docs/specs/refraction-statics-v1.md sect. 4)'
X    = 10.0 * np.arange(61)
SRC  = X[::4]
S0, K = 1 / 2000.0, 1e-7       # [s/m], [s/m^2] the slowness S0 + K x


def delay(x):
    return 0.010 + 0.005 * np.sin(x / 100.0)


def integral(a, b):
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    return S0 * (hi - lo) + 0.5 * K * (hi ** 2 - lo ** 2)


def line_picks(far=30.0):
    S, R = np.meshgrid(SRC, X, indexing='ij')
    keep = np.abs(R - S) >= far
    S, R = S[keep], R[keep]
    return np.stack([S, R, np.abs(R - S), delay(S) + delay(R) + integral(S, R)], axis=1)


def reference(rows, tol=1.0, nwin=5):
    '''the spec's rules in numpy: (x, delay, v2, n) per receiver station.'''
    ok   = np.isfinite(rows).all(1) & (rows[:, -1] > 0)
    rows = rows[ok]
    allp = np.sort(np.concatenate([rows[:, 0], rows[:, 1]]))
    pos  = []
    for p in allp:
        if not pos or p - pos[-1] > tol:
            pos.append(p)
    pos  = np.array(pos)
    sid  = lambda v: np.searchsorted(pos, v, side='right') - 1
    s, r, t = sid(rows[:, 0]), sid(rows[:, 1]), rows[:, -1]
    tt = {}
    for a, b, v in zip(s, r, t):
        tt.setdefault((a, b), []).append(v)
    tm = {k: np.mean(v) for k, v in tt.items()}
    srcs = sorted(set(s))
    got = {}
    for i in srcs:
        for j in srcs:
            if j <= i:
                continue
            rec = [tm[k] for k in ((i, j), (j, i)) if k in tm]
            if not rec:
                continue
            tr = rec[0] if len(rec) == 1 else 0.5 * (rec[0] + rec[1])
            gs = [g for g in range(i + 1, j) if (i, g) in tm and (j, g) in tm]
            plus  = np.array([tm[(i, g)] + tm[(j, g)] - tr for g in gs])
            minus = np.array([tm[(i, g)] - tm[(j, g)] for g in gs])
            for q, g in enumerate(gs):
                h = min(nwin // 2, q, len(gs) - 1 - q)
                v = 0.0
                if 2 * h + 1 >= 3:
                    xw = pos[gs[q - h:q + h + 1]]
                    mw = minus[q - h:q + h + 1]
                    xc = xw - xw.mean()
                    m  = np.sum(xc * mw) / np.sum(xc * xc)
                    v  = 2 / m if m > 0 else 0.0
                got.setdefault(g, []).append((0.5 * plus[q], v))
    out = []
    for g in sorted(got):
        d = np.array([c[0] for c in got[g]])
        v = np.array([c[1] for c in got[g] if c[1] > 0])
        out.append((pos[g], np.median(d), np.median(v) if v.size else 0.0, len(d)))
    return np.array(out)


def close(got, want):
    v = want[:, 2] > 0
    return (np.array_equal(got[:, [0, 3]], want[:, [0, 3]])
            and np.max(np.abs(got[:, 1] - want[:, 1])) < 1e-12
            and np.array_equal(got[:, 2] > 0, v)
            and np.max(np.abs(got[v, 2] / want[v, 2] - 1), initial=0) < 1e-12)


def run_table(h, rows, args=()):
    p = h.write(f'tab{h.n}.rsf', rows)
    o = h.out()
    r = h.run(list(args) + [p, o])
    if r.returncode != 0:
        return None, r, o
    return np.asarray(h.read(o).array, 'f8').reshape(-1, 4), r, o


def m1_exact(h):
    got, p, o = run_table(h, line_picks())
    h.check('M1 runs', got is not None, p.stderr.decode())
    if got is None:
        return
    x = got[:, 0]
    h.check('M1 the receivers between shot pairs', np.all(np.isin(x, X)) and got.shape[0] > 40,
            str(got.shape))
    err = np.max(np.abs(got[:, 1] - delay(x)))
    h.check('M1 every delay to 1e-9 s', err < 1e-9, f'{err:.3e}')
    hasv = got[:, 2] > 0
    rel  = np.max(np.abs(got[hasv, 2] * (S0 + K * x[hasv]) - 1))
    h.check('M1 V2 to 1e-9 relative where a pair has a window', hasv.sum() > 40 and rel < 1e-9,
            f'{hasv.sum()} {rel:.3e}')
    hd = h.header(o)
    h.check('M1 the columns named', 'plusminus_columns="x,delay,v2,n"' in hd, hd)
    h.check('M1 double in, double out', 'native_double' in hd, hd)


def m2_reference(h, rng):
    rows = line_picks()
    rows[:, 3] += rng.normal(0, 0.0005, len(rows))
    bad = rng.random(len(rows)) < 0.1
    rows[bad, 3] += rng.uniform(0.01, 0.03, bad.sum())
    rows[:, :2] += rng.uniform(-0.3, 0.3, (len(rows), 2))
    rows[5, 3] = 0.0
    rows = rows[rng.permutation(len(rows))]
    got, p, _ = run_table(h, rows, ['tol=1'])
    want = reference(rows)
    h.check('M2 the same rows as numpy', got is not None and got.shape == want.shape,
            f'{None if got is None else got.shape} {want.shape} {p.stderr.decode()}')
    if got is not None and got.shape == want.shape:
        h.check('M2 the pairing and the medians against numpy: x and the pairs exactly, the delays to '
                '1e-12 s, V2 to 1e-12 relative', close(got, want), f'{np.abs(got - want).max(0)}')
    got3, _, _ = run_table(h, rows, ['tol=1', 'nwin=3'])
    want3 = reference(rows, nwin=3)
    h.check('M2 nwin=3 against numpy', got3 is not None and got3.shape == want3.shape
            and close(got3, want3))


def m3_model(h):
    grid = 7.5 * np.arange(81) - 3.0
    mod  = np.stack([delay(grid) + 0.0004 * np.cos(grid / 37.0), 1 / (S0 + K * grid) * 1.01,
                     np.zeros_like(grid)], axis=1)
    mp = h.write('model.rsf', mod, axes=[(3, 1.0, 0.0), (grid.size, 7.5, -3.0)])
    got, p, _ = run_table(h, line_picks(), [f'model={mp}'])
    x  = got[:, 0]
    dm = np.interp(x, grid, mod[:, 0])
    vm = np.interp(x, grid, mod[:, 1])
    dd = got[:, 1] - dm
    hv = got[:, 2] > 0
    line = (f'plusminus: against model=: delays differ by {1e3 * np.sqrt(np.mean(dd ** 2)):.3f} ms '
            f'rms, {1e3 * np.max(np.abs(dd)):.3f} ms at most, over {len(x)} receivers; V2 by '
            f'{100 * np.sqrt(np.mean((got[hv, 2] / vm[hv] - 1) ** 2)):.2f} percent rms over {hv.sum()}')
    h.check('M3 the model= line against numpy', line in p.stderr.decode(), p.stderr.decode() + '\n' + line)


def m4_float(h):
    got, p, o = run_table(h, line_picks().astype('f4'))
    hd = h.header(o) if got is not None else ''
    h.check('M4 float in, float out', got is not None and 'native_float' in hd, p.stderr.decode())


def m5_refusals(h):
    def refused(name, args, rows, line):
        p0 = h.write(f'r{h.n}.rsf', rows)
        o  = h.out()
        p  = h.run(list(args) + [p0, o])
        err = p.stderr.decode()
        h.check(f'M5 {name}: refused by its line', p.returncode == 1 and line in err, err)
        h.check(f'M5 {name}: before the output exists', not h.exists(o))

    ok  = line_picks()
    par = f'plusminus: tol= is not below zero and nwin= is odd and 3 or more {SPEC}'
    for args in (['tol=-1'], ['nwin=4'], ['nwin=1']):
        refused(' '.join(args), args, ok, par)
    refused('n1 = 5', [], np.zeros((3, 5)),
            f'plusminus: the picks are n1 = 4 (xs, xr, distance, time) or 3 (xs, xr, time), '
            f'not n1 = 5 {SPEC}')
    m2 = h.write('m2.rsf', np.zeros((4, 2)))
    refused('model= of n1 = 2', [f'model={m2}'], ok,
            f'plusminus: model= is delaytime\'s output, n1 = 3 (delay, v2, depth), not n1 = 2 {SPEC}')
    one = ok[ok[:, 0] == 0.0]
    refused('one shot', [], one,
            f'plusminus: no pair of the 1 sources has a reciprocal time, a pick of each at the '
            f'other\'s position within tol= metres; the method needs shots at receivers {SPEC}')


def main():
    h   = Harness.from_argv('plusminus')
    rng = np.random.default_rng(1959)
    m1_exact(h)
    m2_reference(h, rng)
    m3_model(h)
    m4_float(h)
    m5_refusals(h)
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
