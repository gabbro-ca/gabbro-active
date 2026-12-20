#!/usr/bin/env python3
# statics's tests: docs/specs/refraction-statics-v1.md sect. 5.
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
statics's tests, docs/specs/refraction-statics-v1.md sect. 5.

S1, the statics against the formula: a line at 30 degrees to the map's
axes, 51 receivers and 11 shots with elevations, every shot into every
receiver, the header table as geometry fills it (coordinates under
scalco=-10, elevations under scalel=-100, an sdepth row of zeros) and
the line's keys on a table of stations; a double model with the delay
and V2 varying along the line. Each trace's static and its two parts
against T = -(h / V1 + (E - h - Ed) / Vr) in numpy, from the same
integers, to 1e-9 s: the datum flat and floating, Vr given and not,
V1 by number and by directvel's table.
S2, V2 not above V1: no weathered layer there, counted on stderr.
S3, a float model gives float statics.
S4, every refusal by its line, before the output exists.

    tests/test_statics.py --build build --core <core checkout>
'''
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import Harness                                     # noqa: E402

SPEC  = '(docs/specs/refraction-statics-v1.md sect. 5)'
X0, Y0, AZ = 1000.0, 2000.0, np.radians(30.0)
UX, UY = np.cos(AZ), np.sin(AZ)
SR    = 10.0 * np.arange(51)                  # [m] the receivers along the line
SS    = SR[::5] + 3.0                         # [m] the shots, off the stations
KEYS  = ('tracf', 'sx', 'sy', 'gx', 'gy', 'selev', 'gelev', 'scalco', 'scalel', 'sdepth')


def elev(s):
    return 100.0 + 8.0 * np.sin(s / 80.0)


def header(sdepth=0, drop=None):
    '''(the table, traces by rows, int32) of every shot into every receiver.'''
    S, R = np.meshgrid(SS, SR, indexing='ij')
    S, R = S.ravel(), R.ravel()
    rows = {'tracf': np.arange(S.size) + 1,
            'sx': np.rint(10 * (X0 + S * UX - 0.7 * UY)), 'sy': np.rint(10 * (Y0 + S * UY + 0.7 * UX)),
            'gx': np.rint(10 * (X0 + R * UX)), 'gy': np.rint(10 * (Y0 + R * UY)),
            'selev': np.rint(100 * elev(S)), 'gelev': np.rint(100 * elev(R)),
            'scalco': np.full(S.size, -10), 'scalel': np.full(S.size, -100),
            'sdepth': np.full(S.size, sdepth)}
    keys = [k for k in KEYS if k != drop]
    return np.stack([rows[k] for k in keys], axis=1).astype('i4'), keys


def write_header(h, name, tab, keys):
    return h.write(name, tab, keys={f'key{i + 1}': k for i, k in enumerate(keys)})


GRID = -5.0 + 5.0 * np.arange(103)


def model(v2lo=None):
    d  = 0.008 + 0.003 * np.cos(GRID / 60.0)
    v2 = 1800.0 + 200.0 * np.sin(GRID / 150.0)
    if v2lo is not None:
        v2 = np.where(GRID < 100.0, v2lo, v2)
    return np.stack([d, v2, np.zeros_like(d)], axis=1)


def reference(tab, keys, mod, v1, vr, datum=None, flen=None, direct=None):
    col = {k: tab[:, i].astype('f8') for i, k in enumerate(keys)}
    co, ce = col['scalco'], col['scalel']
    sc = lambda v, s: np.where(s < 0, v / -s, np.where(s > 0, v * s, v))
    ss = (sc(col['sx'], co) - X0) * UX + (sc(col['sy'], co) - Y0) * UY
    sr = (sc(col['gx'], co) - X0) * UX + (sc(col['gy'], co) - Y0) * UY
    es, er = sc(col['selev'], ce), sc(col['gelev'], ce)
    if datum is None:
        us, ui = np.unique(sr, return_index=True)
        ue = er[ui]
        fl = np.array([ue[np.abs(us - u) <= 0.5 * flen].mean() for u in us])
    parts = []
    for s, e in ((ss, es), (sr, er)):
        d  = np.interp(s, GRID, mod[:, 0])
        v2 = np.interp(s, GRID, mod[:, 1])
        w1 = v1 if direct is None else np.interp(s, direct[:, 0], direct[:, 1])
        h  = np.where(v2 > w1, d * w1 * v2 / np.sqrt(np.maximum(v2 ** 2 - w1 ** 2, 1e-300)), 0.0)
        ed = datum if datum is not None else np.interp(s, us, fl)
        wr = vr if vr is not None else v2
        parts.append(-(h / w1 + (e - h - ed) / wr))
    return np.stack(parts, axis=1)


def common(h):
    tab, keys = header()
    hp = write_header(h, 'hdr.rsf', tab, keys)
    lp = h.write('line.rsf', np.zeros((2, 6)),
                 keys={'line_x0': X0, 'line_y0': Y0, 'line_ux': UX, 'line_uy': UY})
    mp = h.write('model.rsf', model(), axes=[(3, 1.0, 0.0), (GRID.size, 5.0, -5.0)])
    return tab, keys, hp, lp, mp


def s1_formula(h):
    tab, keys, hp, lp, mp = common(h)
    v1s = 500.0 + 0.4 * (SS - 3.0)
    dt  = np.stack([SS, v1s, np.zeros_like(SS), np.full_like(SS, 9), np.zeros_like(SS)], axis=1)
    dp  = h.write('direct.rsf', dt)
    for tag, args, kw in (('flat, Vr given', ['v1=600', 'vr=2000', 'datum=90'], dict(v1=600.0, vr=2000.0, datum=90.0)),
                          ('flat, Vr the model\'s V2', ['v1=600', 'datum=90'], dict(v1=600.0, vr=None, datum=90.0)),
                          ('floating over 100 m', ['v1=600', 'vr=2000', 'fdatum=100'],
                           dict(v1=600.0, vr=2000.0, flen=100.0)),
                          ('V1 from directvel\'s table', [f'direct={dp}', 'vr=2000', 'datum=90'],
                           dict(v1=None, vr=2000.0, datum=90.0, direct=dt))):
        o, po = h.out(), f'parts{h.n}.rsf'
        p = h.run([f'line={lp}', f'model={mp}', f'partout={po}'] + args + [hp, o])
        if p.returncode != 0:
            h.check(f'S1 runs, {tag}', False, p.stderr.decode())
            continue
        want  = reference(tab, keys, model(), **kw)
        got   = np.asarray(h.read(o).array, 'f8').ravel()
        parts = np.asarray(h.read(po).array, 'f8').reshape(-1, 2)
        h.check(f'S1 each trace\'s static against the formula to 1e-9 s, {tag}',
                got.size == len(want) and np.max(np.abs(got - want.sum(1))) < 1e-9,
                f'{np.max(np.abs(got - want.sum(1))) if got.size == len(want) else got.size}')
        h.check(f'S1 the source and receiver parts to 1e-9 s, {tag}',
                parts.shape == want.shape and np.max(np.abs(parts - want)) < 1e-9)
        h.check(f'S1 double model, double statics, {tag}', 'native_double' in h.header(o))
        h.check(f'S1 the parts named, {tag}', 'statics_parts="source,receiver"' in h.header(po))


def s2_thin(h):
    tab, keys, hp, lp, _ = common(h)
    mp = h.write('model_lo.rsf', model(v2lo=550.0), axes=[(3, 1.0, 0.0), (GRID.size, 5.0, -5.0)])
    o  = h.out()
    p  = h.run([f'line={lp}', f'model={mp}', 'v1=600', 'vr=2000', 'datum=90', hp, o])
    want = reference(tab, keys, model(v2lo=550.0), 600.0, 2000.0, datum=90.0)
    got  = np.asarray(h.read(o).array, 'f8').ravel() if p.returncode == 0 else np.zeros(0)
    S, R = np.meshgrid(SS, SR, indexing='ij')
    ss   = np.concatenate([S.ravel(), R.ravel()])
    thin = int(np.sum(np.interp(ss, GRID, model(v2lo=550.0)[:, 1]) <= 600.0))
    h.check('S2 no weathered layer where V2 is not above V1, against numpy',
            got.size == len(want) and np.max(np.abs(got - want.sum(1))) < 1e-9, p.stderr.decode())
    h.check('S2 and counted', f'{thin} stations with V2 not above V1' in p.stderr.decode() and thin > 0,
            p.stderr.decode())


def s3_float(h):
    _, _, hp, lp, _ = common(h)
    mp = h.write('model_f.rsf', model().astype('f4'), axes=[(3, 1.0, 0.0), (GRID.size, 5.0, -5.0)])
    o  = h.out()
    p  = h.run([f'line={lp}', f'model={mp}', 'v1=600', 'datum=90', hp, o])
    h.check('S3 a float model gives float statics',
            p.returncode == 0 and 'native_float' in h.header(o), p.stderr.decode())


def s4_refusals(h):
    tab, keys, hp, lp, mp = common(h)

    def refused(name, args, line):
        o = h.out()
        p = h.run(list(args) + [o])
        err = p.stderr.decode()
        h.check(f'S4 {name}: refused by its line', p.returncode == 1 and line in err, err)
        h.check(f'S4 {name}: before the output exists', not h.exists(o))

    base = [f'line={lp}', f'model={mp}']
    refused('no line=', [f'model={mp}', 'v1=600', 'datum=90', hp],
            f'statics: line= and model= must be given: geometry\'s table of stations, whose '
            f'line_x0, line_y0, line_ux and line_uy set the positions along the line, and '
            f'delaytime\'s model {SPEC}')
    refused('neither v1= nor direct=', base + ['datum=90', hp],
            f'statics: give one of v1=, the weathered layer\'s velocity in m/s, and direct=, '
            f'directvel\'s table of it along the line {SPEC}')
    refused('both datum= and fdatum=', base + ['v1=600', 'datum=90', 'fdatum=50', hp],
            f'statics: give one of datum=, a flat datum\'s elevation in metres, and fdatum=, the '
            f'length in metres the receivers\' elevations are averaged over for a floating datum {SPEC}')
    refused('v1=0', base + ['v1=0', 'datum=90', hp], f'statics: v1=, vr= and fdatum= are above zero {SPEC}')
    bad = h.write('model2.rsf', np.zeros((5, 2)))
    refused('a model of n1 = 2', [f'line={lp}', f'model={bad}', 'v1=600', 'datum=90', hp],
            f'statics: model= is delaytime\'s output, n1 = 3 (delay, v2, depth), not n1 = 2 {SPEC}')
    nl = h.write('noline.rsf', np.zeros((2, 6)))
    refused('a line= without its keys', [f'line={nl}', f'model={mp}', 'v1=600', 'datum=90', hp],
            f'statics: line= carries no line_x0, line_y0, line_ux and line_uy; geometry writes them '
            f'on its table of stations {SPEC}')
    t2, k2 = header(drop='gelev')
    h2 = write_header(h, 'hdr_nog.rsf', t2, k2)
    refused('a header table without gelev', [f'line={lp}', f'model={mp}', 'v1=600', 'datum=90', h2],
            f'statics: the header table names no row gelev; one that geometry filled names sx, sy, gx, '
            f'gy, selev, gelev, scalco and scalel {SPEC}')
    t3, k3 = header(sdepth=150)
    h3 = write_header(h, 'hdr_deep.rsf', t3, k3)
    refused('a buried source', [f'line={lp}', f'model={mp}', 'v1=600', 'datum=90', h3],
            f'statics: trace 1 has its source below the surface (sdepth); a buried source\'s static '
            f'is not taken {SPEC}')
    d5 = h.write('direct4.rsf', np.ones((3, 4)))
    refused('a direct= of n1 = 4', base + [f'direct={d5}', 'datum=90', hp],
            f'statics: direct= is directvel\'s output, n1 = 5 (xs, v1, t0, n, rms), not n1 = 4 {SPEC}')


def main():
    h = Harness.from_argv('statics')
    s1_formula(h)
    s2_thin(h)
    s3_float(h)
    s4_refusals(h)
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
