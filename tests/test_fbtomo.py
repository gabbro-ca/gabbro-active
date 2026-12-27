#!/usr/bin/env python3
# fbtomo's tests: the forward against closed forms, the inversion on a homogeneous model, support, and refusals.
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
fbtomo's tests: the reference cases F1 to F4, I1 and I2, the
agree= and refractor= cases and the refusals R of
docs/specs/first-arrival-tomography-v1.md sect. 5.

    tests/test_fbtomo.py --build build --core <core checkout>
'''
import sys

import numpy as np

from harness import Harness


def picks(h, name, xs, xr, t):
    '''the pick table, n1 = 4: xs, xr, the distance, the time.'''
    tab = np.column_stack([xs, xr, np.abs(xr - xs), t]).astype('float64')
    return h.write(name, tab)


def line(ns, nr, length):
    '''every source to every receiver of another position.'''
    xs, xr = np.meshgrid(np.linspace(0.0, length, ns), np.linspace(0.0, length, nr), indexing='ij')
    keep = np.abs(xr - xs) > 1e-9
    return xs[keep], xr[keep]


def predict(h, name, xs, xr, model, dx, zmax, topo=None):
    '''the times of a model on cells dx square, by niter=0; model(z) is
    the velocity at depth z below the grid's top.'''
    nz = int(round(zmax / dx))
    nx = int(np.ceil((max(xs.max(), xr.max()) - min(xs.min(), xr.min())) / dx - 1e-9))
    z = (np.arange(nz) + 0.5) * dx
    v = np.repeat(model(z)[None, :], nx, axis=0).astype('float32')
    h.write(f'{name}_m.rsf', v, [(nz, dx, 0.5 * dx), (nx, dx, min(xs.min(), xr.min()) + 0.5 * dx)])
    picks(h, f'{name}_p.rsf', xs, xr, np.ones_like(xs))
    args = ['niter=0', f'start={name}_m.rsf', f'dx={dx}', f'zmax={zmax}', f'pred={name}_t.rsf',
            f'{name}_p.rsf', f'{name}_v.rsf']
    if topo:
        args.insert(0, f'topo={topo}')
    r = h.run(args)
    h.check(f'{name} runs', r.returncode == 0, r.stderr.decode())
    return np.array(h.read(f'{name}_t.rsf')[:])[:, 3]


def main():
    h = Harness.from_argv('fbtomo')

    # F1: homogeneous, never early and at most 0.5% late
    xs, xr = line(5, 41, 40.0)
    t = predict(h, 'f1', xs, xr, lambda z: np.full_like(z, 1000.0), 1.0, 12.0)
    q = t / (np.abs(xr - xs) / 1000.0) - 1.0
    h.check('F1 never early', q.min() > -1e-9, f'{q.min():.2e}')
    h.check('F1 at most 0.5% late', q.max() <= 0.005, f'{q.max():.2e}')

    # F2: a linear gradient, the circular ray's time
    v0, k = 500.0, 25.0
    t = predict(h, 'f2', xs, xr, lambda z: v0 + k * z, 0.5, 16.0)
    d = np.abs(xr - xs)
    far = d >= 5.0
    ref = (2.0 / k) * np.arcsinh(k * d / (2.0 * v0))
    q = t[far] / ref[far] - 1.0
    h.check('F2 within 1%', np.abs(q).max() <= 0.01, f'{q.min():.2e} {q.max():.2e}')

    # F3: two layers, the direct or the head wave
    v1, v2, depth = 600.0, 2400.0, 8.0
    t = predict(h, 'f3', xs, xr, lambda z: np.where(z < depth, v1, v2), 0.5, 14.0)
    ic = np.arcsin(v1 / v2)
    ref = np.minimum(d / v1, d / v2 + 2.0 * depth * np.cos(ic) / v1)
    q = t[far] / ref[far] - 1.0
    h.check('F3 within 1%', np.abs(q).max() <= 0.01, f'{q.min():.2e} {q.max():.2e}')

    # F4: a valley, the path follows the surface
    h.write('valley.rsf', np.array([[0.0, 6.0], [20.0, 0.0], [40.0, 6.0]]))
    t = predict(h, 'f4', np.array([0.0]), np.array([40.0]), lambda z: np.full_like(z, 1000.0), 0.25, 9.0,
                topo='valley.rsf')
    ref = 2.0 * np.hypot(20.0, 6.0) / 1000.0
    h.check('F4 within 1% of the surface length', abs(t[0] / ref - 1.0) <= 0.01, f'{t[0]:.6f} for {ref:.6f}')

    # I1 and I2: exact times of 800 m/s
    xs, xr = line(5, 21, 40.0)
    picks(h, 'i.rsf', xs, xr, np.abs(xr - xs) / 800.0)
    r = h.run(['dx=1', 'zmax=16', 'full=full.rsf', 'cover=cover.rsf', 'spread=spread.rsf', 'i.rsf', 'vp.rsf'])
    h.check('I1 runs', r.returncode == 0, r.stderr.decode())
    if r.returncode == 0:
        vp, full, hits, spread = (np.array(h.read(n)[:]) for n in ('vp.rsf', 'full.rsf', 'cover.rsf', 'spread.rsf'))
        sup = vp > 0.0
        # straight rays in a homogeneous ground run along the surface: the
        # top row is what they sample, and what is supported
        h.check('I1 the top row is supported', sup[:, 0].all(), f'{sup[:, 0].sum()} of {sup.shape[0]}')
        h.check('I1 within 2%', sup.any() and np.abs(vp[sup] / 800.0 - 1.0).max() <= 0.02,
                f'{vp[sup].min() if sup.any() else 0} {vp.max()}')
        h.check('I2 no support without 3 rays', (hits[sup] >= 3).all(), f'{hits[sup].min() if sup.any() else 0}')
        h.check('I2 no support above the spread', (spread[sup] <= 0.1 + 1e-6).all(), '')
        h.check('I2 the deepest cells are 0', (vp[:, -1] == 0.0).all(), f'{vp[:, -1].max()}')
        h.check('I2 full= holds every cell', (full > 0.0).all(), f'{full.min()}')

    # agree=: the run's own full= blanks nothing, a section far from it
    # blanks everything, another grid is refused
    base = ['dx=1', 'zmax=16', 'i.rsf']
    if h.exists('full.rsf'):
        r = h.run(base + ['agree=full.rsf', 'ag.rsf'])
        same = r.returncode == 0 and np.array_equal(np.array(h.read('ag.rsf')[:]), np.array(h.read('vp.rsf')[:]))
        h.check('agree= with its own full= blanks nothing', same, r.stderr.decode())
        far = np.array(h.read('full.rsf')[:], dtype='float32') * 2.0
        h.write('far.rsf', far, [(16, 1.0, 0.5), (far.shape[0], 1.0, 0.5)])
        r = h.run(base + ['agree=far.rsf', 'ag2.rsf'])
        h.check('agree= far from it blanks all', r.returncode == 0 and (np.array(h.read('ag2.rsf')[:]) == 0).all(),
                r.stderr.decode())
        r = h.run(['dx=2', 'zmax=16', 'i.rsf', 'agree=full.rsf', 'ag3.rsf'])
        h.check('agree= of another grid is refused', r.returncode != 0 and "this run's grid" in r.stderr.decode(),
                r.stderr.decode())

    # refractor=: a node delaytime gave no depth is filled from its
    # neighbours; a model with none usable is refused
    model = np.array([[0.01, 2400.0, 4.0], [0.0, 1.0, 0.0], [0.01, 2400.0, 6.0]], 'float32')
    h.write('some.rsf', model, [(3, 1.0, 0.0), (3, 20.0, 0.0)])
    r = h.run(base + ['refractor=some.rsf', 'v1=800', 'niter=0', 'startout=st.rsf', 'st_v.rsf'])
    h.check('a refractor node without depth is filled',
            r.returncode == 0 and '1 of 3 refractor= nodes' in r.stderr.decode(), r.stderr.decode())
    if r.returncode == 0:
        st = np.array(h.read('st.rsf')[:])
        # the middle of the line: the refractor's top at 5 m
        h.check('filled depth is the neighbours\' mean',
                np.allclose(st[20, :4], 800.0) and np.allclose(st[20, 6:], 2400.0), f'{st[20]}')
    model[:, 2] = 0.0
    h.write('none.rsf', model, [(3, 1.0, 0.0), (3, 20.0, 0.0)])
    r = h.run(base + ['refractor=none.rsf', 'v1=800', 'none_v.rsf'])
    h.check('a refractor with no usable node is refused',
            r.returncode != 0 and 'no node with a depth' in r.stderr.decode(), r.stderr.decode())

    # niter and the output's header
    h.check('top_elevation is stated', 'top_elevation' in h.header('vp.rsf'), '')

    # R: refusals, one line, nothing written
    h.write('bad.rsf', np.ones((4, 5), 'float32'))
    h.write('zero.rsf', np.zeros((4, 4), 'float32'))
    for name, args, word in (
            ('n1', ['bad.rsf'], 'n1 = 4'),
            ('no pick', ['zero.rsf'], 'no usable pick'),
            ('dx', ['dx=-1', 'i.rsf'], 'above zero'),
            ('v1', ['refractor=i.rsf', 'i.rsf'], 'needs v1='),
            ('topo', ['topo=bad.rsf', 'i.rsf'], 'topo= is a table')):
        out = f'r_{name.replace(" ", "_")}.rsf'
        r = h.run(args + [out])
        err = r.stderr.decode()
        h.check(f'R {name}', r.returncode != 0 and word in err and len(err.strip().splitlines()) == 1, err)
        h.check(f'R {name} writes nothing', not h.exists(out), out)

    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
