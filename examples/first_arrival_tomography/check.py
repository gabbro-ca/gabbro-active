#!/usr/bin/env python3
# the first_arrival_tomography example's claims, checked on the flow's outputs.
#
# Written by Aaron Girard, Center for Wave Phenomena,
# Colorado School of Mines, December 2026.
#
# Copyright 2026 The gabbro authors
#
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 The gabbro authors
# Provenance: implements sect. 13, ported from gabbro-active's fbtomo, PR #17, see docs/specs/first-arrival-tomography-v1.md
'''
the first_arrival_tomography example's claims, checked on the flow's outputs.

L1 to L10 of docs/specs/first-arrival-tomography-v1.md sect. 13, PR
#17's E1 to E10 with their values, held over the nodes each run's
mask keeps (not NaN in its maskout=): L1 to L7 the run from the
layered start, L8 and L9 the run from the default start, L10 the
layered run's nodes that agree= with the default run's full= keeps.
The note lines are measured and not claimed: the refractor's
velocity read from each start against the truth's, and what the two
starts agree on. Run after gb run, in the flow's directory; exits 1
when any claim fails.
'''
import sys
from pathlib import Path

import numpy as np

## the flow's parameters, read from its source: no byte code is
## written, so an edit to flow.py can never be shadowed by a stale one
sys.dont_write_bytecode = True
from flow import CFG, elevation, read_rows, refractor_depth, velocity   # noqa: E402

ERR_ALL  = 0.10    # L1: the median relative error of Vp, at most
ERR_OVER = 0.08    # L2, L8 and L10: the median relative error in the overburden, at most
REF_TOL  = 0.10    # L3: the refractor's median Vp within this of the truth's
SLOW_MAX = 0.85    # L4: the seen zone's median Vp over the refractor's, at most
HID_MAX  = 0.10    # L5: the share of the hidden zone kept, at most
RMS_MAX  = 1.5     # L6 and L9: the rms residual over the picks' noise, at most
OVER_MIN = 0.5     # L7: the share of the overburden kept between the outermost sources, at least

## the outputs read here; every one is made by gb run
FILES = ('vp-default.rsf', 'mask-default.rsf', 'res-default.rsf', 'vp-layered.rsf',
         'mask-layered.rsf', 'res-layered.rsf', 'vp-agreed.rsf', 'mask-agreed.rsf', 'delay.rsf')


def report(name, ok, detail):
    '''
    Print one claim's verdict.

    Args:
        name   (str) : what is claimed
        ok     (bool): whether it holds
        detail (str) : the numbers behind the verdict

    Returns:
        bool: ok.
    '''
    print(f'{"ok  " if ok else "FAIL"} {name}: {detail}')
    return bool(ok)


def read_grid(path):
    '''(values (nx, nz), the columns' x, the rows' depths below the
    top_elevation key, and that key) of a grid.'''
    import gabbro

    g      = gabbro.open(path)
    a1, a2 = g.axes[0], g.axes[1]
    v      = np.asarray(g.array, 'f8').reshape(a2.n, a1.n)
    return (v, a2.o + a2.d * np.arange(a2.n), a1.o + a1.d * np.arange(a1.n),
            float(g.header.get('top_elevation', 0.0)))


def med(a):
    '''the median of a, NaN when a is empty.'''
    return float(np.median(a)) if a.size else float('nan')


def rms_of(path):
    '''[s] the rms of a resout= table's residuals, its finite rows.'''
    r = read_rows(path, 1)[:, 0]
    r = r[np.isfinite(r)]
    return float(np.sqrt(np.mean(r ** 2))) if r.size else float('nan')


def main():
    c       = CFG
    missing = [f for f in FILES if not Path(f).exists()]
    if missing:
        print(f'FAIL the outputs: {", ".join(missing)} missing; run gb run first')
        return 1

    ## the truth on the inversion's nodes, and the regions of the claims
    vp, xn, zn, top = read_grid('vp-layered.rsf')
    X      = np.broadcast_to(xn[:, None], vp.shape)
    below  = zn[None, :] - (top - elevation(xn, c))[:, None]     # [m] depth below the surface
    truth  = velocity(X, np.clip(below, 0.0, None), c)
    h      = refractor_depth(X, c)
    sn, hd = c['seen'], c['hidden']
    st     = c['stations']
    seen   = (X >= sn['x0']) & (X < sn['x1']) & (below >= h) & (below < h + sn['h'])
    hidden = ((X >= hd['x0']) & (X < hd['x1']) & (below >= h + hd['top'])
              & (below < h + hd['bottom']))
    over   = (below > 0.0) & (below < h - 2.0)
    under  = ((below >= h + 1.0) & (below < h + 4.0)
              & ~((X >= sn['x0'] - 4.0) & (X < sn['x1'] + 4.0)))
    xs_lo  = st['x0src']
    xs_hi  = st['x0src'] + st['dsrc'] * (st['nsrc'] - 1)
    inside = over & (X >= xs_lo) & (X <= xs_hi)
    noise  = c['noise']['sd']
    v2     = c['refractor']['v']

    ## the layered run, over the nodes its mask keeps
    keep = np.isfinite(read_grid('mask-layered.rsf')[0])
    err  = np.abs(vp / truth - 1.0)
    ok   = []
    e    = med(err[keep])
    ok.append(report('L1 median error of Vp where kept', e <= ERR_ALL,
                     f'{100 * e:.1f}% over {keep.sum()} nodes (at most {100 * ERR_ALL:g}%)'))
    e    = med(err[keep & over])
    ok.append(report('L2 overburden', e <= ERR_OVER,
                     f'{100 * e:.1f}% over {(keep & over).sum()} nodes (at most '
                     f'{100 * ERR_OVER:g}%)'))
    v_ref = med(vp[keep & under])
    ok.append(report('L3 refractor velocity', abs(v_ref / v2 - 1.0) <= REF_TOL,
                     f'{v_ref:.0f} m/s on {(keep & under).sum()} nodes for {v2:.0f} (within '
                     f'{100 * REF_TOL:g}%)'))
    cells  = keep & seen
    v_slow = med(vp[cells])
    ok.append(report('L4 the slow zone first arrivals see',
                     cells.any() and v_slow <= SLOW_MAX * v_ref,
                     f'{v_slow:.0f} m/s on {cells.sum()} nodes, {100 * (1 - v_slow / v_ref):.0f}% '
                     f'below L3\'s (at least {100 * (1 - SLOW_MAX):g}%)'))
    share = float(keep[hidden].mean())
    ok.append(report('L5 the hidden zone is not reported', share <= HID_MAX,
                     f'{100 * share:.1f}% of {hidden.sum()} nodes kept (at most '
                     f'{100 * HID_MAX:g}%)'))
    rms = rms_of('res-layered.rsf')
    ok.append(report('L6 rms residual', rms <= RMS_MAX * noise,
                     f'{1e3 * rms:.3f} ms (at most {1e3 * RMS_MAX * noise:g} ms)'))
    share = float(keep[inside].mean())
    ok.append(report('L7 the overburden is covered', share >= OVER_MIN,
                     f'{100 * share:.0f}% of {inside.sum()} nodes kept between the outer '
                     f'sources (at least {100 * OVER_MIN:g}%)'))

    ## the run from the default start, over the nodes its mask keeps
    vd    = read_grid('vp-default.rsf')[0]
    dkeep = np.isfinite(read_grid('mask-default.rsf')[0])
    derr  = np.abs(vd / truth - 1.0)
    e     = med(derr[dkeep & over])
    ok.append(report('L8 overburden from the default start', e <= ERR_OVER,
                     f'{100 * e:.1f}% over {(dkeep & over).sum()} nodes (at most '
                     f'{100 * ERR_OVER:g}%)'))
    rms = rms_of('res-default.rsf')
    ok.append(report('L9 rms residual of the default start', rms <= RMS_MAX * noise,
                     f'{1e3 * rms:.3f} ms (at most {1e3 * RMS_MAX * noise:g} ms)'))

    ## the layered run's nodes the default run agrees with
    va     = read_grid('vp-agreed.rsf')[0]
    akeep  = np.isfinite(read_grid('mask-agreed.rsf')[0])
    aerr   = np.abs(va / truth - 1.0)[akeep & (below > 0.0)]
    subset = bool(np.all(keep[akeep])) and akeep.sum() < keep.sum()
    e      = med(aerr)
    ok.append(report('L10 where the two starts agree',
                     subset and e <= ERR_OVER and not akeep[hidden].any(),
                     f'{akeep.sum()} of the layered run\'s {keep.sum()} nodes'
                     f'{"" if subset else ", not a strict subset of them"}, median error '
                     f'{100 * e:.1f}% (at most {100 * ERR_OVER:g}%), {akeep[hidden].sum()} '
                     f'hidden-zone nodes (none)'))

    ## the notes: measured, not claimed
    dl = read_rows('delay.rsf', 3)
    print(f'note the layered start: delaytime\'s refractor {med(dl[:, 1]):.0f} m/s for {v2:.0f} '
          f'(its nodes {dl[:, 1].min():.0f} to {dl[:, 1].max():.0f}), {dl[:, 2].min():.2f} to '
          f'{dl[:, 2].max():.2f} m deep (the truth {refractor_depth(xn, c).min():.2f} to '
          f'{refractor_depth(xn, c).max():.2f} under the inversion\'s columns)')
    print(f'note the refractor read from each start: {v_ref:.0f} m/s from the layered start '
          f'(L3), {med(vd[dkeep & under]):.0f} m/s on {(dkeep & under).sum()} nodes from the '
          f'default start, for {v2:.0f}')
    print(f'note the default start: {100 * float(dkeep[hidden].mean()):.1f}% of the hidden '
          f'zone kept, {dkeep.sum()} nodes kept in all')
    print(f'note where the two starts agree: 90th percentile of the error '
          f'{100 * np.percentile(aerr, 90) if aerr.size else float("nan"):.0f}%, '
          f'{(akeep & under).sum()} of {under.sum()} nodes under the refractor kept; '
          f'vp-agreed.rsf {"is" if np.array_equal(va, vp) else "is not"} vp-layered.rsf')
    return 0 if all(ok) else 1


if __name__ == '__main__':
    sys.exit(main())
