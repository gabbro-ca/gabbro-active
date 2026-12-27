#!/usr/bin/env python3
# the first_arrival_tomography example's claim, checked on the flow's outputs.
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
the first_arrival_tomography example's claim: the tolerances E1 to E10
of docs/specs/first-arrival-tomography-v1.md sect. 6, on the cells the
tool reports a velocity for. E1 to E7 are the section from the layered
start, E8 and E9 the gradient start's, E10 the cells the two agree on.
The note lines are measured and not claimed. Run after gb run, in the
flow's directory; exits 1 when any claim fails.
'''
import sys

import numpy as np

from gabbro.io import rsf

## the flow's parameters, read from its source: no byte code is
## written, so an edit to flow.py can never be shadowed by a stale one
sys.dont_write_bytecode = True
from flow import CFG, elevation, refractor_depth, velocity   # noqa: E402


def report(name, ok, detail):
    '''print one claim's verdict.

    Args:
        name   : what is claimed
        ok     : whether it holds
        detail : the numbers behind the verdict

    Returns:
        ok
    '''
    print(f'{"ok  " if ok else "FAIL"} {name}: {detail}')
    return ok


def section(path):
    '''a section's values (x, depth) and its open file.'''
    f = rsf.open(path)
    return np.array(f[:], dtype='f8'), f


def rms_of(path):
    '''[s] the rms residual of a pred= table.'''
    pred = np.array(rsf.open(path)[:], dtype='f8')
    return float(np.sqrt(np.mean(pred[:, 4] ** 2)))


def main():
    c = CFG
    vp, f = section('vp.rsf')
    z_ax, x_ax = f.axes[0], f.axes[1]
    depth = z_ax.o + z_ax.d * np.arange(z_ax.n)
    x = x_ax.o + x_ax.d * np.arange(x_ax.n)
    top = float(f.header['top_elevation'])
    below = depth[None, :] - (top - elevation(x))[:, None]
    X = np.broadcast_to(x[:, None], vp.shape)
    truth = velocity(X, np.clip(below, 0.0, None))
    h = refractor_depth(X)

    sup = vp > 0.0
    err = np.where(sup, np.abs(vp / truth - 1.0), np.nan)
    a_s, b_s, thick, _ = c['seen']
    a_h, b_h, t_h, t_b, _ = c['hidden']
    seen = (X >= a_s) & (X < b_s) & (below >= h) & (below < h + thick)
    hidden = (X >= a_h) & (X < b_h) & (below >= h + t_h) & (below < h + t_b)
    over = (below > 0.0) & (below < h - 2.0)
    under = (below >= h + 1.0) & (below < h + 4.0) & ~((X >= a_s - 4.0) & (X < b_s + 4.0))

    ok = []
    med = float(np.median(err[sup]))
    ok.append(report('E1 median error of Vp where supported', med <= 0.10, f'{100 * med:.1f}% (at most 10%)'))
    med = float(np.median(err[sup & over]))
    ok.append(report('E2 overburden', med <= 0.08, f'{100 * med:.1f}% (at most 8%)'))
    v_ref = float(np.median(vp[sup & under]))
    ok.append(report('E3 refractor velocity', abs(v_ref / c['v2'] - 1.0) <= 0.10,
                     f'{v_ref:.0f} m/s for {c["v2"]:.0f} (within 10%)'))
    cells = sup & seen
    v_slow = float(np.median(vp[cells])) if cells.any() else 0.0
    ok.append(report('E4 the slow zone first arrivals see', cells.sum() > 0 and v_slow <= 0.85 * v_ref,
                     f'{v_slow:.0f} m/s on {cells.sum()} cells, {100 * (1 - v_slow / v_ref):.0f}% below '
                     f'(at least 15%)'))
    share = float(sup[hidden].mean())
    ok.append(report('E5 the hidden zone is not reported', share <= 0.10,
                     f'{100 * share:.1f}% of {hidden.sum()} cells supported (at most 10%)'))
    rms = rms_of('pred.rsf')
    ok.append(report('E6 rms residual', rms <= 1.5 * c['noise'], f'{1e3 * rms:.2f} ms (at most 1.5 ms)'))
    xs_lo, xs_hi = c['x0src'], c['x0src'] + c['dsrc'] * (c['nsrc'] - 1)
    inside = over & (X >= xs_lo) & (X <= xs_hi)
    share = float(sup[inside].mean())
    ok.append(report('E7 the overburden is covered', share >= 0.5,
                     f'{100 * share:.0f}% supported between the outer sources (at least half)'))

    grad, _ = section('gradient.rsf')
    gsup = grad > 0.0
    gerr = np.where(gsup, np.abs(grad / truth - 1.0), np.nan)
    med = float(np.median(gerr[gsup & over]))
    ok.append(report('E8 overburden from the gradient start', med <= 0.08, f'{100 * med:.1f}% (at most 8%)'))
    rms = rms_of('gradient_pred.rsf')
    ok.append(report('E9 rms residual of the gradient start', rms <= 1.5 * c['noise'],
                     f'{1e3 * rms:.2f} ms (at most 1.5 ms)'))
    print(f'note gradient start: refractor {np.median(grad[gsup & under]):.0f} m/s for {c["v2"]:.0f}, '
          f'{100 * gsup[hidden].mean():.1f}% of the hidden zone supported')

    agreed, _ = section('agreed.rsf')
    asup = agreed > 0.0
    aerr = np.abs(agreed / truth - 1.0)[asup & (below > 0.0)]
    subset = bool(np.all(sup[asup])) and asup.sum() < sup.sum()
    med = float(np.median(aerr))
    ok.append(report('E10 where the two starts agree', subset and med <= 0.08 and not asup[hidden].any(),
                     f'{asup.sum()} of {sup.sum()} cells, median error {100 * med:.1f}% (at most 8%), '
                     f'{asup[hidden].sum()} hidden-zone cells'))
    print(f'note where the two starts agree: 90th percentile of the error {100 * np.percentile(aerr, 90):.0f}%, '
          f'{(asup & under).sum()} of {under.sum()} cells under the refractor kept')
    return 0 if all(ok) else 1


if __name__ == '__main__':
    sys.exit(main())
