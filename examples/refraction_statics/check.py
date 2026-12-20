#!/usr/bin/env python3
# the refraction_statics example's claim, checked on the flow's outputs.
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
the refraction_statics example's claim, checked on the flow's outputs.

The statics the chain computes are the ones the line was made with:
each shot's V1 within V1_TOL of the truth; the sources' statics, and
the receivers' between the outermost shots (where each receiver has
shots on both sides, which the delay-time method needs), within
RMS_TOL rms and MAX_TOL at most of the true ones; the plus-minus
delays within PM_TOL rms of delaytime's; and after timeshift applies
them, the reflection lies on its hyperbola from the datum within the
same tolerances, its time off the hyperbola being the statics' error
to APPLY_TOL, where without the statics it is tens of milliseconds
off. Run after gb run, in the flow's directory; exits 1 when any claim
fails.
'''
import sys

import numpy as np

import gabbro

## the flow's parameters, read from its source: no byte code is
## written, so an edit to flow.py can never be shadowed by a stale one
sys.dont_write_bytecode = True
from flow import CFG, line, static, v1_at, wavelet           # noqa: E402

V1_TOL    = 0.03      # relative error of V1 at each shot
RMS_TOL   = 1.5e-3    # [s] rms error of the statics, and of the reflection's time
MAX_TOL   = 3.5e-3    # [s] largest of either
PM_TOL    = 2.0e-3    # [s] rms difference of the plus-minus and the model's delays
APPLY_TOL = 0.5e-3    # [s] rms difference of the reflection's time and the statics' error
SEARCH    = 0.03      # [s] the reflection is sought this far either side of its time
COARSE    = 1e-3      # [s] the search's first step
FINE      = 5e-5      # [s] its second, within a coarse step of the first's best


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


def ms(v):
    return f'{1e3 * v:.2f} ms'


def reflection_lags(corrected, off):
    '''[s] each trace's reflection time less its time from the datum,
    by the peak of the correlation with the wavelet over a window,
    sought in coarse steps and then in fine ones about the best.'''
    c   = CFG
    t   = c['t0rec'] + c['dt'] * np.arange(c['nt'])
    te  = np.hypot(off, 2 * (c['datum'] - c['zref'])) / c['v2']
    lag = np.empty(off.shape)

    def best(trace, t0, taus):
        w = wavelet(t[None, :] - t0 - taus[:, None])
        return taus[int(np.argmax(w @ trace))]

    coarse = np.arange(-SEARCH, SEARCH + COARSE / 2, COARSE)
    for idx in np.ndindex(off.shape):
        d0       = best(corrected[idx], te[idx], coarse)
        lag[idx] = best(corrected[idx], te[idx], np.arange(d0 - COARSE, d0 + COARSE + FINE / 2, FINE))
    return lag


def main():
    c            = CFG
    ok           = True
    s, shot, rec = line()
    ns, nr       = rec.shape
    off          = s[rec] - s[shot][:, None]
    span         = (s[rec] >= s[shot].min()) & (s[rec] <= s[shot].max())

    v1 = np.asarray(gabbro.open('v1.rsf').array, 'f8').reshape(-1, 5)
    e  = np.abs(v1[:, 1] / v1_at(v1[:, 0]) - 1)
    ok &= report('V1 of every shot from the direct wave', v1.shape[0] == ns and e.max() <= V1_TOL,
                 f'{v1.shape[0]} of {ns} shots, largest error {100 * e.max():.2f} percent')

    parts = np.asarray(gabbro.open('parts.rsf').array, 'f8').reshape(ns, nr, 2)
    es    = parts[..., 0] - static(s[shot])[:, None]
    er    = parts[..., 1] - static(s[rec])
    rms   = np.sqrt(np.mean(es ** 2))
    ok &= report('the sources\' statics', rms <= RMS_TOL and np.abs(es).max() <= MAX_TOL,
                 f'rms {ms(rms)}, at most {ms(np.abs(es).max())}')
    rms = np.sqrt(np.mean(er[span] ** 2))
    ok &= report('the receivers\' statics between the outermost shots',
                 rms <= RMS_TOL and np.abs(er[span]).max() <= MAX_TOL,
                 f'rms {ms(rms)}, at most {ms(np.abs(er[span]).max())} '
                 f'(outside them, at most {ms(np.abs(er[~span]).max())})')

    model = gabbro.open('model.rsf')
    m     = np.asarray(model.array, 'f8').reshape(-1, 3)
    ax    = model.axes[1]
    pm    = np.asarray(gabbro.open('pm.rsf').array, 'f8').reshape(-1, 4)
    dd    = pm[:, 1] - np.interp(pm[:, 0], ax.o + ax.d * np.arange(ax.n), m[:, 0])
    rms   = np.sqrt(np.mean(dd ** 2))
    ok &= report('the plus-minus delays against delaytime\'s', rms <= PM_TOL,
                 f'{len(pm)} receivers, rms {ms(rms)}')

    shifts = np.asarray(gabbro.open('shifts.rsf').array, 'f8').reshape(ns, nr)
    err    = shifts - (static(s[shot])[:, None] + static(s[rec]))
    lag    = reflection_lags(np.asarray(gabbro.open('corrected.rsf').array, 'f8').reshape(ns, nr, c['nt']),
                             off)
    before = np.abs(static(s[shot])[:, None] + static(s[rec])).min()
    rms    = np.sqrt(np.mean(lag[span] ** 2))
    ok &= report('the reflection on its hyperbola from the datum after the statics',
                 rms <= RMS_TOL and np.abs(lag[span]).max() <= MAX_TOL,
                 f'rms {ms(rms)}, at most {ms(np.abs(lag[span]).max())}, where without them it is '
                 f'{ms(before)} off at the least')
    rms = np.sqrt(np.mean((lag - err) ** 2))
    ok &= report('timeshift moved each trace by its static', rms <= APPLY_TOL,
                 f'the reflection\'s time off the hyperbola less the statics\' error, rms {ms(rms)}')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
