# the refraction_statics example: a 2-D land line's refraction statics, from first breaks to the statics applied.
#
# Written by Aaron Girard, Center for Wave Phenomena,
# Colorado School of Mines, December 2026.
#
# Copyright 2026 The gabbro authors
#
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 The gabbro authors
# Provenance: original work.
# Algorithm:  the delay time of a layer over a faster half-space,
#             h sqrt(V2^2 - V1^2) / (V1 V2), and the static to a datum,
#             -(h / V1 + (E - h - Ed) / Vr), after Lawton (1989),
#             Geophysics 54:1289-1296, and Cox (1999), Static Corrections
#             for Seismic Reflection Surveys, SEG.
'''
a 2-D land line's refraction statics, from the first breaks to the
statics applied (the core's issue #520).

A line of stations over a weathered layer whose thickness, velocity
and surface elevation all vary along it, and a shot at every eighth
station of its middle half into a split spread that rolls along with
it, so every gather has the same offsets. Each trace carries the first arrival,
the direct wave inside the crossover and the head wave beyond it, and
a reflection from a flat reflector below the datum, through vertical
paths in the weathered layer: the surface-consistent model statics
correct. The flow makes the line, fills its geometry, picks the first
breaks near and far, joins them to the positions, takes V1 from the
direct wave, the delay times and V2 from the head wave, checks those
by the plus-minus method, computes the statics to a flat datum and
applies them; check.py holds the statics to the ones the line was
made with, and the reflection after them to its hyperbola from the
datum.

    gb plan --tree
    gb run
    python3 check.py
'''
import math

from gabbro import tools as T
from gabbro.flow import Task

## every number the example depends on; check.py reads them here
CFG = {
    'nsta'   : 240,                   # stations
    'dx'     : 5.0,                   # [m] station spacing
    'nhalf'  : 60,                    # receivers on each side of a shot
    'every'  : 8,                     # a shot at every this many stations
    'name0'  : 1001,                  # the first station's name
    'x0'     : 500000.0,              # [m] the line's start, easting
    'y0'     : 4400000.0,             # [m] the line's start, northing
    'az'     : 20.0,                  # [deg] the line's azimuth from east
    'nt'     : 550,                   # samples per trace
    'dt'     : 0.001,                 # [s] sample interval
    't0rec'  : -0.05,                 # [s] the first sample's time, before the shot
    'e0'     : 200.0,                 # [m] mean surface elevation
    'h0'     : 20.0,                  # [m] mean weathered thickness
    'v1a'    : 700.0,                 # [m/s] V1 at the line's start
    'v1b'    : 800.0,                 # [m/s] V1 at its end
    'v2'     : 2400.0,                # [m/s] the refractor's velocity
    'zref'   : 0.0,                   # [m] the reflector's elevation
    'datum'  : 150.0,                 # [m] the flat datum's elevation
    'f'      : 30.0,                  # [Hz] the wavelet's frequency
    'tau'    : 0.015,                 # [s] the wavelet's decay
    'arefl'  : 0.5,                   # the reflection's amplitude
    'noise'  : 0.02,                  # noise standard deviation
    'seed'   : 520,                   # the noise's seed
    'near'   : 36.0,                  # [m] the direct wave's last offset picked
    'far'    : 80.0,                  # [m] the head wave's first offset picked
    't0head' : 0.055,                 # [s] the head wave's guide intercept
    'pre'    : 0.02,                  # [s] the picking window before the guide
    'post'   : 0.03,                  # [s] and after it
}


def line():
    '''(s, the stations' positions along the line, the shots' indices
    into them, and each trace's receiver index, shots by offsets),
    numpy arrays. the shots are those whose spread is on the line.'''
    import numpy as np

    s    = CFG['dx'] * np.arange(CFG['nsta'])
    shot = np.arange(CFG['nhalf'], CFG['nsta'] - CFG['nhalf'], CFG['every'])
    rec  = shot[:, None] + np.arange(-CFG['nhalf'], CFG['nhalf'] + 1)[None, :]
    return s, shot, rec


def elevation(s):
    '''[m] the surface elevation at s.'''
    import numpy as np

    return CFG['e0'] + 12.0 * np.sin(2 * np.pi * s / 700.0) + 4.0 * np.sin(2 * np.pi * s / 170.0 + 1.0)


def thickness(s):
    '''[m] the weathered layer's thickness under s.'''
    import numpy as np

    return CFG['h0'] + 5.0 * np.sin(2 * np.pi * s / 450.0 + 0.7)


def v1_at(s):
    '''[m/s] the weathered layer's velocity at s, linear along the line.'''
    s_end = CFG['dx'] * (CFG['nsta'] - 1)
    return CFG['v1a'] + (CFG['v1b'] - CFG['v1a']) * s / s_end


def delay(s):
    '''[s] the delay time under s: h sqrt(V2^2 - V1^2) / (V1 V2).'''
    import numpy as np

    v1, v2 = v1_at(s), CFG['v2']
    return thickness(s) * np.sqrt(v2 ** 2 - v1 ** 2) / (v1 * v2)


def static(s):
    '''[s] the true static of a station at s to the datum, Vr = V2:
    -(h / V1 + (E - h - Ed) / Vr).'''
    h = thickness(s)
    return -(h / v1_at(s) + (elevation(s) - h - CFG['datum']) / CFG['v2'])


def direct_time(a, b):
    '''[s] the direct wave from a to b through V1 linear in s: the
    integral of 1 / V1.'''
    import numpy as np

    s_end = CFG['dx'] * (CFG['nsta'] - 1)
    k     = (CFG['v1b'] - CFG['v1a']) / s_end
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    return np.log(v1_at(hi) / v1_at(lo)) / k


def arrivals():
    '''(first arrival, reflection) times, shots by receivers.'''
    import numpy as np

    s, shot, rec = line()
    S, R    = np.broadcast_to(s[shot][:, None], rec.shape), s[rec]
    head    = delay(S) + delay(R) + np.abs(R - S) / CFG['v2']
    first   = np.minimum(direct_time(S, R), head)
    vert    = lambda x: (thickness(x) / v1_at(x)
                         + (elevation(x) - thickness(x) - CFG['datum']) / CFG['v2'])
    refl    = vert(S) + vert(R) + np.hypot(R - S, 2 * (CFG['datum'] - CFG['zref'])) / CFG['v2']
    return first, refl


def wavelet(t):
    '''the causal wavelet at times t after its onset, 0 before.'''
    import numpy as np

    tt = np.maximum(t, 0.0)
    return np.where(t >= 0, np.sin(2 * np.pi * CFG['f'] * tt) * np.exp(-tt / CFG['tau']), 0.0)


def coords(s):
    '''(x, y) of the positions s along the line.'''
    import numpy as np

    az = math.radians(CFG['az'])
    return CFG['x0'] + s * np.cos(az), CFG['y0'] + s * np.sin(az)


def make_tables(inputs, output, params):
    '''the receivers' and the shots' CSV tables: name, x, y, z. the
    shots sit at receivers and take their names.'''
    s, shot, _ = line()
    x, y    = coords(s)
    z       = elevation(s)
    rows    = range(len(s)) if params['which'] == 'stations' else shot
    with open(output, 'w') as fh:
        fh.write('name,x,y,z\n')
        for k in rows:
            fh.write(f'{CFG["name0"] + k},{x[k]:.3f},{y[k]:.3f},{z[k]:.3f}\n')


def make_header(inputs, output, params):
    '''the trace header table a SEG-Y read would give, before the
    geometry is filled: a row per key, a column per trace, shot by
    shot, each shot's name in ep and each receiver's in tracf.'''
    import numpy as np
    from gabbro.io import rsf

    _, shot, rec = line()
    keys    = ['tracl', 'ep', 'tracf', 'offset', 'gelev', 'selev', 'sdepth', 'scalel',
               'scalco', 'sx', 'sy', 'gx', 'gy', 'counit']
    ns, nr  = rec.shape
    tab     = np.zeros((ns * nr, len(keys)), '=i4')
    tab[:, 0] = np.arange(ns * nr) + 1
    tab[:, 1] = np.repeat(CFG['name0'] + shot, nr)
    tab[:, 2] = CFG['name0'] + rec.ravel()
    with rsf.create(output, [(len(keys), 1.0, 0.0), (ns * nr, 1.0, 0.0)], dtype='int32', pack=True,
                    keys={f'key{k + 1}': v for k, v in enumerate(keys)}) as w:
        w[:] = tab


def make_gathers(inputs, output, params):
    '''the shot gathers: time, receiver, shot. the first arrival and
    the reflection as the causal wavelet at their times, the first
    falling off as one over the root of the distance, and seeded
    noise.'''
    import numpy as np
    from gabbro.io import rsf

    s, shot, rec = line()
    first, refl = arrivals()
    t   = CFG['t0rec'] + CFG['dt'] * np.arange(CFG['nt'])
    amp = 1.0 / np.sqrt(1.0 + np.abs(s[rec] - s[shot][:, None]) / 100.0)
    rng = np.random.default_rng(CFG['seed'])
    g   = (amp[..., None] * wavelet(t - first[..., None])
           + CFG['arefl'] * wavelet(t - refl[..., None])
           + CFG['noise'] * rng.standard_normal(first.shape + (CFG['nt'],)))
    with rsf.create(output, [(CFG['nt'], CFG['dt'], CFG['t0rec'], 'Time', 's'),
                             (rec.shape[1], CFG['dx'], -CFG['nhalf'] * CFG['dx'], 'Offset', 'm'),
                             (len(shot), 1.0, 0.0, 'Shot', None)], dtype='float32', pack=True) as w:
        w[:] = g.astype('f4')


def build(f):
    '''the line, its geometry, the picks, the near surface, the
    statics and their application.

    Args:
        f : the flow

    Returns:
        None
    '''
    c = CFG
    for which in ('stations', 'shots'):
        f.add(Task(name=f'{which}-csv', tool='py', inputs=[], output=f'{which}.csv',
                   action=make_tables, params={'which': which}))
    f.add(Task(name='header', tool='py', inputs=[], output='hdr0.rsf',
               action=make_header, params={}))
    gathers = f.add(Task(name='gathers', tool='py', inputs=[], output='gathers.rsf',
                         action=make_gathers, params={}))

    ## the geometry: each station's position s along the fitted line
    ## and elevation, the shots' too, and the header table filled
    ## geometry and delaytime are python-backed and write named files,
    ## so each is a plain task rather than a stage of a pipe
    st = f.add(Task(name='stations', tool='geometry', inputs=['stations.csv', 'shots.csv', 'hdr0.rsf'],
                    output='stations.rsf',
                    params=dict(src='shots.csv', skey='ep', rkey='tracf', hdr='hdr0.rsf',
                                hdrout='hdr.rsf', srcout='shots.rsf')))
    ## the offsets of one gather, the same in every gather of the
    ## roll-along spread; each shot's position along the line; each
    ## trace's receiver's, from its coordinates on the fitted line
    ## (geometry's line_x0 to line_uy: the first station and the
    ## azimuth, the stations lying on the line), the scalar -100
    nr  = 2 * c['nhalf'] + 1
    az  = math.radians(c['az'])
    off = f.run('offsets.rsf', inputs=['hdr.rsf'], pipeline=[
        T.headermath(expr='offset'), T.window(n2=nr)])
    xs  = f.run('xs.rsf', inputs=['shots.rsf'], pipeline=[T.window(f1=3, n1=1)])
    xr  = f.run('xr.rsf', inputs=['hdr.rsf'], pipeline=[
        T.headermath(expr=f"(gx/100-{c['x0']})*{math.cos(az)!r}+(gy/100-{c['y0']})*{math.sin(az)!r}")])

    ## the first breaks, the direct wave near and the head wave far,
    ## each joined to the positions as a table of picks
    fbn = f.run('fb_near.rsf', inputs=[gathers.output, off], pipeline=[
        T.fbpick(v=c['v1a'], t0=0, x=off.output, xmin=c['dx'] - 1, xmax=c['near'],
                 pre=c['pre'], post=c['post'])])
    fbf = f.run('fb_far.rsf', inputs=[gathers.output, off], pipeline=[
        T.fbpick(v=c['v2'], t0=c['t0head'], x=off.output, xmin=c['far'],
                 pre=c['pre'], post=c['post'])])
    near = f.run('near.rsf', inputs=[fbn, xs, xr], pipeline=[
        ('picktable', dict(xs=xs.output, xr=xr.output, dmax=c['near']))])
    far  = f.run('far.rsf', inputs=[fbf, xs, xr], pipeline=[
        ('picktable', dict(xs=xs.output, xr=xr.output, dmin=c['far']))])

    ## the near surface: V1 from the direct wave, the delay times and V2
    ## from the head wave, and the plus-minus check of those
    v1  = f.run('v1.rsf', inputs=[near], pipeline=[('directvel', dict(nmed=5))])
    s_end = c['dx'] * (c['nsta'] - 1)
    mod = f.add(Task(name='model', tool='delaytime', inputs=[far.output], output='model.rsf',
                     params=dict(v0=c['v2'], ddel=10, dslo=50, x0=0, x1=s_end)))
    pm  = f.run('pm.rsf', inputs=[far, mod], pipeline=[('plusminus', dict(model=mod.output))])

    ## the statics to the flat datum, and the gathers shifted by them
    sh  = f.run('shifts.rsf', inputs=['hdr.rsf', st, mod, v1], pipeline=[
        ('statics', dict(line=st.output, model=mod.output, direct=v1.output,
                         vr=c['v2'], datum=c['datum'], partout='parts.rsf'))])
    out = f.run('corrected.rsf', inputs=[gathers.output, sh], pipeline=[T.timeshift(shifts=sh.output)])
    f.result('statics', [sh, out, pm])
