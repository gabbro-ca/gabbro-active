# the first_arrival_tomography example: a layered start and agree= on a refractor with a hidden zone.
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
the first_arrival_tomography example: a layered start and agree= on a refractor with a hidden zone.

Sixty receivers 2 m apart and fifteen sources 8 m apart, on a surface
with a few metres of relief. Under it an overburden whose velocity
rises with depth, a refractor whose top undulates, a slow zone cut
into the refractor, which first arrivals see, and a slower zone wholly
beneath the refractor's top, which they cannot. The first breaks are
gbfbtime's through the truth on nodes a quarter of the inversion's
spacing, plus seeded noise. gbfbtomo inverts them three times: from
its default start, a gradient fitted to the picks; from a layered
start, delaytime's refractor from the head waves; and from the
layered start again with agree= the default run's full=, so that its
mask keeps only the nodes the two starts agree on. check.py holds the
kept nodes to the model (docs/specs/first-arrival-tomography-v1.md
sect. 13). The example is gabbro-active's fbtomo's (PR #17), ported
to these tools.

    gb plan --tree
    gb run
    python3 check.py
'''
import json
import os
from pathlib import Path

from gabbro.flow import Resources, Task

## every number the example depends on: config.json, or the file
## FLOW_CONFIG names; check.py reads them here
CONFIG = Path(__file__).resolve().parent / os.environ.get('FLOW_CONFIG', 'config.json')
with open(CONFIG) as _fh:
    CFG = json.load(_fh)


def receivers(c):
    '''[m] the receivers' x.'''
    import numpy as np

    s = c['stations']
    return s['drec'] * np.arange(s['nrec'])


def sources(c):
    '''[m] the sources' x.'''
    import numpy as np

    s = c['stations']
    return s['x0src'] + s['dsrc'] * np.arange(s['nsrc'])


def spread(c):
    '''(xs, xr) of every pick, each source into every receiver, the
    sources slow.'''
    import numpy as np

    xs, xr = np.meshgrid(sources(c), receivers(c), indexing='ij')
    return xs.ravel(), xr.ravel()


def elevation(x, c):
    '''[m] the surface's elevation at x: e0 and a sum of sines, each
    (amplitude [m], wavelength [m], phase [rad]).'''
    import numpy as np

    r = c['relief']
    x = np.asarray(x, 'f8')
    return r['e0'] + sum(a * np.sin(2 * np.pi * x / w + p) for a, w, p in r['waves'])


def refractor_depth(x, c):
    '''[m] the depth of the refractor's top below the surface at x.'''
    import numpy as np

    r = c['refractor']
    return r['h0'] + r['dh'] * np.sin(2 * np.pi * np.asarray(x, 'f8') / r['w'] + r['phase'])


def velocity(x, z, c):
    '''
    The truth's Vp at x and depth z below the surface.

    Args:
        x (array): [m] the distance along the line
        z (array): [m] the depth below the surface, 0 or more
        c (dict) : the configuration

    Returns:
        array: [m/s] Vp, broadcast over x and z.
    '''
    import numpy as np

    ob, r  = c['overburden'], c['refractor']
    sn, hd = c['seen'], c['hidden']
    x, z   = np.asarray(x, 'f8'), np.asarray(z, 'f8')
    h      = refractor_depth(x, c)
    v      = np.where(z < h, ob['v0'] + ob['grad'] * z, r['v'])
    v      = np.where((x >= sn['x0']) & (x < sn['x1']) & (z >= h) & (z < h + sn['h']),
                      sn['v'], v)
    v      = np.where((x >= hd['x0']) & (x < hd['x1']) & (z >= h + hd['top'])
                      & (z < h + hd['bottom']), hd['v'], v)
    return v


def fine_grid(c):
    '''
    The truth's nodes: every d along the line from pad before the
    first station to pad after the last, and from the highest surface
    of its columns to zmax below it.

    Args:
        c (dict): the configuration

    Returns:
        (xn, zn): [m] the columns' x and the rows' depths below
        elevation zero.
    '''
    import numpy as np

    t  = c['truth']
    d  = t['d']
    st = np.concatenate([sources(c), receivers(c)])
    nx = int(round((st.max() - st.min() + 2 * t['pad']) / d)) + 1
    xn = st.min() - t['pad'] + d * np.arange(nx)
    nz = int(round(t['zmax'] / d)) + 1
    return xn, -elevation(xn, c).max() + d * np.arange(nz)


def write_grid(output, v, xn, zn):
    '''a grid (nx, nz) as rsf, float: depth on axis 1, distance on axis 2.'''
    from gabbro.io import rsf

    with rsf.create(output, [(zn.size, zn[1] - zn[0], zn[0], 'Depth', 'm'),
                             (xn.size, xn[1] - xn[0], xn[0], 'Distance', 'm')],
                    dtype='float32', pack=True) as w:
        w[:] = v.astype('f4')


def write_table(output, rows):
    '''a table of rows (n, n1) as rsf, double.'''
    from gabbro.io import rsf

    with rsf.create(output, [(rows.shape[1], 1.0, 0.0), (rows.shape[0], 1.0, 0.0)],
                    dtype='float64', pack=True) as w:
        w[:] = rows


def read_rows(path, n1):
    '''every row of a table, (n, n1), double.'''
    import numpy as np
    import gabbro

    return np.asarray(gabbro.open(path).array, 'f8').reshape(-1, n1).copy()


def make_surface(inputs, output, params):
    '''the line's profile: rows of (x, elevation) at the truth's
    columns, so that the truth and the tools see one surface.'''
    import numpy as np

    xn, _ = fine_grid(params)
    write_table(output, np.stack([xn, elevation(xn, params)], axis=1))


def make_truth(inputs, output, params):
    '''the truth on its nodes, Vp in m/s, air 0 above the profile, so
    that each column's first ground node lies at or below it.'''
    import numpy as np

    xn, zn = fine_grid(params)
    below  = zn[None, :] + elevation(xn, params)[:, None]     # [m] depth below the surface
    v      = np.where(below >= 0.0, velocity(xn[:, None], np.maximum(below, 0.0), params), 0.0)
    write_grid(output, v, xn, zn)


def make_table(inputs, output, params):
    '''the pick table before its times: rows of (xs, xr, the distance, 0).'''
    import numpy as np

    xs, xr = spread(params)
    write_table(output, np.stack([xs, xr, np.abs(xr - xs), 0 * xs], axis=1))


def add_noise(inputs, output, params):
    '''the picks: gbfbtime's times plus seeded normal noise, each at
    least 0.1 ms, as PR #17's picks were.'''
    import numpy as np

    nz         = params['noise']
    rows       = read_rows(inputs[0], 4)
    rng        = np.random.default_rng(nz['seed'])
    rows[:, 3] = np.maximum(rows[:, 3] + nz['sd'] * rng.standard_normal(rows.shape[0]), 1e-4)
    write_table(output, rows)


def head_picks(inputs, output, params):
    '''the picks at offsets of xhead or more as delaytime reads them,
    rows of (xs, xr, the time).'''
    rows = read_rows(inputs[0], 4)
    write_table(output, rows[rows[:, 2] >= params['layered']['xhead']][:, [0, 1, 3]])


def build(f):
    '''the truth, the picks, delaytime's refractor and the three inversions.

    Args:
        f : the flow

    Returns:
        None
    '''
    c   = CFG
    iv  = c['invert']
    ly  = c['layered']
    cpu = Resources(cpus=iv['cpus'])

    def py(name, output, action, inputs=()):
        return f.add(Task(name=name, tool='py', inputs=list(inputs), output=output,
                          action=action, params=c))

    ## the truth on nodes a quarter of the inversion's spacing, the
    ## line's profile, and the table of picks
    py('surface', 'surface.rsf', make_surface)
    py('truth', 'truth.rsf', make_truth)
    py('table', 'table.rsf', make_table)

    ## the first breaks: gbfbtime's march through the truth under the
    ## profile, plus noise
    f.add(Task(name='times', tool='fbtime', inputs=['truth.rsf', 'table.rsf', 'surface.rsf'],
               output='times.rsf', params={'picks': 'table.rsf', 'surface': 'surface.rsf',
                                           'solver': 'march'}, resources=cpu))
    py('picks', 'picks.rsf', add_noise, inputs=['times.rsf'])

    ## the layered start: delaytime's delays and refractor velocity from
    ## the head waves, with v1= its depth
    py('head', 'head.rsf', head_picks, inputs=['picks.rsf'])
    f.add(Task(name='delay', tool='delaytime', inputs=['head.rsf'], output='delay.rsf',
               params=dict(v0=ly['v0'], v1=ly['v1'], ddel=ly['ddel'], dslo=ly['dslo'])))

    ## the three inversions, each a single run on one grid: from the
    ## default start, a gradient fitted to the picks; from the layered
    ## start, the weight the smoothest that fits the known noise
    ## (choose=chi); and the layered run again with agree= the default
    ## run's full=, which changes its mask alone
    base = dict(surface='surface.rsf', dx=iv['dx'], zmax=iv['zmax'], ncell=iv['ncell'],
                sigma=iv['sigma'])
    lay  = dict(base, refractor='delay.rsf', v1=ly['v1'], choose=iv['choose'])
    out  = lambda tag, *keys: {(k if k == 'full' else f'{k}out'): f'{k}-{tag}.rsf' for k in keys}
    f.add(Task(name='default', tool='fbtomo', inputs=['picks.rsf', 'surface.rsf'],
               output='vp-default.rsf', resources=cpu,
               params=dict(base, **out('default', 'full', 'mask', 'res'))))
    f.add(Task(name='layered', tool='fbtomo', inputs=['picks.rsf', 'surface.rsf', 'delay.rsf'],
               output='vp-layered.rsf', resources=cpu,
               params=dict(lay, **out('layered', 'full', 'mask', 'res', 'start', 'lcurve'))))
    f.add(Task(name='agreed', tool='fbtomo',
               inputs=['picks.rsf', 'surface.rsf', 'delay.rsf', 'full-default.rsf'],
               output='vp-agreed.rsf', resources=cpu,
               params=dict(lay, agree='full-default.rsf', maxdiff=c['agree']['maxdiff'],
                           **out('agreed', 'mask'))))
    f.result('models', ['vp-default.rsf', 'vp-layered.rsf', 'vp-agreed.rsf'])
