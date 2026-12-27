# the first_arrival_tomography example: a Vp section from first breaks over a refractor and low-velocity zones.
#
# Written by Aaron Girard, Center for Wave Phenomena,
# Colorado School of Mines, December 2026.
#
# Copyright 2026 The gabbro authors
#
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 The gabbro authors
# Provenance: original work.
# Algorithm:  shortest paths on a grid (Moser, 1991) and regularized
#             traveltime tomography, see
#             docs/specs/first-arrival-tomography-v1.md.
'''
a P velocity section from the first breaks of a short line
(docs/specs/first-arrival-tomography-v1.md sect. 6).

Sixty receivers 2 m apart and fifteen sources 8 m apart, on a surface
with a few metres of relief. Under it an overburden whose velocity
rises with depth, a refractor whose top undulates, a slow zone cut
into the refractor, which first arrivals see, and a slower zone wholly
beneath the refractor's top, which they cannot. The times are predicted
on cells a quarter the inversion's width and given noise; fbtomo
inverts them twice, from a layered start that delaytime takes from the
head waves and from a gradient fitted to the picks, then once more
keeping only the cells the two agree on. check.py holds the sections
to the model where they report one.

    gb plan --tree
    gb run
    python3 check.py
'''
from gabbro.flow import Task

## every number the example depends on; check.py reads them here
CFG = {
    'nrec'    : 60,                   # receivers
    'drec'    : 2.0,                  # [m] receiver spacing
    'nsrc'    : 15,                   # sources
    'dsrc'    : 8.0,                  # [m] source spacing
    'x0src'   : 1.0,                  # [m] the first source
    'v0'      : 400.0,                # [m/s] the overburden at the surface
    'grad'    : 40.0,                 # [1/s] its increase with depth
    'v2'      : 2400.0,               # [m/s] the refractor
    'h0'      : 8.0,                  # [m] the refractor's mean depth below the surface
    'dh'      : 2.0,                  # [m] and its undulation
    'seen'    : (54.0, 66.0, 6.0, 1500.0),       # x from, x to [m], thickness [m], Vp [m/s]
    'hidden'  : (20.0, 44.0, 8.0, 14.0, 1200.0), # x from, x to, depths below the top, Vp
    'fine'    : 0.25,                 # [m] the cells the times are predicted on
    'zfine'   : 46.0,                 # [m] and their grid's depth
    'dx'      : 1.0,                  # [m] the inversion's cells
    'noise'   : 0.001,                # [s] the picks' noise
    'seed'    : 84,                   # the noise's seed
    'xhead'   : 30.0,                 # [m] the least offset taken as a head wave
    'v1'      : 600.0,                # [m/s] the overburden's mean velocity, for the layered start
    'maxdiff' : 0.2,                  # the greatest difference of the two starts where both count
}


def elevation(x):
    '''[m] the surface's elevation at x.'''
    import numpy as np

    return 100.0 + 1.5 * np.sin(2 * np.pi * x / 90.0) + 0.6 * np.sin(2 * np.pi * x / 31.0 + 1.0)


def refractor_depth(x):
    '''[m] the depth of the refractor's top below the surface at x.'''
    import numpy as np

    return CFG['h0'] + CFG['dh'] * np.sin(2 * np.pi * x / 80.0 + 0.5)


def velocity(x, z):
    '''[m/s] Vp at position x and depth z below the surface.'''
    import numpy as np

    c = CFG
    h = refractor_depth(x)
    v = np.where(z < h, c['v0'] + c['grad'] * z, c['v2'])
    a, b, thick, slow = c['seen']
    v = np.where((x >= a) & (x < b) & (z >= h) & (z < h + thick), slow, v)
    a, b, top, bottom, slow = c['hidden']
    v = np.where((x >= a) & (x < b) & (z >= h + top) & (z < h + bottom), slow, v)
    return v


def spread():
    '''(sources, receivers) positions of every pick.'''
    import numpy as np

    c = CFG
    src = c['x0src'] + c['dsrc'] * np.arange(c['nsrc'])
    rec = c['drec'] * np.arange(c['nrec'])
    xs, xr = np.meshgrid(src, rec, indexing='ij')
    return xs.ravel(), xr.ravel()


def _write(path, a, axes):
    '''a numpy array, slow axis first, as a float rsf file.'''
    from gabbro.io import rsf

    with rsf.create(path, axes, dtype='float32', pack=True) as w:
        w[:] = a.astype('f4')


def make_surface(inputs, output, params):
    '''the surface table: position and elevation every half metre.'''
    import numpy as np

    x = np.arange(0.0, CFG['drec'] * (CFG['nrec'] - 1) + 0.25, 0.5)
    _write(output, np.column_stack([x, elevation(x)]), [(2, 1.0, 0.0), (len(x), 1.0, 0.0)])


def make_truth(inputs, output, params):
    '''the model on the fine cells: depth below the highest surface
    point the picks' positions have, by distance.'''
    import numpy as np

    c = CFG
    d = c['fine']
    xs, xr = spread()
    ends = np.concatenate([xs, xr])
    x0, x1 = ends.min(), ends.max()
    nx, nz = int(round((x1 - x0) / d)), int(round(c['zfine'] / d))
    x = x0 + d * (np.arange(nx) + 0.5)
    depth = d * (np.arange(nz) + 0.5)
    knots = np.arange(0.0, c['drec'] * (c['nrec'] - 1) + 0.25, 0.5)
    top = elevation(knots).max()
    below = np.clip(depth[None, :] - (top - elevation(x))[:, None], 0.0, None)
    v = velocity(x[:, None], below)
    with_top = dict(top_elevation=f'{top:.9g}')
    from gabbro.io import rsf

    with rsf.create(output, [(nz, d, 0.5 * d), (nx, d, x0 + 0.5 * d)], dtype='float32', pack=True,
                    keys=with_top) as w:
        w[:] = v.astype('f4')


def make_spread(inputs, output, params):
    '''the pick table with no times yet: xs, xr, the distance, 1.'''
    import numpy as np

    xs, xr = spread()
    tab = np.column_stack([xs, xr, np.abs(xr - xs), np.ones_like(xs)])
    _write(output, tab, [(4, 1.0, 0.0), (len(xs), 1.0, 0.0)])


def make_picks(inputs, output, params):
    '''the predicted times with seeded noise, as picktable writes.'''
    import numpy as np
    from gabbro.io import rsf

    pred = np.array(rsf.open(inputs[0])[:], dtype='f8')
    rng = np.random.default_rng(CFG['seed'])
    t = pred[:, 3] + CFG['noise'] * rng.standard_normal(len(pred))
    tab = np.column_stack([pred[:, 0], pred[:, 1], np.abs(pred[:, 1] - pred[:, 0]), np.maximum(t, 1e-4)])
    _write(output, tab, [(4, 1.0, 0.0), (len(t), 1.0, 0.0)])


def make_headpicks(inputs, output, params):
    '''the picks past the crossover as delaytime reads them: xs, xr, the time.'''
    import numpy as np
    from gabbro.io import rsf

    tab = np.array(rsf.open(inputs[0])[:], dtype='f8')
    far = tab[tab[:, 2] >= CFG['xhead']][:, [0, 1, 3]]
    _write(output, far, [(3, 1.0, 0.0), (len(far), 1.0, 0.0)])


def build(f):
    '''the model, its times, the picks and the sections.

    Args:
        f : the flow

    Returns:
        None
    '''
    c = CFG
    topo = f.add(Task(name='surface', tool='py', inputs=[], output='surface.rsf', action=make_surface,
                      params={}))
    truth = f.add(Task(name='truth', tool='py', inputs=[], output='truth.rsf', action=make_truth, params={}))
    shots = f.add(Task(name='spread', tool='py', inputs=[], output='spread.rsf', action=make_spread, params={}))

    ## the times of the model on its fine cells, no inversion
    f.run('forward.rsf', inputs=[shots, topo, truth], pipeline=[
        ('fbtomo', dict(niter=0, star=10, topo=topo.output, start=truth.output, dx=c['fine'],
                        zmax=c['zfine'], pred='exact.rsf'))])
    picks = f.add(Task(name='picks', tool='py', inputs=['exact.rsf'], output='picks.rsf',
                       action=make_picks, params={}))

    ## the layered start: delay times and the refractor's velocity from
    ## the head waves
    head = f.add(Task(name='headpicks', tool='py', inputs=[picks.output], output='head.rsf',
                      action=make_headpicks, params={}))
    ## delaytime writes a named file, so it is a plain task
    model = f.add(Task(name='delay', tool='delaytime', inputs=[head.output], output='delay.rsf',
                       params=dict(v0=2000, v1=c['v1'], ddel=8, dslo=40)))

    ## the other start: a gradient fitted to the picks
    base = dict(topo=topo.output, dx=c['dx'], sigma=c['noise'])
    grad = f.run('gradient.rsf', inputs=[picks, topo], pipeline=[
        ('fbtomo', dict(base, full='gradient_full.rsf', pred='gradient_pred.rsf'))])

    ## the section from the layered start, its unmasked start model for
    ## FWI and its side outputs; the noise is known here, so the weight is
    ## the smoothest that fits it (choose=chi), a layered start leaving
    ## the L-curve without a clear corner
    vp = f.run('vp.rsf', inputs=[picks, topo, model], pipeline=[
        ('fbtomo', dict(base, refractor=model.output, v1=c['v1'], choose='chi', full='full.rsf', cover='cover.rsf',
                        spread='spreadv.rsf', lcurve='lcurve.rsf', pred='pred.rsf'))])

    ## and the cells of it that the gradient start agrees with
    agreed = f.run('agreed.rsf', inputs=[picks, topo, model, 'gradient_full.rsf'], pipeline=[
        ('fbtomo', dict(base, refractor=model.output, v1=c['v1'], choose='chi', agree='gradient_full.rsf',
                        maxdiff=c['maxdiff']))])
    f.result('section', [vp, grad, agreed])
