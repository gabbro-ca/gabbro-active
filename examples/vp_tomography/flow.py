# the vp_tomography example: first-arrival tomography of a synthetic land line, and where it says it cannot be trusted.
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
the vp_tomography example: first-arrival tomography of a synthetic land line, and where it says it cannot be trusted.

A line over a hill and a valley, through a slow weathered layer of
varying thickness, a refractor offset by a fault, a buried fast block
and a slow layer under a fast one, the stations on the profile. The
first breaks are gbfbtime's through the truth on a grid four times
finer than the inversion's, plus seeded noise. gbfbtomo inverts them
three ways: by rays with an ensemble, a checkerboard and, at ci,
Fresnel volumes; by the adjoint state with an ensemble; and once by
rays alone, unmasked, as a single run is usually shown. With
config_paths.json, the ci line and these runs, the rays' ensemble and
single run are also traced by shortest paths (solver=paths), beside
the march's. The figures put the truth, the
single run, each method's masked mean, the spread, the checkerboard's
recovery, the coverage and the residuals side by side; check.py holds
the masked means to the truth where the mask keeps them, the known bad
zones to the mask, and the method's two limits to what they are: the
hidden layer is too fast, and the weathered base is smeared over a
cell. It prints the paths' claims beside them, reported, not asserted.

    gb plan --tree
    gb run --jobs 2
    python3 check.py
    FLOW_CONFIG=config_paths.json gb run --jobs 2     (the ci line and the paths)
    FLOW_CONFIG=config_full.json gb run --jobs 1      (the full line)
'''
import json
import os
from pathlib import Path

from gabbro.flow import ALL_CPUS, Resources, Task

## every number the example depends on: config.json, the ci line, or
## the file FLOW_CONFIG names (config_paths.json, the ci line and the
## shortest paths' runs; config_full.json, the full line); check.py
## reads them here
CONFIG = Path(__file__).resolve().parent / os.environ.get('FLOW_CONFIG', 'config.json')
with open(CONFIG) as _fh:
    CFG = json.load(_fh)

## the model's units, as model() numbers them
UNITS = {'air': 0, 'weathered': 1, 'bedrock': 2, 'fast': 3, 'hidden': 4, 'deep': 5, 'block': 6}


def receivers(c):
    '''[m] the receivers' x.'''
    import numpy as np

    s = c['stations']
    return np.arange(s['r0'], s['r1'] + 0.5 * s['dr'], s['dr'])


def shots(c):
    '''[m] the shots' x, none beyond the receivers' ends.'''
    import numpy as np

    s = c['stations']
    return np.arange(s['s0'], s['s1'] + 0.5 * s['ds'], s['ds'])


def elevation(x, c):
    '''[m] the surface's elevation at x: a hill and a valley.'''
    import numpy as np

    h, v = c['relief']['hill'], c['relief']['valley']
    x    = np.asarray(x, 'f8')
    return (h['a'] * np.exp(-((x - h['x']) / h['w']) ** 2)
            - v['a'] * np.exp(-((x - v['x']) / v['w']) ** 2))


def fault_x(z, c):
    '''[m] the fault plane's x at depth z, from its trace at the
    surface, dipping toward +x, the hanging wall's side.'''
    import numpy as np

    f  = c['fault']
    z0 = -elevation(f['x'], c)
    return f['x'] + (np.asarray(z, 'f8') - z0) / np.tan(np.radians(f['dip']))


def thickness(x, hanging, c):
    '''[m] the weathered layer's thickness at x: on the footwall from
    hmax at the line's start to hmin at the fault, and on the hanging
    wall from hmin + throw at the fault to hend at the line's end.'''
    import numpy as np

    w      = c['weather']
    x0, x1 = c['stations']['r0'], c['stations']['r1']
    xf     = c['fault']['x']
    x      = np.asarray(x, 'f8')
    u_fw   = np.clip((x - x0) / (xf - x0), 0.0, 1.0)
    u_hw   = np.clip((x - xf) / (x1 - xf), 0.0, 1.0)
    h_fw   = w['hmin'] + (w['hmax'] - w['hmin']) * (1 + np.cos(np.pi * u_fw)) / 2
    h_top  = w['hmin'] + c['fault']['throw']
    h_hw   = h_top + (w['hend'] - h_top) * (1 - np.cos(np.pi * u_hw)) / 2
    return np.where(hanging, h_hw, h_fw)


def model(xn, zn, c):
    '''
    The truth on the nodes xn by zn.

    Args:
        xn (array): [m] the columns' x
        zn (array): [m] the rows' depth below elevation zero
        c  (dict) : the configuration

    Returns:
        (labels, velocity): each (nx, nz), the unit of UNITS and Vp in
        m/s, air 0.
    '''
    import numpy as np

    xn, zn = np.asarray(xn, 'f8'), np.asarray(zn, 'f8')
    X, Z   = xn[:, None], zn[None, :]
    dz     = zn[1] - zn[0] if zn.size > 1 else 1.0
    d      = Z + elevation(X, c)                   # [m] depth below the surface
    hw     = X > fault_x(Z, c)
    h      = thickness(X, hw, c)
    shift  = np.where(hw, c['fault']['throw'], 0.0)
    w, r   = c['weather'], c['refractor']
    ft, hd = c['fast'], c['hidden']
    dp, b  = c['deep'], c['block']
    z1     = ft['z'] + shift                       # [m] the fast layer's top
    z2     = z1 + ft['h']                          # [m] the hidden layer's top
    z3     = z2 + hd['h']                          # [m] the deep unit's top
    lab    = np.select([d < -1e-9 * dz, d < h, Z < z1, Z < z2, Z < z3], [0, 1, 2, 3, 4], 5)
    inb    = (X >= b['x0']) & (X <= b['x1']) & (Z >= b['z0']) & (Z <= b['z1']) & (lab >= 2)
    lab    = np.where(inb, UNITS['block'], lab)
    one    = np.ones_like(d)
    vel    = np.select([lab == 1, lab == 2, lab == 3, lab == 4, lab == 5, lab == 6],
                       [w['vtop'] + (w['vbase'] - w['vtop']) * np.clip(d / h, 0.0, 1.0),
                        r['v'] + r['g'] * (d - h), ft['v'] * one, hd['v'] * one,
                        dp['v'] + dp['g'] * (Z - z3), b['v'] * one], 0.0)
    return lab, vel


def labels(xn, zn, c):
    '''the truth's units on the nodes xn by zn, (nx, nz).'''
    return model(xn, zn, c)[0]


def grid(c, sub=1):
    '''
    The inversion grid by gbfbtomo's rule (docs/specs/first-arrival-
    tomography-v1.md sect. 5): from 2 dx before the first station to at
    least 2 dx after the last, from the highest surface of its columns
    to at least zmax below the lowest, each axis whole cells of ncell
    nodes. With sub above 1, the grid sub times finer on the same
    origin, its nodes those of the inversion grid and sub - 1 between.

    Args:
        c   (dict): the configuration
        sub (int) : the refinement

    Returns:
        (xn, zn): [m] the columns' x and the rows' depths.
    '''
    import numpy as np

    ln     = c['line']
    dx, nc = ln['dx'], ln['ncell']
    st     = np.concatenate([shots(c), receivers(c)])
    nx     = int(np.ceil((st.max() - st.min()) / dx - 1e-9)) + 5
    nx     = (nx - 1 + nc - 1) // nc * nc + 1
    xn     = st.min() - 2 * dx + dx * np.arange(nx)
    ec     = elevation(xn, c)
    nz     = int(np.ceil((ec.max() - ec.min() + ln['zmax']) / dx - 1e-9)) + 1
    nz     = (nz - 1 + nc - 1) // nc * nc + 1
    return (xn[0] + dx / sub * np.arange((nx - 1) * sub + 1),
            -ec.max() + dx / sub * np.arange((nz - 1) * sub + 1))


def station_depth(x, c):
    '''[m] the depth of stations at x below elevation zero: on the
    profile, in the truth as in the inversion, where gbfbtime and
    gbfbtomo read each station's time (spec sect. 9).'''
    return -elevation(x, c)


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


def make_truth(inputs, output, params):
    '''the truth, Vp in m/s, air 0, on the inversion grid (sub=1) or on
    a grid sub times finer.'''
    xn, zn = grid(params, params['sub'])
    write_grid(output, model(xn, zn, params)[1], xn, zn)


def make_surface(inputs, output, params):
    '''the line's profile for gbfbtomo: rows of (x, elevation) at the
    fine grid's columns, so that both grids see one surface.'''
    import numpy as np

    xn, _ = grid(params, params['line']['fine'])
    write_table(output, np.stack([xn, elevation(xn, params)], axis=1))


def make_table(inputs, output, params):
    '''the pick table before its times: every shot into every receiver
    but the one at its own place, rows of (xs, es, xr, er, the
    distance, 0), each elevation the profile's.'''
    import numpy as np

    S, R = np.meshgrid(shots(params), receivers(params), indexing='ij')
    S, R = S[S != R], R[S != R]
    write_table(output, np.stack([S, -station_depth(S, params), R, -station_depth(R, params),
                                  np.abs(R - S), 0 * S], axis=1))


def add_noise(inputs, output, params):
    '''the picks: gbfbtime's times plus seeded normal noise.'''
    import numpy as np
    import gabbro

    nz   = params['noise']
    rows = np.asarray(gabbro.open(inputs[0]).array, 'f8').reshape(-1, 6).copy()
    rng  = np.random.default_rng(nz['seed'])
    rows[:, 5] += nz['sd'] * rng.standard_normal(rows.shape[0])
    write_table(output, rows)


## ---- the figures --------------------------------------------------------

def read_grid(path):
    '''(values (nx, nz), the columns' x, the rows' depths below elevation
    zero) of a grid: o1 less its top_elevation key, 0 when it has none.'''
    import numpy as np
    import gabbro

    g      = gabbro.open(path)
    a1, a2 = g.axes[0], g.axes[1]
    top    = float(g.header.get('top_elevation', 0.0))     # [m] elevation of o1 = 0
    v      = np.asarray(g.array, 'f8').reshape(a2.n, a1.n)
    return v, a2.o + a2.d * np.arange(a2.n), a1.o - top + a1.d * np.arange(a1.n)


def read_vector(path):
    '''every value of a file, flat.'''
    import numpy as np
    import gabbro

    return np.asarray(gabbro.open(path).array, 'f8').reshape(-1)


def figure(c, rows):
    '''a figure of rows sections, each sized to the line at the
    figure's vertical exaggeration; (fig, its axes).'''
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fg     = c['figure']
    xn, zn = grid(c)
    tall   = (zn[-1] - zn[0]) * fg['ve'] / (xn[-1] - xn[0]) * fg['width'] * 0.8 + 1.0
    fig, axs = plt.subplots(rows, 1, figsize=(fg['width'], tall * rows), dpi=fg['dpi'],
                            squeeze=False)
    return fig, axs[:, 0]


def panel(fig, ax, img, xn, zn, c, title, clim, cmap='viridis', label='Vp (m/s)',
          grey=None, log=False):
    '''
    One section on ax: img (nx, nz) as an image, elevation up, NaN
    white (the air) and the nodes of grey grey (the masked ground), the
    truth's interfaces over it, the receivers (triangles) and the shots
    (stars).

    Args:
        fig, ax   : the figure and its axes
        img       : (nx, nz) the values, NaN where nothing is drawn
        xn, zn    : [m] the columns' x and the rows' depths
        c         : the configuration
        title     : the panel's title
        clim      : (low, high) of the colour scale
        cmap      : the colour map
        label     : the colour bar's label
        grey      : (nx, nz) booleans, the nodes drawn grey, or None
        log       : a logarithmic colour scale

    Returns:
        None
    '''
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, LogNorm, Normalize

    dx, dz = xn[1] - xn[0], zn[1] - zn[0]
    ext    = [xn[0] - dx / 2, xn[-1] + dx / 2, -(zn[-1] + dz / 2), -(zn[0] - dz / 2)]
    cm     = plt.get_cmap(cmap).copy()
    cm.set_bad('white')
    norm   = LogNorm(*clim) if log else Normalize(*clim)
    im     = ax.imshow(np.asarray(img, 'f8').T, extent=ext, origin='upper', cmap=cm, norm=norm,
                       interpolation='nearest')
    if grey is not None and grey.any():
        ax.imshow(np.where(grey, 1.0, np.nan).T, extent=ext, origin='upper',
                  cmap=ListedColormap(['0.72']), vmin=0, vmax=1, interpolation='nearest')
    xf, zf = grid(c, 2)
    ax.contour(xf, -zf, labels(xf, zf, c).T, levels=np.arange(0.5, 6.5), colors='k',
               linewidths=0.4)
    xs, xr = shots(c), receivers(c)
    ax.plot(xr, -station_depth(xr, c), 'v', color='0.15', ms=1.5)
    ax.plot(xs, -station_depth(xs, c), '*', color='r', ms=2.5)
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3] + 3 * dz)
    ax.set_aspect(c['figure']['ve'])
    ax.set_title(title, fontsize=9)
    ax.set_xlabel('Distance (m)', fontsize=8)
    ax.set_ylabel('Elevation (m)', fontsize=8)
    ax.tick_params(labelsize=7)
    cb = fig.colorbar(im, ax=ax, shrink=0.9, pad=0.01)
    cb.set_label(label, fontsize=8)
    cb.ax.tick_params(labelsize=7)


def save(fig, output):
    '''write a figure with no metadata that would change its bytes.'''
    import matplotlib.pyplot as plt

    fig.savefig(output, metadata={'Software': None})
    plt.close(fig)


def air_nan(v):
    '''v with its air (0 or not finite) NaN.'''
    import numpy as np

    return np.where(np.isfinite(v) & (v > 0), v, np.nan)


def draw_truth(inputs, output, params):
    '''the truth on the fine grid the picks came through.'''
    c        = params
    v, x, z  = read_grid(inputs[0])
    fig, axs = figure(c, 1)
    panel(fig, axs[0], air_nan(v), x, z, c, 'the truth: a weathered layer over a faulted '
          'refractor, a fast block, and a slow layer under a fast one', c['figure']['vlim'])
    fig.text(0.01, 0.015, 'the 10 m layer of 1200 m/s under the 2500 m/s layer is the hidden '
             'layer: first arrivals cannot see a slow layer under a fast one', fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, output)


def draw_single(inputs, output, params):
    '''a single unmasked inversion, as one is usually shown.'''
    c        = params
    v, x, z  = read_grid(inputs[0])
    fig, axs = figure(c, 1)
    panel(fig, axs[0], air_nan(v), x, z, c, 'a single inversion by rays, unmasked: plausible '
          'everywhere, the truth\'s interfaces in black', c['figure']['vlim'])
    fig.tight_layout()
    save(fig, output)


def draw_means(inputs, output, params):
    '''each method's ensemble mean, masked: grey where the mask leaves
    a node out.'''
    import numpy as np

    c        = params
    fig, axs = figure(c, 2)
    nens     = (c['invert']['nens'], c['invert']['adjoint']['nens'])
    for ax, name, n, mpath, vpath in zip(axs, ('rays', 'adjoint state'), nens, inputs[0::2],
                                         inputs[1::2]):
        m, x, z = read_grid(mpath)
        v       = read_grid(vpath)[0]
        panel(fig, ax, m, x, z, c, f'{name}: the mean of the members kept of {n} (those at or '
              f'below the tool\'s chimax=), masked (grey)', c['figure']['vlim'],
              grey=(v > 0) & ~np.isfinite(m))
    w    = c['weather']
    side = c['invert']['checker'] * c['line']['ncell'] * c['line']['dx']
    fig.text(0.01, 0.005, f'a smooth tomography smears a sharp step (here {w["vbase"]:g} to '
             f'{c["refractor"]["v"]:g} m/s at the weathered base) over about one coarse cell '
             f'({c["line"]["ncell"] * c["line"]["dx"]:g} m), and the mask does not flag it:\n'
             f'the mask holds at the checkerboard\'s scale ({side:g} m squares), not below it;\n'
             f'the spread rule (sdmax={c["mask"]["sdmax"]:g}) estimates each node\'s spread from '
             f'at most {nens[0]} rays and {nens[1]} adjoint members, and from few it flags single '
             f'nodes at random, the speckle in the grey', fontsize=8)
    fig.tight_layout(rect=(0, 0.5 / fig.get_figheight(), 1, 1))
    save(fig, output)


def draw_spread(inputs, output, params):
    '''each method's spread over its mean, in percent.'''
    c        = params
    fig, axs = figure(c, 2)
    smax     = 200 * c['mask']['sdmax']
    for ax, name, spath, vpath in zip(axs, ('rays', 'adjoint state'), inputs[0::2], inputs[1::2]):
        s, x, z = read_grid(spath)
        v       = air_nan(read_grid(vpath)[0])
        panel(fig, ax, 100 * s / v, x, z, c, f'{name}: the members\' spread over the mean, the '
              f'mask leaving out above {100 * c["mask"]["sdmax"]:g} percent', (0, smax),
              cmap='magma', label='spread (percent)')
    fig.tight_layout()
    save(fig, output)


def draw_checker(inputs, output, params):
    '''the rays' checkerboard recovery.'''
    import numpy as np

    c        = params
    k, x, z  = read_grid(inputs[0])
    v        = read_grid(inputs[1])[0]
    fig, axs = figure(c, 1)
    side     = c['invert']['checker'] * c['line']['ncell'] * c['line']['dx']
    panel(fig, axs[0], np.where(v > 0, k, np.nan), x, z, c, f'rays: the checkerboard\'s recovery, '
          f'squares {side:g} m a side, the mask leaving out below {c["mask"]["chkmin"]:g}',
          (-1, 1), cmap='RdBu_r', label='recovery (correlation)')
    fig.tight_layout()
    save(fig, output)


def draw_coverage(inputs, output, params):
    '''the coverage: each method's own through its model, and the rays'
    through the truth.'''
    import numpy as np

    c        = params
    dx       = c['line']['dx']
    fig, axs = figure(c, 3)
    v        = read_grid(inputs[3])[0]
    g        = np.isfinite(v) & (v > 0)
    names    = ('rays through their own model (m of ray)',
                'adjoint state through its own model (its sensitivity, m)',
                'rays through the truth (m of ray)')
    for ax, name, path in zip(axs, names, inputs[:3]):
        cv, x, z = read_grid(path)
        panel(fig, ax, np.where(g & (cv > 0), cv, np.nan), x, z, c, f'the coverage of the '
              f'{name}, grey none, the mask leaving out below {c["mask"]["covmin"] * dx:g} m',
              (0.1 * dx, 1e4 * dx), cmap='cividis', label='coverage (m)',
              grey=g & ~(cv > 0), log=True)
    fig.tight_layout()
    save(fig, output)


def draw_residuals(inputs, output, params):
    '''the residuals of the rays' member 0 by shot and receiver, every
    run's residuals over sigma, and every run's chi2 by update.'''
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    c     = params
    sig   = c['invert']['sigma']
    rows  = read_vector(inputs[0]).reshape(-1, 6)
    names = ('rays, member 0', 'adjoint state, member 0', 'rays, the single run')
    res   = [read_vector(p) for p in inputs[1:4]]
    mis   = [read_vector(p) for p in inputs[4:7]]
    fig, axs = plt.subplots(1, 3, figsize=(c['figure']['width'], 3.4), dpi=c['figure']['dpi'])
    ok    = np.isfinite(res[0])
    sc    = axs[0].scatter(rows[ok, 2], rows[ok, 0], c=1e3 * res[0][ok], s=2, cmap='RdBu_r',
                           vmin=-3e3 * sig, vmax=3e3 * sig, marker='s', linewidths=0)
    axs[0].set_xlabel('receiver (m)', fontsize=8)
    axs[0].set_ylabel('shot (m)', fontsize=8)
    axs[0].set_title('the rays\' residuals, computed less picked', fontsize=9)
    cb = fig.colorbar(sc, ax=axs[0], pad=0.01)
    cb.set_label('ms', fontsize=8)
    bins = np.linspace(-5, 5, 51)
    for name, r in zip(names, res):
        axs[1].hist(r[np.isfinite(r)] / sig, bins=bins, histtype='step', label=name)
    axs[1].set_xlabel('residual over sigma', fontsize=8)
    axs[1].set_title(f'the residuals over sigma = {1e3 * sig:g} ms', fontsize=9)
    axs[1].legend(fontsize=7)
    for name, m in zip(names, mis):
        axs[2].semilogy(np.arange(m.size), m, 'o-', ms=3, label=name)
    axs[2].axhline(1.0, color='0.5', lw=0.5)
    axs[2].set_xlabel('update', fontsize=8)
    axs[2].set_ylabel('chi2 per pick', fontsize=8)
    axs[2].set_title('the fit by update, member 0', fontsize=9)
    axs[2].legend(fontsize=7)
    for ax in axs:
        ax.tick_params(labelsize=7)
    fig.tight_layout()
    save(fig, output)


def build(f):
    '''the truth, the picks, the three inversions (and at ci the
    paths' two) and the figures.

    Args:
        f : the flow

    Returns:
        None
    '''
    c   = CFG
    ln  = c['line']
    iv  = c['invert']
    mk  = c['mask']
    cpu = Resources(cpus=iv['cpus'])

    def py(name, output, action, inputs=(), resources=None, **extra):
        return f.add(Task(name=name, tool='py', inputs=list(inputs), output=output,
                          action=action, params=dict(c, **extra), resources=resources))

    ## a figure takes the whole budget, so that it runs alone: the
    ## engine runs python actions in its threads, and matplotlib is not
    ## thread-safe (two figures at once break its mathtext parser)
    fig = lambda name, action, inputs: py(name, f'{name}.png', action, inputs,
                                          resources=Resources(cpus=ALL_CPUS))

    ## the truth on a grid four times finer than the inversion's and on
    ## the inversion's own, the line's profile, and the table of picks
    py('truth', 'truth.rsf', make_truth, sub=ln['fine'])
    py('truth-grid', 'truth-grid.rsf', make_truth, sub=1)
    py('surface', 'surface.rsf', make_surface)
    py('table', 'table.rsf', make_table)

    ## the first breaks: gbfbtime through the fine truth, the stations
    ## on the profile, plus noise; and the rays through the truth on the
    ## inversion's grid, which say where first arrivals go
    f.add(Task(name='times', tool='fbtime', inputs=['truth.rsf', 'table.rsf', 'surface.rsf'],
               output='times.rsf', params={'picks': 'table.rsf', 'surface': 'surface.rsf'},
               resources=cpu))
    py('picks', 'picks.rsf', add_noise, inputs=['times.rsf'])
    f.add(Task(name='truth-rays', tool='fbtime', inputs=['truth-grid.rsf', 'picks.rsf', 'surface.rsf'],
               output='truth-times.rsf', params={'picks': 'picks.rsf', 'surface': 'surface.rsf',
                                                 'covout': 'truth-cov.rsf'},
               resources=cpu))

    ## the inversions: by rays with the ensemble, the checkerboard,
    ## Fresnel volumes and lamfac; by the adjoint state with the ensemble,
    ## its own members, updates and steps (lamfac the tool's default); and
    ## by rays once, as a single run is shown (member 0's options, unmasked)
    ad   = iv['adjoint']
    base = dict(surface='surface.rsf', dx=ln['dx'], zmax=ln['zmax'], ncell=ln['ncell'],
                sigma=iv['sigma'], niter=iv['niter'], eps=iv['eps'], mem=iv['mem'])
    ens  = dict(nens=iv['nens'], seed=iv['seed'], pert=iv['pert'], lx=iv['lx'], lz=iv['lz'],
                covmin=mk['covmin'], sdmax=mk['sdmax'])
    out  = lambda tag, *keys: {f'{k}out': f'{k}-{tag}.rsf' for k in keys}
    f.add(Task(name='rays', tool='fbtomo', inputs=['picks.rsf', 'surface.rsf'],
               output='vp-rays.rsf', resources=cpu,
               params=dict(base, **ens, method='rays', fresnel=iv['fresnel'],
                           lamfac=iv['lamfac'], checker=iv['checker'], chkmin=mk['chkmin'],
                           **out('rays', 'sd', 'cov', 'chk', 'mask', 'res', 'mis'))))
    f.add(Task(name='adjoint', tool='fbtomo', inputs=['picks.rsf', 'surface.rsf'],
               output='vp-adjoint.rsf', resources=cpu,
               params=dict(base, **dict(ens, nens=ad['nens']), method='adjoint',
                           niter=ad['niter'], nsub=ad['nsub'],
                           **out('adjoint', 'sd', 'cov', 'mask', 'res', 'mis'))))
    f.add(Task(name='single', tool='fbtomo', inputs=['picks.rsf', 'surface.rsf'],
               output='vp-single.rsf', resources=cpu,
               params=dict(base, method='rays', fresnel=iv['fresnel'], lamfac=iv['lamfac'],
                           **out('single', 'res', 'mis'))))

    ## when the config names them (config_paths.json), the rays by
    ## shortest paths: the ensemble with the rays' members and mask
    ## rules, and the single run; thin rays, as solver=paths refuses
    ## fresnel=, and no checkerboard, which stays the march's
    pt     = iv.get('paths')
    models = ['vp-rays.rsf', 'vp-adjoint.rsf', 'vp-single.rsf']
    if pt:
        paths = dict(base, method='rays', solver='paths', star=pt['star'], lamfac=iv['lamfac'])
        f.add(Task(name='paths', tool='fbtomo', inputs=['picks.rsf', 'surface.rsf'],
                   output='vp-paths.rsf', resources=cpu,
                   params=dict(paths, **ens, **out('paths', 'sd', 'cov', 'mask', 'res', 'mis'))))
        f.add(Task(name='single-paths', tool='fbtomo', inputs=['picks.rsf', 'surface.rsf'],
                   output='vp-single-paths.rsf', resources=cpu,
                   params=dict(paths, **out('single-paths', 'res', 'mis'))))
        models += ['vp-paths.rsf', 'vp-single-paths.rsf']

    ## the figures
    figs = [fig('fig-truth', draw_truth, ['truth.rsf']),
            fig('fig-single', draw_single, ['vp-single.rsf']),
            fig('fig-means', draw_means,
                ['mask-rays.rsf', 'vp-rays.rsf', 'mask-adjoint.rsf', 'vp-adjoint.rsf']),
            fig('fig-spread', draw_spread,
                ['sd-rays.rsf', 'vp-rays.rsf', 'sd-adjoint.rsf', 'vp-adjoint.rsf']),
            fig('fig-checker', draw_checker, ['chk-rays.rsf', 'vp-rays.rsf']),
            fig('fig-coverage', draw_coverage,
                ['cov-rays.rsf', 'cov-adjoint.rsf', 'truth-cov.rsf', 'vp-rays.rsf']),
            fig('fig-residuals', draw_residuals,
                ['picks.rsf', 'res-rays.rsf', 'res-adjoint.rsf', 'res-single.rsf',
                 'mis-rays.rsf', 'mis-adjoint.rsf', 'mis-single.rsf'])]
    f.result('models', models)
    f.result('figures', figs)
