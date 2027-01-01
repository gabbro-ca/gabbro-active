#!/usr/bin/env python3
# the vp_tomography example's claims, checked on the flow's outputs.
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
the vp_tomography example's claims, checked on the flow's outputs.

The rays' ensemble mean, masked, is within ERR_TOL rms relative error
of the truth where the mask keeps it, the nodes within one coarse cell
of the hidden layer and of the weathered layer's base left out; the
known bad zones (the fault's plane below the weathered layer and above
the deepest ray through the truth, the whole plane reported beside it;
the line beyond the outermost shots; and the ground below the deepest
ray through the truth) are each masked at ZONE_MIN or more; the method's
two limits, asserted as such: at the hidden layer every node of either
mean, masked or not, is faster than the truth (first arrivals cannot
see a slow layer under a fast one), and within one coarse cell of the
weathered layer's base, where the mask keeps the nodes, the masked
mean's error is within BASE_FACTOR of the least any model on the
coarse bilinear nodes can reach there (a smooth tomography smears a
sharp step over about a cell, and the mask does not flag it); the
checkerboard's median recovery over the shallow covered zone is above
CHK_MIN; the rays' and the adjoint's means are within PAIR_TOL rms of
each other where both masks keep them; the single unmasked run's error
where the mask leaves nodes out is RATIO_MIN times the masked mean's
error or more, both off the two bands; and each ensemble keeps at
least half its members in the mean and the spread, gbfbtomo leaving
out those whose final chi2 per pick is above chimax=, which is
CHI2_MAX or less, and names on stderr each member left out, as many
as it did not use (each is reported with its chi2, and the kept
members' range). A config may list claims, by their
keys, as report-only, each with a one-line reason
(check.report_only): their numbers are printed, marked reported and
not asserted, with the reason, and every other claim is asserted.
When the config names the shortest paths' runs (invert.paths, as
config_paths.json does on the ci line), the same claims of their
ensemble and single run, less the checkerboard's, are printed beside
them, always reported and never asserted (PATHS_WHY); their grids
must be the truth's. Run after gb run, in the flow's directory (with
FLOW_CONFIG set as it was for the run); exits 1 when any asserted
claim fails.
'''
import re
import sys
from pathlib import Path

import numpy as np

## the flow's parameters, read from its source: no byte code is
## written, so an edit to flow.py can never be shadowed by a stale one
sys.dont_write_bytecode = True
from flow import CFG, UNITS, fault_x, labels, read_grid, shots    # noqa: E402

ERR_TOL     = 0.12    # rms relative error of the rays' masked mean where unmasked
ZONE_MIN    = 0.80    # the least fraction of each known bad zone masked
BASE_FACTOR = 1.25    # the masked mean's error at the weathered base over the floor there, at most
CHK_MIN     = 0.60    # the least median checkerboard recovery over the shallow covered zone
PAIR_TOL    = 0.08    # rms relative difference of the two methods' means where both are unmasked
RATIO_MIN   = 2.0     # the single run's error where masked over the mean's where unmasked, at least
CHI2_MAX    = 5.0     # chimax=, the kept members' final chi2 per pick, at most

## the outputs read here; every one is made by gb run
FILES = ('truth-grid.rsf', 'truth-cov.rsf', 'vp-rays.rsf', 'mask-rays.rsf', 'cov-rays.rsf',
         'chk-rays.rsf', 'vp-adjoint.rsf', 'mask-adjoint.rsf', 'vp-single.rsf')

## the ensembles' tasks, whose stderr the engine keeps under .gabbro/logs:
## the ensemble's line, and a line for each member left out
ENSEMBLES = ('rays', 'adjoint')
USED      = re.compile(r'final chi2 per pick (\S+) to (\S+), the largest member (\d+)\'s, after '
                       r'\d+ to \d+ updates; used (\d+) of (\d+), those at or below chimax=(\S+), '
                       r'in the mean')
LEFT      = re.compile(r'member (\d+)\'s final chi2 per pick (\S+) is above chimax=(\S+), so it '
                       r'is left out')

## every claim's key, in the order they are checked; the config's
## check.report_only names claims by these keys
KEYS = ('mean', 'zone-fault', 'zone-ends', 'zone-below', 'hidden-rays', 'hidden-adjoint',
        'smear', 'checker', 'pair', 'single', 'kept-rays', 'kept-adjoint')

## the shortest paths' runs, when the config names them: their outputs,
## their claims' keys, and why each is reported and never asserted
PATHS_FILES = ('vp-paths.rsf', 'mask-paths.rsf', 'vp-single-paths.rsf')
PATHS_KEYS  = ('paths-mean', 'paths-zone-fault', 'paths-zone-ends', 'paths-zone-below',
               'paths-hidden', 'paths-smear', 'paths-pair', 'paths-single', 'paths-kept')
PATHS_WHY   = ('solver=paths beside the march: on this line the paths\' accuracy did not pay for '
               'their cost (the README\'s two solvers side by side, spec sect. 10), so the gate '
               'holds the march\'s claims')


def report(key, name, ok, detail, only):
    '''
    Print one claim's verdict.

    Args:
        key    (str) : the claim's key, one of KEYS
        name   (str) : what is claimed
        ok     (bool): whether it holds
        detail (str) : the numbers behind the verdict
        only   (dict): the config's report-only claims, key to reason

    Returns:
        bool: ok, or True for a report-only claim.
    '''
    if key in only:
        print(f'rep  {name}: {detail}; reported, not asserted '
              f'({"holds" if ok else "does not hold"}): {only[key]}')
        return True
    print(f'{"ok  " if ok else "FAIL"} {name}: {detail}')
    return ok


def rms(a):
    return float(np.sqrt(np.mean(a ** 2))) if a.size else float('nan')


def dilate(m, k):
    '''m grown by k nodes along each axis, a square of 2 k + 1 a side.'''
    out = m.copy()
    for i in range(-k, k + 1):
        for j in range(-k, k + 1):
            sh = np.roll(np.roll(m, i, axis=0), j, axis=1)
            if i > 0:
                sh[:i] = False
            elif i < 0:
                sh[i:] = False
            if j > 0:
                sh[:, :j] = False
            elif j < 0:
                sh[:, j:] = False
            out |= sh
    return out


def coarse_floor(vt, use, nc):
    '''
    The least rms relative error a model bilinear on coarse nodes every
    nc nodes (gbfbtomo's unknowns, in slowness) can reach over the nodes
    of use: its coarse slowness fitted by least squares to the truth's,
    each node's misfit over the truth's slowness, so that the fit's rms
    is the relative error's to first order.

    Args:
        vt  (array): (nx, nz) the truth, m/s
        use (array): (nx, nz) booleans, the nodes
        nc  (int)  : the coarse cell, in nodes

    Returns:
        float: the rms relative error of the fitted model over use.
    '''
    nx, nz = vt.shape
    cz     = (nz - 1) // nc + 1
    ii, kk = np.nonzero(use)
    fx, fz = ii / nc, kk / nc
    i0     = np.minimum(np.floor(fx).astype(int), (nx - 1) // nc - 1)
    k0     = np.minimum(np.floor(fz).astype(int), cz - 2)
    ax, az = fx - i0, fz - k0
    cols   = np.stack([(i0 + a) * cz + k0 + b for a in (0, 1) for b in (0, 1)], axis=1)
    wts    = np.stack([wx * wz for wx in (1 - ax, ax) for wz in (1 - az, az)], axis=1)
    uniq, inv = np.unique(cols.ravel(), return_inverse=True)
    a      = np.zeros((ii.size, uniq.size))
    np.add.at(a, (np.repeat(np.arange(ii.size), 4), inv.ravel()), wts.ravel())
    st     = 1 / vt[use]
    sc     = np.linalg.lstsq(a / st[:, None], np.ones(ii.size), rcond=None)[0]
    return rms((1 / (a @ sc) - vt[use]) / vt[use])


def below_deepest(cov, gnd):
    '''the ground below each column's deepest node of coverage; a column
    with none is below it all.'''
    nz   = cov.shape[1]
    hit  = cov > 0
    last = np.where(hit.any(axis=1), nz - 1 - np.argmax(hit[:, ::-1], axis=1), -1)
    return gnd & (np.arange(nz)[None, :] > last[:, None])


def kept_members(task):
    '''
    The ensemble's members from the newest stderr, by mtime, that the
    engine kept for the task and that holds the ensemble's line.

    Args:
        task (str): the ensemble's task, one of ENSEMBLES

    Returns:
        dict or None: lo and hi (the lowest and the largest final chi2
        per pick of all members), khi (the largest's member), used and
        nens (k of n), chimax, and left (each member left out, as
        (index, chi2)); None when no kept stderr holds the line.
    '''
    logs = sorted(Path('.gabbro', 'logs', task).glob('*.err'), key=lambda p: p.stat().st_mtime)
    for path in reversed(logs):
        text = path.read_text(errors='replace')
        m    = USED.search(text)
        if m:
            return {'lo': float(m.group(1)), 'hi': float(m.group(2)), 'khi': int(m.group(3)),
                    'used': int(m.group(4)), 'nens': int(m.group(5)),
                    'chimax': float(m.group(6)),
                    'left': [(int(a), float(b)) for a, b, _ in LEFT.findall(text)]}
    return None


def claim_mean(key, whose, m, vt, gnd, bands, only):
    '''
    A masked mean against the truth where its mask keeps the nodes, off
    the hidden layer and the weathered base.

    Args:
        key   (str)  : the claim's key
        whose (str)  : the mean's owner in the claim's name, as rays'
        m     (array): (nx, nz) the masked mean, NaN where masked
        vt    (array): (nx, nz) the truth
        gnd   (array): (nx, nz) the ground
        bands (array): (nx, nz) the nodes near the hidden layer and the
                       weathered base
        only  (dict) : the report-only claims, key to reason

    Returns:
        (bool, float): the verdict and the rms relative error.
    '''
    use = gnd & np.isfinite(m) & ~bands
    err = rms((m[use] - vt[use]) / vt[use])
    ok  = report(key, f'the {whose} masked mean against the truth where unmasked, off the '
                 'hidden layer and the weathered base', use.any() and err <= ERR_TOL,
                 f'{100 * err:.2f} percent rms over {use.sum()} of {gnd.sum()} ground nodes '
                 f'(tolerance {100 * ERR_TOL:g})', only)
    return ok, err


def claim_zones(prefix, by, zones, out, plane, only):
    '''
    The known bad zones masked, the fault's whole plane printed beside
    its zone.

    Args:
        prefix (str)  : the keys' prefix, '' or paths-
        by     (str)  : what masks them in the claims' names, '' or
                        ' by the paths'
        zones  (dict) : each zone's key to its name and nodes
        out    (array): (nx, nz) the ground the mask leaves out
        plane  (array): (nx, nz) the fault's whole plane
        only   (dict) : the report-only claims, key to reason

    Returns:
        bool: every zone's verdict.
    '''
    ok    = True
    whole = (f'; the whole plane, to the grid\'s base, {100 * float(out[plane].mean()):.1f} '
             f'percent of {plane.sum()}' if plane.any() else '')
    for key, (name, z) in zones.items():
        frac = float(out[z].mean()) if z.any() else float('nan')
        ok  &= report(f'{prefix}{key}', f'{name} masked{by}', z.any() and frac >= ZONE_MIN,
                      f'{100 * frac:.1f} percent of {z.sum()} nodes (at least {100 * ZONE_MIN:g})'
                      f'{whole if key == "zone-fault" else ""}', only)
    return ok


def claim_hidden(key, whose, v, m, hidden, vt, only):
    '''the hidden layer faster than the truth in a mean v, masked
    (m) or not; the verdict.'''
    n_in  = int(hidden.sum())
    n_un  = int((hidden & np.isfinite(m)).sum())
    ratio = float((v[hidden] / vt[hidden]).min()) if n_in else float('nan')
    return report(key, f'the hidden layer faster than the truth in the {whose} mean, masked '
                  f'or not', n_in > 0 and ratio > 1.0,
                  f'{n_in} nodes, {n_un} of them unmasked, the slowest {ratio:.2f} times '
                  f'the truth', only)


def claim_smear(key, where, m, vt, gnd, base, nc, only):
    '''the weathered base smeared in a masked mean m (where, its
    words in the name), within a factor of the coarse cells' floor
    where the mask keeps it; the verdict.'''
    on    = base & gnd & np.isfinite(m)
    errb  = rms((m[on] - vt[on]) / vt[on])
    floor = coarse_floor(vt, on, nc) if on.any() else float('nan')
    return report(key, f'the weathered base smeared{where}, within a factor of the coarse '
                  'cells\' floor, unflagged', on.any() and errb <= BASE_FACTOR * floor,
                  f'{100 * errb:.2f} percent rms over {on.sum()} unmasked of {base.sum()} nodes, '
                  f'{errb / floor:.2f} times the floor of {100 * floor:.2f} (at most '
                  f'{BASE_FACTOR:g} times)', only)


def claim_single(key, name, mean_of, vs, m, vt, gnd, bands, err, only):
    '''a single unmasked run vs where its mask m leaves nodes out, off
    the bands, against err, the masked mean's (mean_of, its words in
    the detail); the verdict.'''
    off   = gnd & ~np.isfinite(m) & ~bands
    errs  = rms((vs[off] - vt[off]) / vt[off])
    ratio = errs / err
    return report(key, name, off.any() and ratio >= RATIO_MIN,
                  f'{100 * errs:.2f} percent rms over {off.sum()} nodes, {ratio:.2f} times '
                  f'{mean_of} masked mean\'s error where unmasked (at least {RATIO_MIN:g})', only)


def claim_kept(key, ens, task, only):
    '''
    An ensemble's members kept, from its task's stderr: chimax= leaving
    out of the mean and the spread the members that do not fit.

    Args:
        key  (str) : the claim's key
        ens  (str) : the ensemble in the claim's name, as rays
        task (str) : its task, whose stderr is read
        only (dict): the report-only claims, key to reason

    Returns:
        bool: the verdict.
    '''
    w = kept_members(task)
    if w is None:
        return report(key, f'the {ens} ensemble\'s members kept', False,
                      'no ensemble line with "used k of n" in its kept stderr', only)
    ## the members named left out are those not used, and the kept
    ## members' range ends at chimax= only when some are left out
    named = len(w['left']) == w['nens'] - w['used']
    hold  = w['used'] >= w['nens'] / 2 and w['chimax'] <= CHI2_MAX and named
    span  = (f'{w["lo"]:.4g} to {w["hi"]:.4g}' if not w['left'] else
             'none' if w['used'] == 0 else f'{w["lo"]:.4g} to at most chimax={w["chimax"]:g}')
    left  = ', '.join(f'member {k} at {x:.4g}' for k, x in w['left']) or 'none'
    return report(key, f'the {ens} ensemble\'s members kept', hold,
                  f'used {w["used"]} of {w["nens"]} (at least half), those at or below '
                  f'chimax={w["chimax"]:g} (at most {CHI2_MAX:g}), their final chi2 per pick '
                  f'{span}; left out: {left}'
                  + ('' if named else f', {len(w["left"])} named against '
                     f'{w["nens"] - w["used"]} not used')
                  + f'; all members {w["lo"]:.4g} to {w["hi"]:.4g}, the largest member '
                  f'{w["khi"]}\'s', only)


def paths_claims(g):
    '''
    The shortest paths' claims, each printed as reported and never
    asserted, by the march's own claims' helpers: their ensemble's
    masked mean against the truth where unmasked, the known bad zones
    masked, the hidden layer faster than the truth, the weathered base's
    smear, their mean against the march's rays' where both masks keep
    the nodes, their single run where their mask leaves nodes out, and
    their members kept. Their mask has no checkerboard's rule: the
    checkerboard is the march's.

    Args:
        g (dict): the march's arrays and zones: vt and mr (the truth
                  and the rays' masked mean), gnd, hidden, base and
                  bands (nodes), zones (each zone's key to its name and
                  nodes), plane (the fault's whole plane), and nc (the
                  coarse cell, in nodes)

    Returns:
        bool: False when a grid of theirs is not the truth's, which is
              printed as a FAIL line; True otherwise
    '''
    only   = {k: PATHS_WHY for k in PATHS_KEYS}
    vt, mr = g['vt'], g['mr']
    gnd    = g['gnd']
    mp     = read_grid('mask-paths.rsf')[0]
    vp     = read_grid('vp-paths.rsf')[0]
    vs     = read_grid('vp-single-paths.rsf')[0]
    bad    = [n for n, a in (('mask-paths.rsf', mp), ('vp-paths.rsf', vp),
                             ('vp-single-paths.rsf', vs)) if a.shape != vt.shape]
    if bad:
        print(f'FAIL the paths\' grids: {", ".join(bad)} not the truth\'s {vt.shape}')
        return False
    print(f'the shortest paths\' runs, reported and not asserted: {PATHS_WHY}')

    _, err = claim_mean('paths-mean', 'paths\'', mp, vt, gnd, g['bands'], only)
    claim_zones('paths-', ' by the paths', g['zones'], gnd & ~np.isfinite(mp), g['plane'], only)
    claim_hidden('paths-hidden', 'paths\'', vp, mp, g['hidden'], vt, only)
    claim_smear('paths-smear', ' in the paths\' mean', mp, vt, gnd, g['base'], g['nc'], only)

    ## the two solvers where both masks keep the nodes, and each one's
    ## error there against the truth, off the bands
    both = gnd & np.isfinite(mp) & np.isfinite(mr)
    off  = both & ~g['bands']
    diff = rms((mp[both] - mr[both]) / mr[both])
    e_p  = np.abs(mp[off] / vt[off] - 1)
    e_m  = np.abs(mr[off] / vt[off] - 1)
    report('paths-pair', 'the paths\' and the march\'s rays\' means where both are unmasked',
           both.any() and diff <= PAIR_TOL,
           f'{100 * diff:.2f} percent rms over {both.sum()} nodes (tolerance {100 * PAIR_TOL:g}); '
           f'against the truth over the {off.sum()} of them off the bands, the paths '
           f'{100 * rms(e_p):.2f} rms and {100 * np.median(e_p):.2f} median, the march '
           f'{100 * rms(e_m):.2f} and {100 * np.median(e_m):.2f}', only)

    claim_single('paths-single', 'the paths\' single unmasked run\'s error where their mask '
                 'leaves nodes out', 'the paths\'', vs, mp, vt, gnd, g['bands'], err, only)
    claim_kept('paths-kept', 'paths', 'paths', only)
    return True


def main():
    c       = CFG
    ok      = True
    only    = c.get('check', {}).get('report_only', {})
    unknown = sorted(set(only) - set(KEYS))
    if unknown:
        print(f'FAIL the config: report_only names {", ".join(unknown)}, not claims of '
              f'{", ".join(KEYS)}')
        return 1
    paths   = bool(c['invert'].get('paths'))
    missing = [f for f in FILES + (PATHS_FILES if paths else ()) if not Path(f).exists()]
    if missing:
        print(f'FAIL the outputs: {", ".join(missing)} missing; run gb run first')
        return 1

    vt, xn, zn = read_grid('truth-grid.rsf')
    vr, xr, zr = read_grid('vp-rays.rsf')
    if vt.shape != vr.shape or np.abs(xn - xr).max() > 1e-9 or np.abs(zn - zr).max() > 1e-9:
        print(f'FAIL the grid: the truth\'s {vt.shape} is not the inversion\'s {vr.shape}')
        return 1
    mr     = read_grid('mask-rays.rsf')[0]
    ma     = read_grid('mask-adjoint.rsf')[0]
    va     = read_grid('vp-adjoint.rsf')[0]
    vs     = read_grid('vp-single.rsf')[0]
    tcov   = read_grid('truth-cov.rsf')[0]
    rcov   = read_grid('cov-rays.rsf')[0]
    chk    = read_grid('chk-rays.rsf')[0]
    lab    = labels(xn, zn, c)
    gnd    = lab != UNITS['air']
    nc     = c['line']['ncell']
    dx     = c['line']['dx']
    hidden = lab == UNITS['hidden']
    near   = dilate(hidden, nc)
    base   = (gnd & dilate(lab == UNITS['weathered'], nc)
              & dilate(gnd & (lab >= UNITS['bedrock']), nc) & ~near)
    bands  = near | base
    keep   = gnd & np.isfinite(mr)
    out    = gnd & ~np.isfinite(mr)

    ## the masked mean against the truth where the mask keeps it
    good, err = claim_mean('mean', 'rays\'', mr, vt, gnd, bands, only)
    ok       &= good

    ## the known bad zones; the fault's plane above the deepest ray, as
    ## the plane below it is the zone below's, and the whole plane beside
    xs    = shots(c)
    deep  = below_deepest(tcov, gnd)
    zface = np.abs(xn[:, None] - fault_x(zn[None, :], c)) <= nc * dx
    plane = gnd & zface & (lab >= UNITS['bedrock'])
    zones = {'zone-fault': ('the fault\'s plane below the weathered layer and above the deepest '
                            'ray through the truth', plane & ~deep),
             'zone-ends':  ('the line beyond the outermost shots',
                            gnd & ((xn[:, None] < xs.min()) | (xn[:, None] > xs.max()))),
             'zone-below': ('the ground below the deepest ray through the truth', deep)}
    ok &= claim_zones('', '', zones, out, plane, only)

    ## the blind spot: a slow layer under a fast one
    ok &= claim_hidden('hidden-rays', 'rays\'', vr, mr, hidden, vt, only)
    ok &= claim_hidden('hidden-adjoint', 'adjoint\'s', va, ma, hidden, vt, only)

    ## the smear: a sharp step on coarse cells, kept by the mask
    ok &= claim_smear('smear', '', mr, vt, gnd, base, nc, only)

    ## the checkerboard over the shallow covered zone
    sq    = c['invert']['checker'] * nc * dx
    zsurf = zn[np.argmax(gnd, axis=1)]
    shal  = (gnd & (zn[None, :] - zsurf[:, None] <= sq) & (rcov >= c['mask']['covmin'] * dx)
             & (xn[:, None] >= xs.min()) & (xn[:, None] <= xs.max()))
    med   = float(np.median(chk[shal])) if shal.any() else float('nan')
    ok   &= report('checker', 'the checkerboard recovered over the shallow covered zone',
                   shal.any() and med > CHK_MIN,
                   f'median {med:.3f} over {shal.sum()} nodes within {sq:g} m of the surface '
                   f'(above {CHK_MIN:g})', only)

    ## the two methods where both masks keep the nodes
    both = keep & np.isfinite(ma)
    diff = rms((ma[both] - mr[both]) / mr[both])
    erra = rms((ma[both & ~bands] - vt[both & ~bands]) / vt[both & ~bands])
    ok  &= report('pair', 'the rays\' and the adjoint\'s means where both are unmasked',
                  both.any() and diff <= PAIR_TOL,
                  f'{100 * diff:.2f} percent rms over {both.sum()} nodes (tolerance '
                  f'{100 * PAIR_TOL:g}); the adjoint\'s against the truth there {100 * erra:.2f}',
                  only)

    ## why the mask matters: the single unmasked run where the mask leaves nodes out
    ok &= claim_single('single', 'the single unmasked run\'s error where the mask leaves nodes '
                       'out', 'the', vs, mr, vt, gnd, bands, err, only)

    ## the members that fit: the ensembles' lines, chimax= leaving out
    ## the rest from the mean and the spread
    for task in ENSEMBLES:
        ok &= claim_kept(f'kept-{task}', task, task, only)

    ## the shortest paths' runs, reported beside the march's
    if paths:
        ok &= paths_claims({'vt': vt, 'mr': mr, 'gnd': gnd, 'hidden': hidden, 'base': base,
                            'bands': bands, 'plane': plane, 'nc': nc, 'zones': zones})
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
