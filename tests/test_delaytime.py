#!/usr/bin/env python3
# delaytime's tests, moved from the core with the tool: its reference tests T1 to T3 and its function test.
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
delaytime's tests, moved from the core with the tool (the core's ADR
0080): the reference tests T1 to T3 of the core's
tests/tools/test_reference.py and the function test of its
tests/tools/test_functions.py, word for word but for the package they
import from and the helpers they share there, which are restated
below. The tool runs from this build, its module from this tree's
python/, and the core's package from the core checkout named by
--core.

    tests/test_delaytime.py --build build --core <core checkout>
'''
import argparse
import contextlib
import io
import logging
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

checks = 0
fails  = 0


def check(name, ok, detail=''):
    global checks, fails
    checks += 1
    if not ok:
        fails += 1
        print(f'FAIL {name}\n  {detail}', file=sys.stderr)


def tool_env():
    '''the core's package on PYTHONPATH; the launcher finds this tree's
    own above the binary.'''
    old = os.environ.get('PYTHONPATH')
    py  = str(CORE / 'python') + (os.pathsep + old if old else '')
    env = dict(os.environ, GB_DATAPATH=GB_DATAPATH_DIR, PYTHONPATH=py)
    env.pop('GB_PYTHONPATH', None)
    return env


def run(build, tool, *args, out=None):
    '''one tool, on /dev/null as a flow starts it: the completed process.'''
    cmd = [str(Path(build) / f'gb{tool}')] + [str(a) for a in args]
    if out is not None:
        cmd.append(str(out))
    return subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True, env=tool_env())


def shell(build, tool, *args):
    '''the tool from the command line; pack=y so the output is one file.'''
    return subprocess.run([str(Path(build) / f'gb{tool}')] + [str(a) for a in args] + ['pack=y'],
                          capture_output=True, text=True, env=tool_env())


def write_input(path, arr, axes):
    with rsf.create(path, axes=axes, data_format='native_float') as w:
        w.array[:] = arr


def write_double(path, arr, axes):
    with rsf.create(path, axes=axes, data_format='native_double') as w:
        w.array[:] = arr


def read_output(path):
    return np.array(rsf.RsfFile(path).array)


def out_format(path):
    return rsf.RsfFile(path).data_format


class Heard(logging.Handler):
    '''what a tool's logger said.'''

    def __init__(self):
        super().__init__(level=logging.INFO)
        self.lines = []

    def emit(self, record):
        self.lines.append(record.getMessage())


def quiet(fn, *args, **kw):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        res = fn(*args, **kw)
    return res, out.getvalue() + err.getvalue()


def hear(prog, fn, *args, level=logging.INFO, **kw):
    log   = logging.getLogger(f'gabbro.tool.{prog}')
    heard = Heard()
    heard.setLevel(level)
    was   = log.level
    log.addHandler(heard)
    log.setLevel(level)
    try:
        res, printed = quiet(fn, *args, **kw)
    finally:
        log.removeHandler(heard)
        log.setLevel(was)
    return res, printed, heard.lines


def refused(fn, *args, **kw):
    from gabbro import ToolError
    out, err = io.StringIO(), io.StringIO()
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            fn(*args, **kw)
    except ToolError as e:
        return e.tool, str(e), out.getvalue() + err.getvalue()
    return None


def same_as_file(name, res, path, rsf, np):
    f = rsf.open(path)
    check(f'{name}: run() returns the samples the command line writes, byte for byte',
          np.asarray(res.array).tobytes() == np.asarray(f.array).tobytes()
          and np.asarray(res.array).dtype == np.asarray(f.array).dtype,
          f'{np.asarray(res.array).ravel()[:6]} vs {np.asarray(f.array).ravel()[:6]}')
    check(f'{name}: run() returns the axes the command line writes',
          tuple(res.axes) == tuple(f.axes), f'{res.axes} vs {f.axes}')


def rewritten(name, res, path, work, store):
    from gabbro.io import rsf
    line = rsf.open(path).history
    out  = Path(work) / f'{Path(path).stem}_again.rsf'
    store.write(out, res, history=line, pack=True)
    check(f'{name}: write() of what run() returned is the command line\'s file, byte for byte',
          out.read_bytes() == Path(path).read_bytes(),
          f'{out.read_bytes()[:200]!r} vs {Path(path).read_bytes()[:200]!r}')


## ---- delaytime: a refractor's delays and velocity from head-wave picks (#520) ----

def test_delaytime(build, work):
    from gabbro_active import delaytime as dtm
    rng = np.random.default_rng(20261218)
    ## a line of 60 receivers every 10 m and 16 sources every 40 m along it, a refractor at 2200 m/s under a
    ## delay rising linearly from 10 to 25 ms: with second differences blind to a straight line and the
    ## slowness damped toward its own value, the model comes back exactly
    xr = 10.0 * np.arange(60)
    xs = 5.0 + 40.0 * np.arange(15)
    S, R = np.meshgrid(xs, xr, indexing='ij')
    far  = np.abs(R - S) >= 60.0
    S, R = S[far], R[far]
    dly  = lambda x: 0.010 + 0.015 * x / 590.0
    t    = dly(S) + dly(R) + np.abs(R - S) / 2200.0
    pk   = np.stack([S, R, np.abs(R - S), t], axis=1)
    write_input(work / 'dt_p.rsf', pk.astype('=f4'), [rsf.Axis(4, 1, 0, None, None), rsf.Axis(len(t), 1, 0, 'Pick', None)])
    out = work / 'dt_m.rsf'
    pr  = run(build, 'delaytime', 'v0=2200', 'v1=800', 'ddel=10', 'dslo=50', 'x0=0', 'x1=590',
              f'resout={work / "dt_r.rsf"}', work / 'dt_p.rsf', out=out)
    got = read_output(out).astype('=f8').reshape(-1, 3) if pr.returncode == 0 else None
    xg  = 10.0 * np.arange(60)
    check('delaytime T1 a linear delay and a constant refractor come back: delays within 0.02 ms, V2 within 0.5 m/s',
          got is not None and got.shape == (60, 3) and np.allclose(got[:, 0], dly(xg), atol=2e-5)
          and np.allclose(got[:, 1], 2200.0, atol=0.5), pr.stderr if got is None else f'{np.abs(got[:, 0] - dly(xg)).max()}')
    if got is not None:
        want = dly(xg) * 800 * 2200 / np.sqrt(2200 ** 2 - 800 ** 2)
        check('delaytime T1 the depth is D V1 V2 / sqrt(V2^2 - V1^2)', np.allclose(got[:, 2], want, rtol=1e-3))
        r = read_output(work / 'dt_r.rsf')
        check('delaytime T1 the residuals of exact picks are below 0.02 ms', np.abs(r).max() < 2e-5, f'{np.abs(r).max()}')
    ## T2: the page's system in numpy, on rough picks with outliers: the same model to float precision
    tn = t + 0.0005 * rng.standard_normal(t.size)
    tn[rng.choice(t.size, 20, replace=False)] += 0.03
    pk2 = np.stack([S, R, np.abs(R - S) * 1.01, tn], axis=1)
    write_input(work / 'dt_p2.rsf', pk2.astype('=f4'), [rsf.Axis(4, 1, 0, None, None), rsf.Axis(len(t), 1, 0, 'Pick', None)])
    pr  = run(build, 'delaytime', 'v0=2000', 'x0=0', 'x1=590', 'niter=6', work / 'dt_p2.rsf', out=work / 'dt_m2.rsf')
    got = read_output(work / 'dt_m2.rsf').astype('=f8').reshape(-1, 3) if pr.returncode == 0 else None
    p32 = pk2.astype('=f4').astype('=f8')
    dg, sgr = dtm.grid_of(0.0, 590.0, 10.0), dtm.grid_of(0.0, 590.0, 50.0)
    nd, ns = dg.size, sgr.size

    def ref_interp(xq, grid):
        out = np.zeros((xq.size, grid.size))
        for k, x in enumerate(np.clip(xq, grid[0], grid[-1])):
            i = min(max(int(np.searchsorted(grid, x)) - 1, 0), grid.size - 2)
            w = (x - grid[i]) / (grid[i + 1] - grid[i])
            out[k, i], out[k, i + 1] = 1 - w, w
        return out
    a = np.hstack([ref_interp(p32[:, 0], dg) + ref_interp(p32[:, 1], dg),
                   np.array([ref_interp(np.linspace(a0, a1, 200), sgr).mean(0) * abs(a1 - a0)
                             for a0, a1 in p32[:, :2]]) * (p32[:, 2] / np.maximum(np.abs(p32[:, 1] - p32[:, 0]), 1e-3))[:, None]])
    d2 = lambda n: np.diff(np.eye(n), 2, axis=0)
    reg = np.vstack([np.hstack([3.0 * d2(nd), np.zeros((nd - 2, ns))]), np.hstack([np.zeros((ns - 2, nd)), 300.0 * d2(ns)]),
                     np.hstack([np.zeros((ns, nd)), 0.3 * np.eye(ns)])])
    rhs = np.concatenate([np.zeros(nd + ns - 4), np.full(ns, 0.3 / 2000.0)])
    w = np.ones(len(t))
    for _ in range(6):
        m = np.linalg.lstsq(np.vstack([a * w[:, None], reg]), np.concatenate([p32[:, 3] * w, rhs]), rcond=None)[0]
        r = p32[:, 3] - a @ m
        w = np.where(np.abs(r) <= 0.004, 1.0, np.sqrt(0.004 / np.abs(r)))
    check('delaytime T2 the delays and V2 equal the page\'s system solved in numpy, Huber passes and all',
          got is not None and np.allclose(got[:, 0], m[:nd], rtol=0, atol=1e-6)
          and np.allclose(got[:, 1], 1 / (ref_interp(dg, sgr) @ m[nd:]), rtol=1e-5), pr.stderr)
    write_double(work / 'dt_p2d.rsf', pk2, [rsf.Axis(4, 1, 0, None, None), rsf.Axis(len(t), 1, 0, 'Pick', None)])
    prd = run(build, 'delaytime', 'v0=2000', 'x0=0', 'x1=590', 'niter=6', f'slowout={work / "dt_s2d.rsf"}', work / 'dt_p2d.rsf',
              out=work / 'dt_m2d.rsf')
    ok = prd.returncode == 0
    if ok:
        md = rsf.RsfFile(work / 'dt_m2d.rsf')
        dd = dtm.invert(pk2[:, 0], pk2[:, 1], pk2[:, 2], pk2[:, 3], dg, sgr, 3.0, 300.0, 1 / 2000.0, 6, 0.004)[0]
        ok = (md.data_format == 'native_double' and out_format(work / 'dt_s2d.rsf') == 'native_double'
              and np.array_equal(np.asarray(md.array).reshape(-1, 3)[:, 0], dd))
    check('delaytime T2 a double table gives double outputs, the delays to the last bit of the solve', ok, prd.stderr)
    check('delaytime T2 the 20 picks 30 ms late do not pull the delays: within 0.4 ms of the true ones',
          got is not None and np.abs(got[:, 0] - dly(xg)).max() < 4e-4, '' if got is None else f'{np.abs(got[:, 0] - dly(xg)).max()}')
    ## T3: the refusals
    for what, args, word in [('no v0=', [], 'v0= must be given'), ('a step of 0', ['v0=2000', 'ddel=0'], 'are positive'),
                             ('picks of n1 = 5', ['v0=2000'], 'n1 = 4 (xs, xr, distance, time) or 3')]:
        src = work / ('dt_p5.rsf' if 'n1 = 5' in what else 'dt_p.rsf')
        if 'n1 = 5' in what:
            write_input(src, np.ones((7, 5), '=f4'), [rsf.Axis(5, 1, 0, None, None), rsf.Axis(7, 1, 0, None, None)])
        bad = work / 'dt_bad.rsf'
        bad.unlink(missing_ok=True)
        pr = run(build, 'delaytime', *args, src, out=bad)
        check(f'delaytime T3 refuses {what}', pr.returncode == 1 and word in pr.stderr and not bad.exists(), pr.stderr)


def delay_times(build, work):
    '''delaytime, a function from its first commit: the picks in, the model and two side outputs by name,
    against its command line.'''
    import numpy as np
    from gabbro.io import rsf, store
    from gabbro_active import delaytime

    xs, xr = np.meshgrid(5.0 + 40.0 * np.arange(6), 10.0 * np.arange(25), indexing='ij')
    far    = np.abs(xr - xs) >= 40.0
    xs, xr = xs[far], xr[far]
    t      = 0.02 + 0.00001 * (xs + xr) + np.abs(xr - xs) / 2100.0
    src    = 'dtf_p.rsf'
    with rsf.create(src, [rsf.Axis(3, 1, 0, None, None), rsf.Axis(t.size, 1, 0, 'Pick', None)], dtype='float32',
                    pack=True) as w:
        w.array[:] = np.stack([xs, xr, t], axis=1).astype('=f4')
    names = ['out'] + list(delaytime.OUTPUTS)
    outs  = {n: f'dtf_{n}.rsf' for n in names}
    kw    = dict(v0=2000.0, v1=700.0, ddel=20.0, dslo=60.0, niter=3)
    p = shell(build, 'delaytime', 'v0=2000', 'v1=700', 'ddel=20', 'dslo=60', 'niter=3',
              *[f'{n}={f}' for n, f in outs.items() if n != 'out'], src, outs['out'])
    check('delaytime: the command line runs', p.returncode == 0, p.stderr)
    res, printed, heard = hear('delaytime', delaytime.run, src, **kw)
    check('delaytime: run() returns every output by name, out first', list(res) == names, str(list(res)))
    for n in names:
        same_as_file(f'delaytime, {n}', res[n], outs[n], rsf, np)
        rewritten(f'delaytime, {n}', res[n], outs[n], work, store)
    check('delaytime: run() prints nothing and reports the command line\'s stderr line',
          printed == '' and [f'delaytime: {x}' for x in heard] == p.stderr.splitlines(), f'{printed!r} {heard} {p.stderr!r}')
    got = refused(delaytime.run, src)
    p   = shell(build, 'delaytime', src, 'dtf_bad.rsf')
    check('delaytime refuses a call without v0= as ToolError in the command line\'s words, printing nothing',
          got is not None and got[0] == 'delaytime' and got[2] == '' and p.returncode == 1
          and p.stderr == f'delaytime: {got[1]}\n' and not Path('dtf_bad.rsf').exists(), f'{got} {p.returncode} {p.stderr!r}')


def found_beside_the_core(build):
    '''the launcher puts this tree's package first, found above the
    binary, and GB_PYTHONPATH after it, naming the core's (the core's
    ADR 0046, the amendment of 2026-12-19): the tool runs with the core
    named that way and nothing on PYTHONPATH.'''
    env = dict(os.environ, GB_DATAPATH=GB_DATAPATH_DIR, GB_PYTHONPATH=str(CORE / 'python'))
    env.pop('PYTHONPATH', None)
    p = subprocess.run([str(Path(build) / 'gbdelaytime'), 'v0=2000', 'dt_p.rsf', 'dt_gp.rsf', 'pack=y'],
                       capture_output=True, text=True, env=env)
    check('delaytime: runs with GB_PYTHONPATH naming the core, its own package found above it',
          p.returncode == 0 and Path('dt_gp.rsf').exists(), p.stderr)


def missing_file(build):
    '''the line of the core's missing-files table (its test_functions.py)
    that went with the tool: a file that does not exist is one line
    naming it, exit 1, nothing written.'''
    p = shell(build, 'delaytime', 'v0=2000', 'nosuch.rsf', 'gone_out.rsf')
    line = p.stderr.splitlines()
    check('delaytime: a missing input file is one line naming it, exit 1, nothing written',
          p.returncode == 1 and len(line) == 1 and line[0].startswith('delaytime: ')
          and 'No such file or directory' in line[0] and "'nosuch.rsf'" in line[0]
          and 'Traceback' not in p.stderr and not Path('gone_out.rsf').exists(),
          f'{p.returncode} {p.stderr[-400:]!r}')


def main():
    global CORE, GB_DATAPATH_DIR, rsf
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', default='build')
    ap.add_argument('--core', default='build-core')
    args = ap.parse_args()
    CORE  = Path(args.core).resolve()
    build = Path(args.build).resolve()
    sys.path.insert(0, str(CORE / 'python'))
    sys.path.insert(0, str(HERE.parent / 'python'))
    from gabbro.io import rsf as _rsf
    rsf  = _rsf
    work = Path(tempfile.mkdtemp(prefix='gb-delaytime-'))
    GB_DATAPATH_DIR = str(work / 'datapath')
    os.environ['GB_DATAPATH'] = GB_DATAPATH_DIR
    Path(GB_DATAPATH_DIR).mkdir()
    here = os.getcwd()
    os.chdir(work)
    try:
        test_delaytime(build, work)
        delay_times(build, work)
        missing_file(build)
        found_beside_the_core(build)
    finally:
        os.chdir(here)
    print(f'delaytime: {checks} checks, {fails} failed')
    if fails:
        print(f'delaytime: left in {work}')
    else:
        shutil.rmtree(work, ignore_errors=True)
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
