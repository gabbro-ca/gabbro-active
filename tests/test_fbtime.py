#!/usr/bin/env python3
# fbtime's tests: docs/specs/first-arrival-tomography-v1.md sect. 2 to 4.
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
fbtime's tests, docs/specs/first-arrival-tomography-v1.md sect. 2 to 4.

F1, constant velocity: 1500 m/s on 241 by 81 nodes at 2.5 m under a
flat surface at elevation 0, a source on the surface at x = 100 m and
a receiver at every node: each time within 0.5 percent of r / v
beyond 5 node spacings.
F2, a linear gradient, v = 1000 + 1.0 z (z depth below a flat
surface): sources on the surface and at depth, receivers on the
surface, at depth and off the nodes in between, each time within 0.5
percent of (1 / g) arccosh(1 + g^2 r^2 / (2 vs vr)) beyond 5 node
spacings.
F3, a head wave: 800 m/s over 2000 m/s at 20 m depth on a 1 m grid,
each node's slowness the mean of its cell's: beyond 1.5 times the
crossover, within 1 ms of x / v2 + 2 h cos(ic) / v1.
F4, the order: F2's largest error beyond 10 m on a 1 m grid below half
of that on a 2 m grid, with order=2 and the straight-ray start held at
12 m (r0=6 at 2 m, r0=12 at 1 m): a start of so many node spacings
makes the march first order near a source, whatever its stencil
(sect. 2), so the radius is held in metres for the march's own order.
F5, steep topography: a hill of 30 degree flanks on a grid of 2.5 by
0.5 m, so the surface rows of neighbouring columns differ by about 3
nodes, 1500 m/s, a source on the plain and stations on both flanks
at x between columns. A station given no elevation lies on the
surface interpolated between its columns (its time is that of the
same station given that surface's elevation); every time is at least
the straight line over v less 0.5 percent; on the far flank each time
is within 1 percent of the shortest path in the ground (numpy's lower
convex hull of the surface polyline from source to station), and at
most 0.1 percent shorter, so no path runs through the air. A second source 5 m
before the foot has flank stations inside its start of r0=6: each
time is no shorter than the path in the ground and at least 3 percent
later than the straight line, so no start time crosses the air.
(Review Focus 1)
F6, reciprocity: F2's model with a fast block; swapping source and
receiver changes the time by under 0.3 percent.
F7, the refusals, each by its line, before the output exists: a
station outside the grid's x range, one in the air, one over a column
with no ground, n1 = 5, a grid with no ground, order=, r0= and air=
below 0.
F8, the rest of the contract: fieldout= holds a field per source in
the order the sources first appear, equal to the table at the nodes;
the same bytes at 1 and 4 threads; a float table of n1 = 7 comes back
float with only the time column changed, in the same row order.
Every case but F4 runs at the defaults, order=2 and r0=6.

The rays (sect. 3), each through covout= and frechetout=:
R1, constant velocity: F1's medium on 161 by 41 nodes, a source on
the surface and one at depth, receivers on the surface, at depth and
between nodes: every row's weights sum to the source-receiver
distance within 0.1 percent, no ray fails, and covout= is the rows
summed per node.
R2, the rows against finite differences: five sources and 40
receivers on the surface; a set of nodes has its slowness raised by
1e-4 of itself, and the change of fbtime's times summed over the
picks agrees with the rows times the change within 5 percent. It is
in two parts because a head wave's sensitivity on a sharp interface
lies on one row of nodes. The march carries the head wave along the
top row of the fast nodes, and a ray must ride that row; a draw of
20 nodes from a model with a block is then decided by whether it
takes a node of that row, so it tests the luck of the draw.
(a) F2's grid alone: 20 nodes drawn with a fixed seed from those the
rows cross (a node of no row moves no time, so a draw from all the
ground tests little).
(b) F6's model (F2's gradient with a block of 2500 m/s): the block's
top row, its 41 nodes, where the head waves run. A ray down a
centred difference across the interface rides the row below and
fails this by a factor of about 7.5 (sect. 3).
R3, a gradient, v = 1000 + 4 z on a 1 m grid: a source and three
receivers on the surface, 200 to 400 m apart; each ray's deepest
node is within 10 percent of the turning depth of the analytic ray,
(v0 / g) (sqrt(1 + (g x / 2 v0)^2) - 1).
R4, rays that cannot reach the source: a pocket of 300 m/s, 10 m
across, between a source and its receivers, and receivers beside a
cliff of 20 m. Every ray ends, the run takes under 10 s, the count
on stderr is the rows the header names failed, each of those is the
straight segment (its weights sum to the straight distance), and the
same bytes come out at 1 and 4 threads. Then a receiver on ground
the march cannot reach, beyond a column of air: its ray stalls on a
flat field and must fail, the count on stderr is 1 and the header
names its row, and its row is the straight segment. (Review Focus 2)

The adjoint of the march (sect. 4), through gradout= and wts=, on F2's
grid with F6's block under hills (elevation 10 + 9 sin(2 pi x / 100) m,
the top 20 m of the grid air), five sources and 40 receivers on the
surface between columns, and four receivers within the start of
their source:
A1, against finite differences: random weights, 30 ground nodes drawn
with a fixed seed, each node's slowness moved by 1e-6 of itself either
way; where the gradient exceeds 1e-3 of its largest value, within 1e-4
of the central difference of the weighted sum of the times, and
elsewhere within 1e-4 of that bound, absolutely. About 3 in 10 ground
nodes lie on the first arrivals' paths, so the draw takes about 9 such
nodes, and 5 at least must be among them.
A2, homogeneity: times are of degree 1 in slowness, so with a unit
weight on one pick and zero on the rest, sum_i s_i dt/ds_i = t within
1e-6 of t, for a pick inside its source's start, one on the far side
of the block and one between; and so for A1's weighted sum.
A3, the rest of the contract: the same bytes at 1 and 4 threads; no air
node takes a gradient; gradout= on the grid's axes; wts= of another
length than the picks, a weight not finite and wts= without gradout=,
refused by their lines before the output exists.

The Fresnel volumes (sect. 6), through fresnel= and frechetout=:
W1, constant 1000 m/s on a 1 m grid, f = 50 Hz, a source and a
receiver 200 m apart on a flat surface. The row is non-zero only
inside the ellipse of semi-axes a = 105 m and b = sqrt(105^2 - 100^2)
= 32.0 m about them, or within one fine cell of it; its half-width at
the midpoint (its deepest node there) is at least 90 percent of b; its
weights sum to 200 m within 1 percent. Then the contract: four
sources and eleven receivers give the same bytes at 1 and 4 threads,
fresnel=0 the bytes of no fresnel=, and fresnel= below zero or
without covout= and frechetout= is refused by its line before the
output exists.

The model's depth (sect. 1), through top_elevation:
Z3, a model of o1 = 0 and top_elevation 100 gives the same time bytes
as the same values on o1 = -100 without the key (today's convention),
for a 1000 m/s gradient and a profile of stations on the surface and
at depth; covout= and gradout= carry the key of the model that has it
and none from the model that has not.

Stations at their elevation on the surface profile (sect. 9), through
surface=:
B1, the band: 500 over 2000 m/s, the interface on the node row 10.4 m
below the profile taking the mean slowness, 0.5 m nodes with one air
row, so the profile lies 0.4 m above the first ground row; a source
and receivers every 2 m to 120 m on it. Within 1 percent of the
two-layer time from 5 m on; beyond the crossover the times less those
of the stations moved to the first ground row within 0.1 ms of 2 h_b
cos(ic) / v1 (h_b = 0.4 m), the march's own error printed beside.
B2, a flat profile through the first ground row, stations on it and
at depth: times, fields, coverage, rows and gradient the bytes of the
grid's own surface, and so the profile as a geometry station table,
shuffled, with an s repeated.
B3, F5's hill with its profile: F5's checks against the path under
the profile, and none of the rays from the flanks and the foot fails.
B5, a profile below a column's first ground node and surface= of
n1 = 3, each refused by its line before the output exists.
B6, a station at a vertex of the profile between two columns, 1 m up
on a 2.5 by 0.5 m grid, above the line between the columns' surfaces:
kept at its elevation, its time within 1 percent of the path in the
ground. The surface is the profile itself (sect. 9).
B7, rays from a source deep in the band: 500 m/s on 2.5 m nodes under
a curved profile, elevation 2.4 + 0.07 (x - 50) + 0.0005 (x - 50)^2 m,
its points every 0.625 m, so the slope is 5 to 9 percent over the
receivers and a chord between two stations lies above the profile; the
source at x = 50 m on it, 2.4 m above its column's first ground node,
and receivers on it 5 to 20 m away on both sides, and so mirrored in
x. Uphill, a column beside the source has its first ground node a row
above the source's, its neighbour toward the source air, so the march's
descent stalls there within the start (sect. 3). No ray fails, by
either solver; the march's times are at least the path in the ground
under the profile less 0.5 percent and at most 12 percent above it (a
station deep in the band takes the time of its first ground node, sect.
9), uphill within 0.5 percent of it, and each row's weights sum to that
path within 0.5 percent; the paths are never earlier than it, and their
rows sum to their times.
B8, refused by its line before the output exists, on 1 m nodes of
1000 m/s: a profile 1.5 m above its columns' first ground nodes (two
air rows), a receiver at a vertex of the profile 0.5 m above the
grid's first row, and a source on a profile 0.5 m above it; a profile
exactly d1 above the first ground nodes runs, its time within 1
percent of the straight line's.

Shortest paths (sect. 10), each case run with solver=paths and with
solver=march beside it:
S1, constant velocity: 1000 m/s on 1 m nodes, five sources each to
the other 40 stations of a 40 m line on the surface: the paths never
early (to 1e-9) and at most 0.5 percent late, the march within 0.4
percent; and a source at a corner of 41 by 41 nodes to every node:
the paths never early and at most 1 / cos(arctan(1/5) / 2) - 1 late,
the bias bound of star=5.
S2, a gradient, v = 500 + 25 z on 0.5 m nodes, S1's line: within 1
percent of (2 / k) asinh(k d / (2 v0)) from 5 m on, both solvers.
S3, two layers, 600 over 2400 m/s at 8 m on 0.5 m nodes, S1's line:
within 1 percent of the direct or the head wave from 5 m on, both
solvers.
S4, a valley, (0, 6), (20, 0), (40, 6), 1000 m/s on 0.25 m nodes with
its profile as surface=: end to end within 1 percent of 2
hypot(20, 6) / 1000, both solvers.
S4b, B3's flank with the paths: B3's checks against the path in the
ground under the profile, no path fails; and a receiver beyond a
column of air, which no path reaches: its path fails and is the
straight segment, its time the field's largest.
S5, a symmetric homogeneous line, sources and receivers on the
surface and between nodes at depth: the paths' times, covout= and
frechetout= the same bytes at 1 and 4 threads and on two runs, and
solver=march the bytes of no solver=.
S6, the rows are the derivative: for three picks through a gradient
with a block, one node of the path (its largest weight) has its
slowness raised by 1e-6 of itself: |dt - row . ds| <= 1e-6 |dt|.
S7, refused by their lines, one line each, before the output exists:
star= 0 and 11, solver= of another name, and order=, r0=, gradout=
and wts= with solver=paths.
S7b, fresnel= with solver=paths, which widens the march's rays,
refused by its line, one line, before the output and covout= exist.
S8, mem=: a grid whose paths need more than mem= is refused before
the edge table is made, the estimate and the budget named, the
process staying far below the estimate; and so run under a budget
above it. (Review Focus 3)
S9, a pocket of air below the surface, 4 by 21 nodes of 0.5 m in 1000
m/s, between stations at its depth: the paths never earlier (1e-9)
than the way around its edge, half a spacing outside its outer nodes
by the nearest-node rule of the air, and within 1 percent of it, with
no row weight on a pocket node; a receiver in the pocket fails, its
row the straight segment and its time the field's largest; the march
within 1 percent of the way around its own obstacle, the box through
the ground nodes next to the pocket, half a spacing wider on every
side, its deviation from the edge printed.
S10, the fill of the air: on a stepped surface over a gradient, with
two sources, every air node of each solver's fieldout= is t_b + k (t_b
- t_{b+1}) of its column's own ground times where t_{b+1} < t_b, and
t_b otherwise, within 1e-12 relative, both branches met.
N1, the pick table of three columns (sect. 11): on S10's stepped
surface, rows of (xs, xr, time) give the bytes of their n1 = 4 form,
the distance |xr - xs|, by either solver: the times, fieldout=,
covout= and frechetout=; the table comes back with n1 = 3, its xs and
xr as they came.

    tests/test_fbtime.py --build build --core <core checkout>
'''
import re
import subprocess
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import Harness                                     # noqa: E402

SPEC   = '(docs/specs/first-arrival-tomography-v1.md sect. 2)'
SPEC10 = '(docs/specs/first-arrival-tomography-v1.md sect. 10)'


def grid(h, name, vel, dz, dx, oz=0.0, ox=0.0):
    '''vel as (nx, nz), numpy order: axis 1 depth, axis 2 distance.'''
    nx, nz = vel.shape
    return h.write(name, vel, axes=[(nz, dz, oz), (nx, dx, ox)])


def run(h, vel, rows, args=(), env=None):
    '''fbtime on a pick table: (the table back, the process).'''
    p   = h.write(f'pk{h.n}.rsf', rows)
    o   = h.out()
    old = h.env
    if env:
        h.env = dict(h.env, **env)
    res   = h.run([f'picks={p}'] + list(args) + [vel, o])
    h.env = old
    if res.returncode != 0:
        return None, res
    return np.asarray(h.read(o).array, 'f8').reshape(rows.shape), res


def gradient_time(xs, zs, xr, zr, v0=1000.0, g=1.0):
    '''the first-arrival time in v = v0 + g z, z depth.'''
    vs = v0 + g * zs
    vr = v0 + g * zr
    r2 = (xr - xs) ** 2 + (zr - zs) ** 2
    return np.arccosh(1 + g * g * r2 / (2 * vs * vr)) / g


def table6(src, rec):
    '''rows (xs, es, xr, er, distance, 0) for every source and receiver,
    elevation the negative of depth.'''
    rows = [(xs, -zs, xr, -zr, abs(xr - xs), 0.0) for xs, zs in src for xr, zr in rec]
    return np.array(rows) + 0.0


def gradient_grid(h, d, name, block=None):
    '''F2's model, 400 by 100 m at spacing d: the path of its grid.'''
    nx  = int(round(400 / d)) + 1
    nz  = int(round(100 / d)) + 1
    xn  = np.arange(nx) * d
    zn  = np.arange(nz) * d
    vel = np.tile(1000.0 + zn, (nx, 1))
    if block is not None:
        x0, x1, z0, z1, vb = block
        vel[np.ix_((xn >= x0) & (xn <= x1), (zn >= z0) & (zn <= z1))] = vb
    return grid(h, name, vel, d, d)


F2_SRC = [(100.0, 0.0), (250.0, 40.0)]
F2_REC = ([(x, 0.0) for x in np.arange(0.0, 401.0, 10.0)]
          + [(x, 80.0) for x in np.arange(0.0, 401.0, 10.0)]
          + [(3.7 + 12.0 * k, 31.3) for k in range(33)])


def f2_errors(h, d, args=()):
    '''F2 at spacing d: (largest relative error beyond 5 nodes, largest
    error in seconds beyond 10 m, the process).'''
    vel  = gradient_grid(h, d, f'f2_{d:g}.rsf')
    rows = table6(F2_SRC, F2_REC)
    got, p = run(h, vel, rows, args)
    if got is None:
        return None, None, p
    xs, zs, xr, zr = rows[:, 0], -rows[:, 1], rows[:, 2], -rows[:, 3]
    r    = np.hypot(xr - xs, zr - zs)
    want = gradient_time(xs, zs, xr, zr)
    rel  = np.abs(got[:, 5] / np.where(want > 0, want, 1) - 1)
    return rel[r > 5 * d].max(), np.abs(got[:, 5] - want)[r > 10.0].max(), p


def f1_constant(h):
    nz, nx, d, v = 81, 241, 2.5, 1500.0
    vel  = grid(h, 'f1.rsf', np.full((nx, nz), v), d, d)
    rec  = [(ix * d, iz * d) for ix in range(nx) for iz in range(nz)]
    rows = table6([(100.0, 0.0)], rec)
    got, p = run(h, vel, rows)
    h.check('F1 runs', got is not None, p.stderr.decode())
    if got is None:
        return
    r   = np.hypot(rows[:, 2] - 100.0, rows[:, 3])
    sel = r > 5 * d
    err = np.abs(got[sel, 5] * v / r[sel] - 1).max()
    h.check('F1 constant velocity within 0.5 percent of r / v beyond 5 nodes', err < 0.005,
            f'{100 * err:.3f} percent')
    print(f'  F1 largest error beyond 5 nodes {100 * err:.3f} percent (0.5)')


def f2_f4_gradient(h):
    e2, a2, p = f2_errors(h, 2.0)
    h.check('F2 runs', e2 is not None, p.stderr.decode())
    if e2 is None:
        return
    h.check('F2 the gradient within 0.5 percent beyond 5 nodes', e2 < 0.005,
            f'{100 * e2:.3f} percent')
    print(f'  F2 largest error beyond 5 nodes {100 * e2:.3f} percent (0.5)')
    ## the start's radius in metres the same on both grids: 12 m
    _, a2, p = f2_errors(h, 2.0, ['r0=6'])
    _, a1, p = f2_errors(h, 1.0, ['r0=12'])
    h.check('F4 runs at 1 m', a1 is not None and a2 is not None, p.stderr.decode())
    if a1 is None or a2 is None:
        return
    h.check('F4 the error beyond 10 m at 1 m below half that at 2 m', a1 < 0.5 * a2,
            f'{1e3 * a1:.4f} ms at 1 m, {1e3 * a2:.4f} ms at 2 m')
    print(f'  F4 largest error beyond 10 m, start of 12 m: {1e3 * a1:.4f} ms at 1 m, '
          f'{1e3 * a2:.4f} ms at 2 m, ratio {a1 / a2:.3f} (0.5)')


def f3_head_wave(h):
    v1, v2, hd, d = 800.0, 2000.0, 20.0, 1.0
    nz, nx = 41, 301
    zn  = np.arange(nz) * d
    s   = np.where(zn < hd, 1 / v1, np.where(zn > hd, 1 / v2, 0.5 / v1 + 0.5 / v2))
    vel = grid(h, 'f3.rsf', np.tile(1 / s, (nx, 1)), d, d)
    xr  = np.arange(nx) * d
    rows = np.stack([np.zeros(nx), xr, xr, np.zeros(nx)], axis=1)
    got, p = run(h, vel, rows)
    h.check('F3 runs', got is not None, p.stderr.decode())
    if got is None:
        return
    ic   = np.arcsin(v1 / v2)
    xc   = 2 * hd * np.sqrt((v2 + v1) / (v2 - v1))
    want = xr / v2 + 2 * hd * np.cos(ic) / v1
    sel  = xr > 1.5 * xc
    err  = np.abs(got[sel, 3] - want[sel]).max()
    h.check('F3 the head wave within 1 ms beyond 1.5 times the crossover', err < 1e-3,
            f'{1e3 * err:.4f} ms')
    print(f'  F3 largest error beyond 1.5 crossovers {1e3 * err:.4f} ms (1)')


def lower_hull_length(px, pe):
    '''the length of the lower convex hull of points sorted by x: the
    shortest path below a polyline surface between its two ends.'''
    hull = []
    for q in zip(px, pe):
        while len(hull) >= 2:
            (ax, ae), (bx, be) = hull[-2], hull[-1]
            if (bx - ax) * (q[1] - ae) - (be - ae) * (q[0] - ax) <= 0:
                hull.pop()
            else:
                break
        hull.append(q)
    hull = np.array(hull)
    return np.hypot(np.diff(hull[:, 0]), np.diff(hull[:, 1])).sum()


def f5_topography(h):
    dx, dz, v = 2.5, 0.5, 1500.0
    nx, nz    = 121, 151
    ox, oz    = 0.0, -45.0
    tan30     = np.tan(np.radians(30.0))
    foot, top = 80.0, 40.0
    peak      = foot + top / tan30
    xn   = ox + dx * np.arange(nx)
    zn   = oz + dz * np.arange(nz)
    elev = np.clip(top - np.abs(xn - peak) * tan30, 0.0, None)
    gnd  = -zn[None, :] <= elev[:, None] + 1e-9
    vel  = grid(h, 'f5.rsf', np.where(gnd, v, 0.0), dz, dx, oz, ox)
    zt   = zn[np.argmax(gnd, axis=1)]
    rows_x = np.abs(np.diff(np.round(zt / dz))).max()
    h.check('F5 the surface rows of neighbouring columns differ by several nodes',
            rows_x >= 2, f'{rows_x}')
    xs   = 30.0
    near = np.array([85.4, 97.9, 110.4, 122.9, 135.4])
    far  = np.array([152.1, 158.6, 164.6, 171.1, 177.9])
    xr   = np.concatenate([near, far])
    h.check('F5 the stations lie between columns', np.all(np.abs(xr / dx - np.round(xr / dx)) > 0.1))
    rows = np.stack([np.full(xr.size, xs), xr, np.abs(xr - xs), np.zeros(xr.size)], axis=1)
    got, p = run(h, vel, rows)
    h.check('F5 runs', got is not None, p.stderr.decode())
    if got is None:
        return
    t   = got[:, 3]
    zr  = np.interp(xr, xn, zt)
    zs  = np.interp(xs, xn, zt)
    ## the same stations given no elevation and given the surface's
    six = np.stack([np.full(xr.size, xs), np.full(xr.size, np.nan), xr, np.full(xr.size, np.nan),
                    np.abs(xr - xs), np.zeros(xr.size)], axis=1)
    put = six.copy()
    put[:, 1] = -zs
    put[:, 3] = -zr
    g6, _ = run(h, vel, six)
    gp, _ = run(h, vel, put)
    h.check('F5 no elevation is the surface interpolated between the columns',
            g6 is not None and gp is not None and np.abs(g6[:, 5] - t).max() < 1e-12
            and np.abs(gp[:, 5] - t).max() < 1e-9,
            'runs failed' if g6 is None or gp is None else
            f'{np.abs(g6[:, 5] - t).max():.3e} {np.abs(gp[:, 5] - t).max():.3e}')
    line = np.hypot(xr - xs, zr - zs) / v
    h.check('F5 every time at least the straight line less 0.5 percent',
            np.all(t >= line * (1 - 0.005)), f'{(t / line - 1).min():.5f}')
    path = []
    for x, z in zip(xr, zr):
        sel = (xn > xs) & (xn < x)
        px  = np.concatenate([[xs], xn[sel], [x]])
        pe  = -np.concatenate([[zs], zt[sel], [z]])
        path.append(lower_hull_length(px, pe) / v)
    path = np.array(path)
    fk   = slice(near.size, None)
    rel  = t[fk] / path[fk] - 1
    h.check('F5 the far flank within 1 percent of the shortest path in the ground',
            np.abs(rel).max() < 0.01, f'{rel}')
    h.check('F5 the far flank at most 0.1 percent shorter than the path in the ground (no air '
            'path)', np.all(t[fk] >= path[fk] * (1 - 0.001)), f'{rel}')
    h.check('F5 the path in the ground is longer than the straight line, so the check bites',
            np.all(path[fk] > line[fk] * 1.002), f'{path[fk] / line[fk] - 1}')
    print(f'  F5 far flank against the path in the ground: {100 * rel.min():+.3f} to '
          f'{100 * rel.max():+.3f} percent (within 1, -0.1 at least); straight-line '
          f'floor {100 * (t / line - 1).min():+.3f} percent (-0.5)')

    ## a source 5 m before the foot: the flank inside its start of r0=6
    ## (15 m) lies behind air from it, so the start must leave it to the march
    xs2  = 75.0
    xf   = np.array([82.5, 85.0, 87.5, 88.7])
    zs2  = np.interp(xs2, xn, zt)
    zf   = np.interp(xf, xn, zt)
    rows = np.stack([np.full(xf.size, xs2), xf, xf - xs2, np.zeros(xf.size)], axis=1)
    got, p = run(h, vel, rows)
    h.check('F5 a source at the foot runs', got is not None, p.stderr.decode())
    if got is None:
        return
    t2    = got[:, 3]
    line2 = np.hypot(xf - xs2, zf - zs2) / v
    path2 = []
    for x, z in zip(xf, zf):
        sel = (xn > xs2) & (xn < x)
        path2.append(lower_hull_length(np.concatenate([[xs2], xn[sel], [x]]),
                                       -np.concatenate([[zs2], zt[sel], [z]])) / v)
    path2 = np.array(path2)
    h.check('F5 the stations at the foot lie inside the start', np.all(line2 * v < 6 * dx),
            f'{line2 * v}')
    h.check('F5 at the foot never shorter than the path in the ground (no start across the air)',
            np.all(t2 >= path2), f'{t2 / path2 - 1}')
    h.check('F5 at the foot later than the straight line by 3 percent or more',
            np.all(t2 >= 1.03 * line2), f'{t2 / line2 - 1}')
    print(f'  F5 at the foot, inside the start: against the path in the ground '
          f'{100 * (t2 / path2 - 1).min():+.3f} to {100 * (t2 / path2 - 1).max():+.3f} percent '
          f'(never below 0); against the straight line {100 * (t2 / line2 - 1).min():+.3f} '
          f'percent (3 or more)')


def f6_reciprocity(h):
    vel   = gradient_grid(h, 2.0, 'f6.rsf', block=(160.0, 240.0, 30.0, 60.0, 2500.0))
    pairs = [((40.0, 0.0), (360.0, 0.0)), ((40.0, 0.0), (300.5, 71.3)),
             ((200.3, 0.0), (130.0, 90.0)), ((10.0, 20.0), (390.0, 50.0)),
             ((150.0, 0.0), (250.0, 0.0))]
    rows = []
    for a, b in pairs:
        rows += [table6([a], [b])[0], table6([b], [a])[0]]
    rows = np.array(rows)
    got, p = run(h, vel, rows)
    h.check('F6 runs', got is not None, p.stderr.decode())
    if got is None:
        return
    ab  = got[0::2, 5]
    ba  = got[1::2, 5]
    err = np.abs(ab / ba - 1).max()
    h.check('F6 reciprocity within 0.3 percent', err < 0.003, f'{100 * err:.4f} percent')
    print(f'  F6 largest change on swapping {100 * err:.4f} percent (0.3)')


def f7_refusals(h):
    def refused(name, vel, rows, line, args=()):
        p0  = h.write(f'r{h.n}.rsf', rows)
        o   = h.out()
        p   = h.run([f'picks={p0}'] + list(args) + [vel, o])
        err = p.stderr.decode()
        h.check(f'F7 {name}: refused by its line', p.returncode == 1 and line in err, err)
        h.check(f'F7 {name}: before the output exists', not h.exists(o))

    flat = np.full((41, 11), 1000.0)
    vel  = grid(h, 'f7.rsf', flat, 1.0, 1.0)
    ok   = np.array([[0.0, 20.0, 20.0, 0.0]])
    refused('station outside x', vel, np.array([[0.0, 60.0, 60.0, 0.0]]),
            f"fbtime: the receiver of row 1, at x = 60 m, lies outside the grid's x range, "
            f"0 to 40 m {SPEC}")
    refused('station in the air', vel, np.array([[0.0, 0.0, 20.0, 1.0, 20.0, 0.0]]),
            f'fbtime: the receiver of row 1, at x = 20 m and elevation 1 m, is in the air: '
            f'the surface there is at elevation 0 m {SPEC}')
    hole = flat.copy()
    hole[25:31, :] = np.nan
    refused('column with no ground', grid(h, 'f7h.rsf', hole, 1.0, 1.0),
            np.array([[0.0, 27.5, 27.5, 0.0]]),
            f'fbtime: the receiver of row 1, at x = 27.5 m, has no ground in its column {SPEC}')
    refused('n1 = 5', vel, np.zeros((2, 5)),
            f'fbtime: the picks are n1 = 3 (xs, xr, time), 4 (xs, xr, distance, time), 6 (xs, '
            f'es, xr, er, distance, time) or 7 (the same and the time\'s uncertainty), not n1 = '
            f'5 {SPEC}')
    refused('a grid with no ground', grid(h, 'f7a.rsf', np.zeros((41, 11)), 1.0, 1.0), ok,
            f'fbtime: the velocity grid has no ground: no node is finite and above air=0 {SPEC}')
    for args in (['order=3'], ['r0=0.5']):
        refused(' '.join(args), vel, ok, f'fbtime: order= is 1 or 2, and r0= at least 1 {SPEC}',
                args)
    refused('air=-1', vel, ok, f'fbtime: air= is 0 or more and finite, so that every ground '
            f'node has a velocity above zero {SPEC}', ['air=-1'])


def f8_contract(h):
    vel  = gradient_grid(h, 2.0, 'f8.rsf')
    src  = [(250.0, 40.0), (100.0, 0.0)]
    rec  = [(x, z) for x in (0.0, 50.0, 120.0, 400.0) for z in (0.0, 20.0, 100.0)]
    rows = table6(src, rec)
    outs = {}
    for nt in ('1', '4'):
        p0  = h.write(f'pk{h.n}.rsf', rows)
        o   = h.out()
        f   = f'field{h.n}.rsf'
        old = h.env
        h.env = dict(h.env, OMP_NUM_THREADS=nt)
        p     = h.run([f'picks={p0}', f'fieldout={f}', vel, o])
        h.env = old
        h.check(f'F8 runs on {nt} thread', p.returncode == 0, p.stderr.decode())
        if p.returncode != 0:
            return
        outs[nt] = (np.asarray(h.read(o).array, 'f8').reshape(rows.shape),
                    np.asarray(h.read(f).array, 'f8'))
    got, fld = outs['1']
    h.check('F8 the same bytes at 1 and 4 threads',
            np.array_equal(got, outs['4'][0]) and np.array_equal(fld, outs['4'][1]))
    hd = h.header(f'field{h.n}.rsf')
    h.check('F8 fieldout= is (nz, nx, sources)', fld.shape == (2, 201, 51)
            and 'n1=51' in hd and 'n2=201' in hd and 'n3=2' in hd, f'{fld.shape} {hd}')
    at = np.array([fld[k, int(round(xr / 2)), int(round(zr / 2))]
                   for k in range(2) for xr, zr in rec])
    h.check('F8 the fields at the nodes are the table, sources in first appearance',
            np.array_equal(at, got[:, 5]), f'{np.abs(at - got[:, 5]).max()}')
    h.check('F8 the other columns kept', np.array_equal(got[:, :5], rows[:, :5]))
    seven = np.concatenate([rows, np.full((rows.shape[0], 1), 0.002)], axis=1)
    seven = seven[::-1].astype('f4')
    g7, p = run(h, vel, seven)
    hd    = h.header(f'out{h.n}.rsf')
    h.check('F8 n1 = 7 float in, float out', g7 is not None and 'native_float' in hd,
            p.stderr.decode() + hd)
    if g7 is None:
        return
    h.check('F8 n1 = 7 only the time changed, rows in order',
            np.array_equal(g7[:, [0, 1, 2, 3, 4, 6]], seven[:, [0, 1, 2, 3, 4, 6]].astype('f8'))
            and np.abs(g7[:, 5] - got[::-1, 5]).max() < 1e-6,
            f'{np.abs(g7[:, 5] - got[::-1, 5]).max()}')


def rays(h, vel, rows, args=(), env=None):
    '''fbtime with covout= and frechetout=: None when it fails, else the
    table, the coverage as (nx, nz), the triplets as (k, 3), each row's
    weights summed, the rows the header names failed, the count on
    stderr, the process and the seconds it took.'''
    p   = h.write(f'pk{h.n}.rsf', rows)
    o   = h.out()
    cv  = f'cov{h.n}.rsf'
    fr  = f'frechet{h.n}.rsf'
    old = h.env
    if env:
        h.env = dict(h.env, **env)
    t0    = time.perf_counter()
    res   = h.run([f'picks={p}', f'covout={cv}', f'frechetout={fr}'] + list(args) + [vel, o])
    sec   = time.perf_counter() - t0
    h.env = old
    err   = res.stderr.decode()
    if res.returncode != 0:
        return SimpleNamespace(ok=False, proc=res, err=err)
    tab  = np.asarray(h.read(o).array, 'f8').reshape(rows.shape)
    cov  = np.asarray(h.read(cv).array, 'f8')
    tri  = np.asarray(h.read(fr).array, 'f8').reshape(-1, 3)
    hd   = h.header(fr)
    m    = re.search(r'fbtime_failed="([^"]*)"', hd)
    fail = None if m is None else [int(v) for v in m.group(1).split(',') if v]
    m    = re.search(r'fbtime: (\d+) of (\d+) rays failed', err)
    nf   = None if m is None else int(m.group(1))
    tot  = np.bincount(tri[:, 0].astype(int), weights=tri[:, 2], minlength=rows.shape[0])
    return SimpleNamespace(ok=True, tab=tab, cov=cov, tri=tri, tot=tot, fail=fail, nf=nf,
                           proc=res, err=err, sec=sec, cvpath=cv, frpath=fr)


def r1_constant(h):
    nz, nx, d, v = 41, 161, 2.5, 1500.0
    vel = grid(h, 'r1.rsf', np.full((nx, nz), v), d, d)
    src = [(100.0, 0.0), (270.3, 47.9)]
    rec = ([(x, 0.0) for x in np.arange(3.1, 400.0, 13.0)]
           + [(x, 31.3) for x in np.arange(7.7, 400.0, 29.0)]
           + [(x, 100.0) for x in np.arange(0.0, 401.0, 50.0)])
    rows = table6(src, rec)
    r    = rays(h, vel, rows)
    h.check('R1 runs', r.ok, r.err)
    if not r.ok:
        return
    dist = np.hypot(rows[:, 2] - rows[:, 0], rows[:, 3] - rows[:, 1])
    rel  = np.abs(r.tot / dist - 1)
    h.check('R1 every row sums to the source-receiver distance within 0.1 percent',
            rel.max() < 1e-3, f'{100 * rel.max():.4f} percent')
    h.check('R1 no ray fails in a constant medium', r.nf == 0 and r.fail == [],
            f'{r.nf} {r.fail} {r.err}')
    want = np.bincount(r.tri[:, 1].astype(int), weights=r.tri[:, 2], minlength=nx * nz)
    h.check('R1 covout= is the rows summed per node, (nz, nx)',
            r.cov.shape == (nx, nz) and np.abs(r.cov.ravel() - want).max() < 1e-9 * want.max(),
            f'{r.cov.shape}')
    hd = h.header(r.cvpath)
    h.check('R1 covout= has the grid\'s axes', 'n1=41' in hd and 'n2=161' in hd
            and 'd1=2.5' in hd, hd)
    print(f'  R1 largest error of a row\'s length {100 * rel.max():.4f} percent (0.1)')


def r2_case(h, name, block, nodes):
    '''R2 on F2's grid (block: F6's block of 2500 m/s in it): the nodes
    nodes(rows, xn, zn) picks have their slowness raised by 1e-4 of
    itself, and the change of the times summed over the picks is held
    to the rows times the change.'''
    d  = 2.0
    nx = int(round(400 / d)) + 1
    nz = int(round(100 / d)) + 1
    xn = np.arange(nx) * d
    zn = np.arange(nz) * d
    vel = np.tile(1000.0 + zn, (nx, 1))
    if block:
        vel[np.ix_((xn >= 160.0) & (xn <= 240.0), (zn >= 30.0) & (zn <= 60.0))] = 2500.0
    v0   = grid(h, f'r2{name}.rsf', vel, d, d)
    src  = [(x, 0.0) for x in (20.0, 110.0, 200.0, 290.0, 380.0)]
    rec  = [(x, 0.0) for x in np.arange(5.0, 400.0, 10.0)]
    rows = table6(src, rec)
    r    = rays(h, v0, rows)
    h.check(f'R2{name} runs', r.ok, r.err)
    if not r.ok:
        return
    pick = nodes(r, nx, nz, xn)
    slo  = 1.0 / vel
    ds   = np.zeros(nx * nz)
    ds[pick] = 1e-4 * slo.ravel()[pick]
    s2   = slo.ravel() + ds
    v1   = grid(h, f'r2{name}p.rsf', (1.0 / s2).reshape(nx, nz), d, d)
    got, p = run(h, v1, rows)
    h.check(f'R2{name} runs perturbed', got is not None, p.stderr.decode())
    if got is None:
        return
    fd   = got[:, 5] - r.tab[:, 5]
    pred = np.bincount(r.tri[:, 0].astype(int), weights=r.tri[:, 2] * ds[r.tri[:, 1].astype(int)],
                       minlength=rows.shape[0])
    rel  = fd.sum() / pred.sum() - 1
    h.check(f'R2{name} the summed change of the times within 5 percent of the rows times the '
            f'change', abs(rel) < 0.05, f'{fd.sum():.6e} s against {pred.sum():.6e} s')
    h.check(f'R2{name} the change is well above round-off',
            abs(fd.sum()) > 1e6 * 2.2e-16 * r.tab[:, 5].max(), f'{fd.sum():.3e}')
    print(f'  R2{name} {pick.size} nodes: summed change {fd.sum():.6e} s, rows {pred.sum():.6e} s, '
          f'{100 * rel:+.3f} percent (5); picks moved {np.count_nonzero(pred)} of {rows.shape[0]}')


def r2_frechet(h):
    ## (a) 20 nodes the rows cross, drawn with a fixed seed, F2 alone
    def drawn(r, nx, nz, xn):
        hit = np.unique(r.tri[:, 1].astype(int))
        return np.random.default_rng(20261227).choice(hit, size=20, replace=False)

    ## (b) the block's top row, where the head waves run
    def top_row(r, nx, nz, xn):
        return np.array([ix * nz + 15 for ix in range(nx) if 160.0 <= xn[ix] <= 240.0])

    r2_case(h, 'a', False, drawn)
    r2_case(h, 'b', True, top_row)


def r3_turning(h):
    d, v0, g = 1.0, 1000.0, 4.0
    nx, nz   = 501, 101
    zn   = np.arange(nz) * d
    vel  = grid(h, 'r3.rsf', np.tile(v0 + g * zn, (nx, 1)), d, d)
    xs   = 50.0
    xr   = np.array([250.0, 350.0, 450.0])
    rows = np.stack([np.full(xr.size, xs), xr, xr - xs, np.zeros(xr.size)], axis=1)
    r    = rays(h, vel, rows)
    h.check('R3 runs', r.ok, r.err)
    if not r.ok:
        return
    x    = xr - xs
    zmax = v0 / g * (np.sqrt(1 + (g * x / (2 * v0)) ** 2) - 1)
    deep = np.array([(r.tri[r.tri[:, 0] == k, 1].astype(int) % nz).max() * d
                     for k in range(xr.size)])
    rel  = deep / zmax - 1
    h.check('R3 each ray\'s deepest node within 10 percent of the turning depth',
            np.all(np.abs(rel) < 0.1), f'{deep} against {zmax}')
    print(f'  R3 deepest nodes {deep} m against turning depths {np.round(zmax, 2)} m, '
          f'{np.round(100 * rel, 2)} percent (10)')


def r4_failures(h):
    d, v   = 1.0, 1500.0
    nx, nz = 201, 61
    xn  = np.arange(nx) * d
    zn  = np.arange(nz) * d
    vel = np.full((nx, nz), v)
    ## a cliff of 20 m between x = 139 and 140, the plain below it
    vel[xn >= 140.0, :20] = 0.0
    ## the slow pocket, 10 m across, between the first source and its receivers
    vel[np.ix_((xn >= 50.0) & (xn <= 60.0), (zn >= 5.0) & (zn <= 15.0))] = 300.0
    vp   = grid(h, 'r4.rsf', vel, d, d)
    src  = [20.0, 185.0]
    rec  = np.concatenate([np.arange(62.5, 80.0, 1.0), [55.5], np.arange(90.5, 139.0, 6.0),
                           [137.3, 138.2, 138.9, 140.2, 140.8, 141.9],
                           np.arange(150.5, 200.0, 7.0)])
    rows = np.array([(s, x, abs(x - s), 0.0) for s in src for x in rec if abs(x - s) > 1.0])
    outs = {}
    for nt in ('1', '4'):
        r = rays(h, vp, rows, env={'OMP_NUM_THREADS': nt})
        h.check(f'R4 every ray ends on {nt} thread', r.ok, r.err)
        if not r.ok:
            return
        outs[nt] = r
    r = outs['4']
    h.check('R4 the run takes under 10 s', r.sec < 10.0, f'{r.sec:.2f} s')
    h.check('R4 the stderr count is the rows the header names failed',
            r.nf is not None and r.fail is not None and r.nf == len(r.fail), f'{r.nf} {r.fail}')
    if r.fail:
        k    = np.array(r.fail)
        zs   = np.where(rows[:, 0] >= 140.0, 20.0, 0.0)
        zr   = np.interp(rows[:, 1], xn, np.where(xn >= 140.0, 20.0, 0.0))
        line = np.hypot(rows[:, 1] - rows[:, 0], zr - zs)
        h.check('R4 each failed row is the straight segment',
                np.abs(r.tot[k] / line[k] - 1).max() < 1e-9, f'{r.tot[k]} {line[k]}')
    h.check('R4 every row holds weight and every weight is finite and above zero',
            np.all(r.tot > 0) and np.all(np.isfinite(r.tri[:, 2])) and np.all(r.tri[:, 2] > 0))
    a, b = outs['1'], outs['4']
    h.check('R4 the same bytes at 1 and 4 threads',
            np.array_equal(a.tab, b.tab) and np.array_equal(a.cov, b.cov)
            and np.array_equal(a.tri, b.tri) and a.fail == b.fail)
    print(f'  R4 {r.nf} of {rows.shape[0]} rays failed, rows {r.fail}; the run took '
          f'{r.sec:.2f} s (10)')

    ## a receiver on ground the march cannot reach, beyond a column of
    ## air: its field is the largest time everywhere about it, so its
    ## ray stalls, which no correct ray avoids
    gap = np.full((61, 21), v)
    gap[30, :] = 0.0
    vg  = grid(h, 'r4g.rsf', gap, d, d)
    gr  = np.array([[10.3, 20.6, 10.3, 0.0], [10.3, 45.7, 35.4, 0.0]])
    q   = rays(h, vg, gr)
    h.check('R4 a ray to unreachable ground ends', q.ok, q.err)
    if not q.ok:
        return
    h.check('R4 the ray to unreachable ground fails, and only it; the stderr count is the rows '
            'the header names failed', q.fail == [1] and q.nf == 1, f'{q.nf} {q.fail}')
    h.check('R4 its row is the straight segment', abs(q.tot[1] / 35.4 - 1) < 1e-9,
            f'{q.tot[1]}')
    print(f'  R4 unreachable ground: {q.nf} of 2 rays failed, rows {q.fail}, its row '
          f'{q.tot[1]:.6f} m against the straight 35.4 m')


def adjoint_model():
    '''A1 to A3's model: F2's gradient and F6's block under hills, on
    201 by 61 nodes at 2 m from elevation 20 m down. (vel as (nx, nz),
    the ground as (nx, nz), the picks as n1 = 4 rows.)'''
    d      = 2.0
    nx, nz = 201, 61
    oz     = -20.0
    xn   = np.arange(nx) * d
    zn   = oz + np.arange(nz) * d
    vel  = np.tile(1000.0 + zn, (nx, 1))
    vel[np.ix_((xn >= 160.0) & (xn <= 240.0), (zn >= 30.0) & (zn <= 60.0))] = 2500.0
    elev = 10.0 + 9.0 * np.sin(2 * np.pi * xn / 100.0)
    gnd  = -zn[None, :] <= elev[:, None] + 1e-9
    vel  = np.where(gnd, vel, 0.0)
    src  = (20.0, 110.0, 200.0, 290.0, 380.0)
    rec  = 5.7 + 10.0 * np.arange(40)
    near = [(20.0, 24.3), (110.0, 103.9), (200.0, 205.7), (290.0, 281.1)]
    rows = [(s, x, abs(x - s), 0.0) for s in src for x in rec] + [(s, x, abs(x - s), 0.0)
                                                                  for s, x in near]
    return vel, gnd, np.array(rows)


def gradout(h, vel, rows, wts=None, env=None):
    '''fbtime with gradout= (and wts= when given): (the table, the
    gradient as (nx, nz), the process), or (None, None, the process).'''
    p    = h.write(f'pk{h.n}.rsf', rows)
    o    = h.out()
    g    = f'grad{h.n}.rsf'
    args = [f'picks={p}', f'gradout={g}']
    if wts is not None:
        args.append(f'wts={h.write(f"wt{h.n}.rsf", wts)}')
    old = h.env
    if env:
        h.env = dict(h.env, **env)
    res   = h.run(args + [vel, o])
    h.env = old
    if res.returncode != 0:
        return None, None, res
    tab = np.asarray(h.read(o).array, 'f8').reshape(rows.shape)
    return tab, np.asarray(h.read(g).array, 'f8'), res


def a1_a3_adjoint(h):
    vel, gnd, rows = adjoint_model()
    nx, nz = vel.shape
    vp   = grid(h, 'a1.rsf', vel, 2.0, 2.0, -20.0)
    slo  = np.where(gnd, 1.0 / np.where(gnd, vel, 1.0), 0.0)
    rng  = np.random.default_rng(20261227)
    wts  = rng.uniform(0.5, 1.5, rows.shape[0])
    tab, grad, p = gradout(h, vp, rows, wts, env={'OMP_NUM_THREADS': '1'})
    h.check('A1 runs', tab is not None, p.stderr.decode())
    if tab is None:
        return
    h.check('A1 gradout= is the grid\'s shape', grad.shape == (nx, nz), f'{grad.shape}')
    if grad.shape != (nx, nz):
        return
    gmax = np.abs(grad).max()

    ## A1: central differences of the weighted sum, 30 ground nodes
    pick = rng.choice(np.flatnonzero(gnd.ravel()), size=30, replace=False)
    fd   = np.zeros(pick.size)
    for k, node in enumerate(pick):
        tot, sn = [], []
        for sgn in (1.0, -1.0):
            s2 = slo.ravel().copy()
            s2[node] *= 1.0 + sgn * 1e-6
            v2 = np.where(gnd.ravel(), 1.0 / np.where(gnd.ravel(), s2, 1.0), 0.0)
            sn.append(1.0 / v2[node])
            got, q = run(h, grid(h, f'a1p{k}_{int(sgn > 0)}.rsf', v2.reshape(nx, nz), 2.0, 2.0,
                                 -20.0), rows)
            if got is None:
                h.check(f'A1 runs perturbed at node {node}', False, q.stderr.decode())
                return
            tot.append((wts * got[:, 3]).sum())
        fd[k] = (tot[0] - tot[1]) / (sn[0] - sn[1])
    ad   = grad.ravel()[pick]
    big  = np.abs(ad) > 1e-3 * gmax
    rel  = np.abs(fd[big] / ad[big] - 1)
    rest = np.abs(fd[~big] - ad[~big])
    ## about 3 in 10 ground nodes lie on the first arrivals' paths, so a
    ## draw of 30 takes about 9 of them; the rest are held absolutely
    h.check('A1 enough of the drawn nodes carry a gradient above 1e-3 of the largest',
            big.sum() >= 5, f'{big.sum()} of {pick.size}')
    h.check('A1 the gradient within 1e-4 of the central differences where it exceeds 1e-3 '
            'of its largest', big.any() and rel.max() < 1e-4,
            f'{rel.max() if big.any() else None} at {pick[big][np.argmax(rel)] if big.any() else None}')
    h.check('A1 elsewhere within 1e-4 of 1e-3 of the largest, absolutely',
            rest.size == 0 or rest.max() < 1e-7 * gmax, f'{rest.max():.3e} m')
    print(f'  A1 {big.sum()} of {pick.size} nodes above 1e-3 of the largest gradient '
          f'({gmax:.4g} m): largest relative error {rel.max():.3e} (1e-4), median '
          f'{np.median(rel):.3e}; the other {(~big).sum()}: largest difference '
          f'{rest.max() if rest.size else 0.0:.3e} m ({1e-7 * gmax:.3e})')

    ## A2: sum_i s_i dt/ds_i = t, one pick at a time and the weighted sum
    tot  = (wts * tab[:, 3]).sum()
    hom  = abs((slo * grad).sum() / tot - 1)
    h.check('A2 the weighted sum is homogeneous of degree 1 in slowness within 1e-6', hom < 1e-6,
            f'{hom:.3e}')
    one  = {'inside the start': rows.shape[0] - 2, 'beyond the block': 40 + 33,
            'at 34 m': 40 + 7}
    errs = []
    for name, k in one.items():
        w1    = np.zeros(rows.shape[0])
        w1[k] = 1.0
        t1, g1, q = gradout(h, vp, rows, w1)
        h.check(f'A2 runs, a pick {name}', t1 is not None, q.stderr.decode())
        if t1 is None:
            return
        e1 = abs((slo * g1).sum() / t1[k, 3] - 1)
        errs.append(e1)
        h.check(f'A2 sum s dt/ds = t within 1e-6, a pick {name}', e1 < 1e-6,
                f'{(slo * g1).sum():.12e} against {t1[k, 3]:.12e}')
    print(f'  A2 |sum s dt/ds / t - 1|: weighted sum {hom:.3e}, single picks '
          f'{", ".join(f"{e:.3e}" for e in errs)} (1e-6)')

    ## A3: threads, the air, the axes, the refusals
    t4, g4, q = gradout(h, vp, rows, wts, env={'OMP_NUM_THREADS': '4'})
    h.check('A3 the same bytes at 1 and 4 threads', t4 is not None and np.array_equal(t4, tab)
            and np.array_equal(g4, grad), q.stderr.decode())
    h.check('A3 no air node takes a gradient', np.all(grad[~gnd] == 0.0))
    hd = h.header(f'grad{h.n}.rsf')
    h.check('A3 gradout= on the grid\'s axes, in metres', 'n1=61' in hd and 'n2=201' in hd
            and 'o1=-20' in hd and 'fbtime_unit="m"' in hd, hd)
    spec4 = '(docs/specs/first-arrival-tomography-v1.md sect. 4)'
    wnan  = wts.copy()
    wnan[6] = np.nan
    for name, w, extra, line in (
            ('wts= of another length', wts[:-1], [f'gradout=g{h.n}.rsf'],
             f'fbtime: wts= holds {rows.shape[0] - 1} values, where picks= has '
             f'{rows.shape[0]} picks {spec4}'),
            ('a weight not finite', wnan, [f'gradout=g{h.n}.rsf'],
             f'fbtime: the weight of row 7 in wts= is nan, not finite {spec4}'),
            ('wts= without gradout=', wts, [],
             f'fbtime: wts= weights the picks of gradout=, which must be given too {spec4}')):
        p0  = h.write(f'pk{h.n}.rsf', rows)
        pw  = h.write(f'wt{h.n}.rsf', w)
        o   = h.out()
        res = h.run([f'picks={p0}', f'wts={pw}'] + extra + [vp, o])
        err = res.stderr.decode()
        h.check(f'A3 {name}: refused by its line', res.returncode == 1 and line in err, err)
        h.check(f'A3 {name}: before the output exists', not h.exists(o))


def w1_fresnel(h):
    d, v, f = 1.0, 1000.0, 50.0
    nx, nz  = 401, 61
    vel  = grid(h, 'w1.rsf', np.full((nx, nz), v), d, d)
    xs, xr = 100.0, 300.0
    rows = np.array([[xs, xr, xr - xs, 0.0]])
    r    = rays(h, vel, rows, [f'fresnel={f:g}'])
    h.check('W1 runs', r.ok, r.err)
    if not r.ok:
        return
    a  = 0.5 * (xr - xs + v / (2 * f))
    b  = np.sqrt(a * a - (0.5 * (xr - xs)) ** 2)
    nd = r.tri[:, 1].astype(int)
    px = (nd // nz) * d
    pz = (nd % nz) * d
    wt = r.tri[:, 2]
    ## each node with weight against the ellipse: its distance outside it
    ell = ((px - 0.5 * (xs + xr)) / a) ** 2 + (pz / b) ** 2
    out = ell > 1.0
    th  = np.linspace(0.0, 2 * np.pi, 200001)
    ex  = 0.5 * (xs + xr) + a * np.cos(th)
    ez  = b * np.sin(th)
    far = np.array([np.hypot(ex - x, ez - z).min() for x, z in zip(px[out], pz[out])])
    worst = far.max() if far.size else 0.0
    h.check('W1 the semi-axes are 105 m and 32.0 m', abs(a - 105.0) < 1e-12
            and abs(b - 32.0156) < 1e-4, f'{a} {b}')
    h.check('W1 the row is non-zero only inside the ellipse or within one fine cell of it',
            np.all(wt > 0.0) and worst <= d, f'{out.sum()} nodes outside, the furthest {worst:.3f} m')
    mid  = pz[(px == 0.5 * (xs + xr)) & (wt > 0.0)]
    half = mid.max() if mid.size else 0.0
    h.check('W1 its half-width at the midpoint at least 90 percent of b', half >= 0.9 * b,
            f'{half} m against b = {b:.3f} m')
    h.check('W1 its weights sum to 200 m within 1 percent', abs(r.tot[0] / 200.0 - 1) < 0.01,
            f'{r.tot[0]:.6f} m')
    h.check('W1 the ray did not fail', r.nf == 0 and r.fail == [], f'{r.nf} {r.fail}')
    print(f'  W1 {nd.size} nodes, {out.sum()} of them outside the ellipse, the furthest '
          f'{worst:.3f} m out (one cell, {d:g} m); half-width at the midpoint {half:g} m, '
          f'{100 * half / b:.1f} percent of b = {b:.3f} m (90); weights sum {r.tot[0]:.4f} m '
          f'(200 within 1 percent)')

    ## the contract: threads, fresnel=0, the refusals
    src  = [(x, 0.0) for x in (50.0, 150.0, 250.0, 350.0)]
    rec  = [(x, 0.0) for x in np.arange(10.5, 400.0, 40.0)]
    many = table6(src, rec)
    outs = {}
    for nt in ('1', '4'):
        outs[nt] = rays(h, vel, many, ['fresnel=50'], env={'OMP_NUM_THREADS': nt})
        h.check(f'W1 four sources run on {nt} thread', outs[nt].ok, outs[nt].err)
        if not outs[nt].ok:
            return
    p, q = outs['1'], outs['4']
    h.check('W1 the same bytes at 1 and 4 threads',
            np.array_equal(p.tab, q.tab) and np.array_equal(p.cov, q.cov)
            and np.array_equal(p.tri, q.tri))
    z0, z1 = rays(h, vel, many), rays(h, vel, many, ['fresnel=0'])
    h.check('W1 fresnel=0 gives the bytes of no fresnel=', z0.ok and z1.ok
            and np.array_equal(z0.tab, z1.tab) and np.array_equal(z0.cov, z1.cov)
            and np.array_equal(z0.tri, z1.tri), z1.err)
    spec6 = '(docs/specs/first-arrival-tomography-v1.md sect. 6)'
    for name, extra, line in (
            ('fresnel= below zero', ['fresnel=-1', f'covout=c{h.n}.rsf'],
             f'fbtime: fresnel= is 0, the thin rays, or a frequency above zero in Hz {spec6}'),
            ('fresnel= without covout= or frechetout=', ['fresnel=50'],
             f'fbtime: fresnel= widens the rows of covout= and frechetout=, one of which must be '
             f'given too {spec6}')):
        p0  = h.write(f'pk{h.n}.rsf', rows)
        o   = h.out()
        res = h.run([f'picks={p0}'] + extra + [vel, o])
        err = res.stderr.decode()
        h.check(f'W1 {name}: refused by its line', res.returncode == 1 and line in err, err)
        h.check(f'W1 {name}: before the output exists', not h.exists(o))


def z3_top_elevation(h):
    nz, nx, d = 81, 161, 2.5
    vel  = np.tile(1000.0 + 2.0 * d * np.arange(nz), (nx, 1))
    va   = h.write('z3a.rsf', vel, axes=[(nz, d, -100.0), (nx, d, 0.0)])
    vb   = h.write('z3b.rsf', vel, axes=[(nz, d, 0.0), (nx, d, 0.0)], keys={'top_elevation': 100.0})
    src  = [(100.0, 100.0), (250.0, 60.0)]
    rec  = [(x, 100.0) for x in np.arange(0.0, 401.0, 20.0)] + [(x, 40.0) for x in np.arange(0.0, 401.0, 50.0)]
    rows = np.array([(xs, es, xr, er, abs(xr - xs), 0.0) for xs, es in src for xr, er in rec]) + 0.0
    got  = {}
    for k, v in (('a', va), ('b', vb)):
        cv, gr = f'z3c{k}.rsf', f'z3g{k}.rsf'
        wt     = h.write(f'z3w{k}.rsf', np.ones(len(rows)))
        got[k], p = run(h, v, rows, [f'covout={cv}', f'gradout={gr}', f'wts={wt}'])
        h.check(f'Z3 runs on model {k}', got[k] is not None, p.stderr.decode())
        if got[k] is None:
            return
    h.check('Z3 times are the same bytes in the two conventions', got['a'].tobytes() == got['b'].tobytes())
    h.check('Z3 the times are not zero', np.all(got['a'][rows[:, 4] > 0.0, 5] > 0.0))
    for k, key in (('a', False), ('b', True)):
        for o in (f'z3c{k}.rsf', f'z3g{k}.rsf'):
            hd = h.header(o)
            h.check(f'Z3 {o} carries top_elevation only when the model has it',
                    ('top_elevation=100' in hd) == key, hd)
    h.check('Z3 the two conventions give the same covout= and gradout= data',
            all(np.asarray(h.read(f'z3{q}a.rsf').array).tobytes() ==
                np.asarray(h.read(f'z3{q}b.rsf').array).tobytes() for q in 'cg'))

def b1_band(h):
    '''B1, the band: stations on the profile 0.4 m above the first ground
    row, against the same stations moved to that row.'''
    v1, v2, hi, d = 500.0, 2000.0, 10.4, 0.5
    ox, oz    = -5.0, -0.1
    nx, nz    = 261, 41
    zn  = oz + d * np.arange(nz)
    s   = np.where(zn < hi - 1e-9, 1 / v1, np.where(zn > hi + 1e-9, 1 / v2, 0.5 / v1 + 0.5 / v2))
    vel = grid(h, 'b1.rsf', np.tile(np.where(zn >= 0.0, 1 / s, 0.0), (nx, 1)), d, d, oz, ox)
    sf  = h.write('b1s.rsf', np.array([[-5.0, 0.0], [125.0, 0.0]]))
    xr  = np.arange(0.0, 120.1, 2.0)
    six = np.stack([0 * xr, 0 * xr, xr, 0 * xr, xr, 0 * xr], axis=1)
    got, p = run(h, vel, six, [f'surface={sf}'])
    mvd, q = run(h, vel, np.stack([0 * xr, xr, xr, 0 * xr], axis=1))
    h.check('B1 runs, on the profile and moved', got is not None and mvd is not None,
            p.stderr.decode() + q.stderr.decode())
    if got is None or mvd is None:
        return
    tp, tm = got[:, 5], mvd[:, 3]
    ic   = np.arcsin(v1 / v2)
    ref  = np.minimum(xr / v1, xr / v2 + 2 * hi * np.cos(ic) / v1)
    xc   = 2 * hi * np.sqrt((v2 + v1) / (v2 - v1))
    sel  = xr >= 5.0
    bey  = xr > xc
    err  = np.abs(tp[sel] / ref[sel] - 1).max()
    want = 2 * 0.4 * np.cos(ic) / v1
    dif  = np.mean(tp[bey] - tm[bey])
    h.check('B1 within 1 percent of the two-layer time from 5 m on', err <= 0.01,
            f'{100 * err:.3f} percent')
    h.check('B1 the band beyond the crossover is 2 h_b cos(ic) / v1 later than the first ground '
            'row, within 0.1 ms', abs(dif - want) <= 1e-4, f'{1e3 * dif:.4f} against {1e3 * want:.4f} ms')
    print(f'  B1 largest error from 5 m {100 * err:.3f} percent (1); beyond the crossover the profile '
          f'less the first ground row {1e3 * dif:.4f} ms against 2 h_b cos(ic) / v1 = {1e3 * want:.4f} '
          f'(0.1); the march\'s own, not held: on the profile {1e3 * np.mean(tp[bey] - ref[bey]):+.3f} '
          f'ms, moved {1e3 * np.mean(tm[bey] - ref[bey]):+.3f} ms')


def b2_node_row(h):
    '''B2: a flat profile through the first ground row, stations on it,
    gives the bytes of the grid's own surface; the same profile as a
    geometry station table, shuffled and with an s repeated, gives the
    same bytes again.'''
    d, nz, nx = 1.0, 61, 201
    zn   = -2.0 + d * np.arange(nz)
    vel  = np.tile(np.where(zn >= 0.0, 1000.0 + 2.0 * np.maximum(zn, 0.0), 0.0), (nx, 1))
    vp   = grid(h, 'b2.rsf', vel, d, d, -2.0, 0.0)
    sf   = h.write('b2s.rsf', np.array([[0.0, 0.0], [200.0, 0.0]]))
    gx   = np.array([150.0, 0.0, 75.0, 200.0, 75.0])
    geo  = np.stack([gx + 1000.0, 0 * gx + 5.0, 0 * gx, gx, 0 * gx, np.arange(gx.size)], axis=1)
    sg   = h.write('b2g.rsf', geo)
    rows = table6([(20.3, 0.0), (130.0, 0.0)],
                  [(x, 0.0) for x in np.arange(0.4, 200.0, 9.7)] + [(77.7, 12.3)])
    wt   = h.write('b2w.rsf', np.ones(rows.shape[0]))
    outs = {}
    for name, extra in (('grid', []), ('profile', [f'surface={sf}']), ('table', [f'surface={sg}'])):
        pk = h.write(f'b2pk{name}.rsf', rows)
        o  = f'b2t{name}.rsf'
        p  = h.run([f'picks={pk}', f'fieldout=b2f{name}.rsf', f'covout=b2c{name}.rsf',
                    f'frechetout=b2k{name}.rsf', f'gradout=b2g{name}.rsf', f'wts={wt}'] + extra
                   + [vp, o])
        h.check(f'B2 runs with the {name}\'s surface', p.returncode == 0, p.stderr.decode())
        if p.returncode != 0:
            return
        outs[name] = b''.join(np.asarray(h.read(f).array).tobytes() for f in
                              (o, f'b2f{name}.rsf', f'b2c{name}.rsf', f'b2k{name}.rsf',
                               f'b2g{name}.rsf'))
    h.check('B2 the profile through the first ground row gives the bytes of the grid\'s surface',
            outs['profile'] == outs['grid'])
    h.check('B2 the geometry station table gives the bytes of the profile', outs['table'] == outs['grid'])
    print(f'  B2 times, fields, coverage, rows and gradient the same bytes on the grid\'s surface, the '
          f'profile and the station table: {outs["profile"] == outs["grid"] == outs["table"]}')


def b3_flank(h, solver=None):
    '''B3: F5's hill with its profile given, the stations at the
    profile's elevation: F5's checks against the path under the profile,
    and no ray from the flanks or the foot fails; with solver= given,
    S4b, the same through that solver.'''
    tag  = 'B3' if solver is None else 'S4b'
    ## the paths' times are sums of segments, so their floor is held to 1e-9
    tol  = 0.0 if solver is None else 1e-9
    dx, dz, v = 2.5, 0.5, 1500.0
    nx, nz    = 121, 151
    ox, oz    = 0.0, -45.0
    tan30     = np.tan(np.radians(30.0))
    foot, top = 80.0, 40.0
    peak      = foot + top / tan30
    xn   = ox + dx * np.arange(nx)
    zn   = oz + dz * np.arange(nz)
    pf   = np.array([ox, foot, peak, peak + top / tan30, xn[-1]])
    pfe  = np.clip(top - np.abs(pf - peak) * tan30, 0.0, None)
    gnd  = -zn[None, :] <= np.interp(xn, pf, pfe)[:, None] + 1e-9
    vel  = grid(h, 'b3.rsf', np.where(gnd, v, 0.0), dz, dx, oz, ox)
    sf   = h.write('b3s.rsf', np.stack([pf, pfe], axis=1))
    zc   = -np.interp(xn, pf, pfe)
    extra = [f'surface={sf}'] + ([f'solver={solver}'] if solver else [])

    def path_in_ground(xs, xr):
        out = []
        for x in xr:
            sel = (xn > xs) & (xn < x)
            out.append(lower_hull_length(np.concatenate([[xs], xn[sel], [x]]),
                                         -np.concatenate([[np.interp(xs, xn, zc)], zc[sel],
                                                          [np.interp(x, xn, zc)]])) / v)
        return np.array(out)

    def on_profile(xs, xr):
        return np.stack([np.full(xr.size, xs), np.full(xr.size, np.interp(xs, pf, pfe)), xr,
                         np.interp(xr, pf, pfe), np.abs(xr - xs), 0 * xr], axis=1)

    near = np.array([85.4, 97.9, 110.4, 122.9, 135.4])
    far  = np.array([152.1, 158.6, 164.6, 171.1, 177.9])
    xr   = np.concatenate([near, far])
    rows = on_profile(30.0, xr)
    got, p = run(h, vel, rows, extra)
    h.check(f'{tag} runs', got is not None, p.stderr.decode())
    if got is None:
        return
    t    = got[:, 5]
    line = np.hypot(xr - 30.0, zc[0] - np.interp(xr, xn, zc)) / v
    path = path_in_ground(30.0, xr)
    fk   = slice(near.size, None)
    rel  = t[fk] / path[fk] - 1
    h.check(f'{tag} every time at least the straight line less 0.5 percent',
            np.all(t >= line * 0.995), f'{(t / line - 1).min():.5f}')
    h.check(f'{tag} the far flank within 1 percent of the path in the ground and at most 0.1 '
            'percent shorter', np.all(np.abs(rel) < 0.01) and np.all(rel >= -0.001), f'{rel}')
    xf   = np.array([82.5, 85.0, 87.5, 88.7])
    g2, p = run(h, vel, on_profile(75.0, xf), extra)
    h.check(f'{tag} a source at the foot runs', g2 is not None, p.stderr.decode())
    if g2 is None:
        return
    t2    = g2[:, 5]
    line2 = np.hypot(xf - 75.0, zc[0] - np.interp(xf, xn, zc)) / v
    path2 = path_in_ground(75.0, xf)
    h.check(f'{tag} at the foot never shorter than the path in the ground (no start across the '
            'air)', np.all(t2 >= path2 * (1 - tol)), f'{t2 / path2 - 1}')
    h.check(f'{tag} at the foot later than the straight line by 3 percent or more',
            np.all(t2 >= 1.03 * line2), f'{t2 / line2 - 1}')

    ## the rays from the stations on the flanks and at the foot: none may
    ## fail, since a failed ray is the straight segment across the flank
    nray = 0
    for name, rr in (('the flanks', rows), ('the foot', on_profile(75.0, xf))):
        r = rays(h, vel, rr, extra)
        h.check(f'{tag} the rays from {name} run', r.ok, getattr(r, 'err', ''))
        if not r.ok:
            return
        h.check(f'{tag} no ray from {name} fails', r.nf == 0 and r.fail == [],
                f'{r.nf} of {rr.shape[0]} failed, rows {r.fail}')
        nray += rr.shape[0]
    print(f'  {tag} far flank against the path under the profile {100 * rel.min():+.3f} to '
          f'{100 * rel.max():+.3f} percent (within 1, -0.1 at least); at the foot '
          f'{100 * (t2 / path2 - 1).min():+.3f} to {100 * (t2 / path2 - 1).max():+.3f} percent '
          f'(never below 0); none of the {nray} rays failed')

def b6_vertex(h):
    '''B6: a station at a vertex of the profile between two columns,
    above the line between their surfaces, keeps its elevation.'''
    d1, d2 = 0.5, 2.5
    zn   = -1.0 + d1 * np.arange(9)
    xn   = d2 * np.arange(11)
    pf   = np.array([[0.0, 0.0], [11.25, 1.0], [25.0, 0.0]])
    gnd  = zn[None, :] >= -np.interp(xn, pf[:, 0], pf[:, 1])[:, None] - 1e-9 * d1
    vel  = grid(h, 'b6.rsf', np.where(gnd, 1000.0, 0.0), d1, d2, -1.0, 0.0)
    sf   = h.write('b6s.rsf', pf)
    rows = np.array([[0.0, 0.0, 11.25, 1.0, 11.25, 0.0]])
    got, p = run(h, vel, rows, [f'surface={sf}'])
    h.check('B6 the station at the vertex runs, kept at its elevation', got is not None,
            p.stderr.decode())
    if got is None:
        return
    path = np.hypot(11.25, 1.0) / 1000.0
    rel  = got[0, 5] / path - 1
    h.check('B6 its time within 1 percent of the path in the ground', abs(rel) < 0.01,
            f'{100 * rel:+.3f} percent')
    print(f'  B6 the station 1 m up at x = 11.25 m, between columns whose line lies at '
          f'{np.interp(11.25, xn, np.interp(xn, pf[:, 0], pf[:, 1])):.4f} m: kept, its time '
          f'{100 * rel:+.3f} percent from the path in the ground (1)')


def b7_deep_band(h):
    '''B7: rays from a source 2.4 m above its column's first ground node
    on a curved profile, to receivers 5 to 20 m away on both sides, and
    so mirrored: none fails, by either solver.'''
    d, v, xs = 2.5, 500.0, 50.0
    xn   = d * np.arange(41)
    zn   = -10.0 + d * np.arange(13)
    xr   = np.array([30.0, 32.5, 35.0, 37.5, 40.0, 42.5, 45.0, 55.0, 57.5, 60.0, 62.5, 65.0,
                     67.5, 70.0])
    nr   = 0
    errs = []
    for tag, sign in (('', 1.0), (' mirrored', -1.0)):
        u    = np.arange(0.0, 100.001, 0.625)
        pe   = 2.4 + sign * 0.07 * (u - xs) + 0.0005 * (u - xs) ** 2
        gnd  = zn[None, :] >= -np.interp(xn, u, pe)[:, None] - 1e-9 * d
        vel  = grid(h, f'b7v{h.n}.rsf', np.where(gnd, v, 0.0), d, d, -10.0, 0.0)
        sf   = h.write(f'b7s{h.n}.rsf', np.stack([u, pe], axis=1))
        el   = np.interp(xr, u, pe)
        rows = np.stack([np.full(xr.size, xs), np.full(xr.size, 2.4), xr, el, np.abs(xr - xs),
                         0 * xr], axis=1)
        sel  = [(u >= min(xs, x) - 1e-9) & (u <= max(xs, x) + 1e-9) for x in xr]
        path = np.array([lower_hull_length(u[s], pe[s]) for s in sel])
        up   = sign * (xr - xs) > 0
        for sv in ('march', 'paths'):
            r = rays(h, vel, rows, [f'surface={sf}', f'solver={sv}'])
            h.check(f'B7{tag} the rays run, solver={sv}', r.ok, getattr(r, 'err', ''))
            if not r.ok:
                return
            h.check(f'B7{tag} no ray fails, solver={sv}', r.nf == 0 and r.fail == [],
                    f'{r.nf} of {rows.shape[0]} failed, rows {r.fail}')
            rel = r.tab[:, 5] * v / path - 1
            rl  = r.tot / path - 1
            if sv == 'march':
                h.check(f'B7{tag} each time at least the path in the ground less 0.5 percent and '
                        'at most 12 percent above it, uphill within 0.5 percent',
                        np.all(rel >= -0.005) and np.all(rel <= 0.12)
                        and np.all(np.abs(rel[up]) <= 0.005), f'{rel}')
                h.check(f'B7{tag} each row\'s weights sum to the path in the ground within 0.5 '
                        'percent', np.all(np.abs(rl) <= 0.005), f'{rl}')
            else:
                h.check(f'B7{tag} the paths never earlier than the path in the ground, their rows '
                        'their times', np.all(rel >= -1e-9)
                        and np.all(np.abs(r.tot / (r.tab[:, 5] * v) - 1) <= 1e-9), f'{rel} {rl}')
            errs.append((sv, rel, rl, up, len(r.fail or [])))
        nr += rows.shape[0]
    for sv in ('march', 'paths'):
        rel = np.concatenate([e[1] for e in errs if e[0] == sv])
        rl  = np.concatenate([e[2] for e in errs if e[0] == sv])
        up  = np.concatenate([e[3] for e in errs if e[0] == sv])
        nf  = sum(e[4] for e in errs if e[0] == sv)
        print(f'  B7 solver={sv}: {nf} of {nr} rays failed (0); times against the path in the ground '
              f'uphill {100 * rel[up].min():+.3f} to {100 * rel[up].max():+.3f} percent, downhill '
              f'{100 * rel[~up].min():+.3f} to {100 * rel[~up].max():+.3f}; rows '
              f'{100 * rl.min():+.4f} to {100 * rl.max():+.4f} percent' +
              (' (0.5 uphill, -0.5 to 12 downhill; rows 0.5)' if sv == 'march' else
               ' (never below 0; rows their times)'))


def b5_refused(h):
    '''B5: a profile below a column's first ground node is refused, and
    surface= of another n1.'''
    vel  = grid(h, 'b5.rsf', np.full((41, 11), 1000.0), 1.0, 1.0)
    rows = np.array([[0.0, 20.0, 20.0, 0.0]])
    for name, sf, line in (
            ('a profile below the first ground node',
             h.write('b5s.rsf', np.array([[0.0, -1.0], [40.0, -1.0]])),
             'fbtime: surface=: the profile at x = 0 m, elevation -1 m, lies below the first ground '
             'node of its column, at elevation 0 m: the grid\'s ground reaches above its surface '
             '(docs/specs/first-arrival-tomography-v1.md sect. 9)'),
            ('surface= of n1 = 3', h.write('b5t.rsf', np.zeros((2, 3))),
             'fbtime: surface= is rows of (distance, elevation), n1 = 2, or a geometry station '
             'table, n1 = 6, not n1 = 3 (docs/specs/first-arrival-tomography-v1.md sect. 9)')):
        p0 = h.write(f'b5pk{h.n}.rsf', rows)
        o  = h.out()
        p  = h.run([f'picks={p0}', f'surface={sf}', vel, o])
        err = p.stderr.decode()
        h.check(f'B5 {name}: refused by its line', p.returncode == 1 and line in err, err)
        h.check(f'B5 {name}: before the output exists', not h.exists(o))


def b8_above(h):
    '''B8: a profile more than d1 above a column's first ground node is
    refused, and a station above the grid's first row; a profile d1
    above it runs.'''
    spec = '(docs/specs/first-arrival-tomography-v1.md sect. 9)'
    deep = np.full((41, 11), 1000.0)
    deep[:, :2] = 0.0
    deep = grid(h, 'b8d.rsf', deep, 1.0, 1.0)
    full = grid(h, 'b8f.rsf', np.full((41, 11), 1000.0), 1.0, 1.0)
    bump = np.array([[0.0, 0.0], [19.0, 0.0], [20.5, 0.5], [22.0, 0.0], [40.0, 0.0]])
    for name, vel, sf, rows, line in (
            ('a profile 1.5 m above the first ground node, d1 = 1 m', deep,
             np.array([[0.0, -0.5], [40.0, -0.5]]), np.array([[0.0, 20.0, 20.0, 0.0]]),
             'fbtime: surface=: the profile at x = 0 m, elevation -0.5 m, lies more than d1 = 1 m '
             'above the first ground node of its column, at elevation -2 m: the band between them '
             f'would be thicker than a node {spec}'),
            ('a receiver at a vertex of the profile 0.5 m above the first row', full, bump,
             np.array([[0.0, 20.5, 20.5, 0.0]]),
             'fbtime: the receiver of row 1, at x = 20.5 m and elevation 0.5 m, lies above the '
             f'grid\'s first row, at elevation 0 m {spec}'),
            ('a source on a profile 0.5 m above the first row', full,
             np.array([[0.0, 0.5], [40.0, 0.5]]), np.array([[10.0, 30.0, 20.0, 0.0]]),
             'fbtime: the source of row 1, at x = 10 m and elevation 0.5 m, lies above the '
             f'grid\'s first row, at elevation 0 m {spec}')):
        p0 = h.write(f'b8pk{h.n}.rsf', rows)
        s0 = h.write(f'b8s{h.n}.rsf', sf)
        o  = h.out()
        p  = h.run([f'picks={p0}', f'surface={s0}', vel, o])
        err = p.stderr.decode()
        h.check(f'B8 {name}: refused by its line', p.returncode == 1 and line in err, err)
        h.check(f'B8 {name}: before the output exists', not h.exists(o))
    sf = h.write('b8one.rsf', np.array([[0.0, -1.0], [40.0, -1.0]]))
    got, p = run(h, deep, np.array([[0.0, 20.0, 20.0, 0.0]]), [f'surface={sf}'])
    h.check('B8 a profile exactly d1 above the first ground node runs', got is not None,
            p.stderr.decode())
    if got is None:
        return
    rel = got[0, 3] / 0.02 - 1
    h.check('B8 its time within 1 percent of the straight line\'s', abs(rel) < 0.01,
            f'{100 * rel:+.3f} percent')
    print(f'  B8 refused: a band of 1.5 d1, a receiver and a source above the first row; a band '
          f'of d1 runs, {100 * rel:+.3f} percent from the straight line (1)')


## ---- shortest paths (sect. 10)

BIAS5 = 1 / np.cos(np.arctan(1 / 5) / 2) - 1     # the paths' bound in a constant medium at star=5


def line_rows(ns, nr, length):
    '''n1 = 4 rows: each of ns sources over 0 to length to each of nr
    receivers over it at another position (PR #17's line).'''
    xs, xr = np.meshgrid(np.linspace(0.0, length, ns), np.linspace(0.0, length, nr), indexing='ij')
    keep   = np.abs(xr - xs) > 1e-9
    return np.stack([xs[keep], xr[keep], np.abs(xr - xs)[keep], 0 * xs[keep]], axis=1)


def solvers(h, name, vel, rows, args=()):
    '''the table from each solver, paths and march, or None when either
    fails (the check that both run counted under name).'''
    got, err = {}, ''
    for sv in ('paths', 'march'):
        got[sv], p = run(h, vel, rows, [f'solver={sv}'] + list(args))
        err += p.stderr.decode()
    ok = all(g is not None for g in got.values())
    h.check(f'{name} runs with both solvers', ok, err)
    return got if ok else None


def s1_constant(h):
    v    = 1000.0
    vel  = grid(h, 's1.rsf', np.full((41, 13), v), 1.0, 1.0)
    rows = line_rows(5, 41, 40.0)
    got  = solvers(h, 'S1', vel, rows)
    if got is None:
        return
    q = {sv: got[sv][:, 3] / (rows[:, 2] / v) - 1 for sv in got}
    h.check('S1 the paths never early, to 1e-9', q['paths'].min() > -1e-9,
            f'{q["paths"].min():.3e}')
    h.check('S1 the paths at most 0.5 percent late', q['paths'].max() <= 0.005,
            f'{100 * q["paths"].max():.4f} percent')
    h.check('S1 the march within 0.4 percent', np.abs(q['march']).max() <= 0.004,
            f'{100 * np.abs(q["march"]).max():.4f} percent')

    ## a source at a corner of the grid to every node: the directions
    ## between the star's offsets, where the bound is reached
    vd  = grid(h, 's1d.rsf', np.full((41, 41), v), 1.0, 1.0)
    rd  = table6([(0.0, 0.0)], [(x, z) for x in range(41) for z in range(41) if x + z > 0])
    gd  = solvers(h, 'S1 at depth', vd, rd)
    if gd is None:
        return
    qd = {sv: gd[sv][:, 5] / (np.hypot(rd[:, 2], rd[:, 3]) / v) - 1 for sv in gd}
    h.check('S1 at depth the paths never early, to 1e-9', qd['paths'].min() > -1e-9,
            f'{qd["paths"].min():.3e}')
    h.check('S1 at depth the paths at most the bound of star=5 late',
            qd['paths'].max() <= BIAS5 + 1e-9,
            f'{100 * qd["paths"].max():.4f} against {100 * BIAS5:.4f} percent')
    print(f'  S1 on the surface: paths {100 * q["paths"].min():+.2e} to '
          f'{100 * q["paths"].max():+.2e} percent (0, 0.5), march {100 * q["march"].min():+.2e} '
          f'to {100 * q["march"].max():+.2e} (0.4); every node from a corner: paths {100 * qd["paths"].min():+.2e} to '
          f'{100 * qd["paths"].max():+.4f} percent (0, {100 * BIAS5:.4f}), march '
          f'{100 * qd["march"].min():+.4f} to {100 * qd["march"].max():+.4f} percent')


def s2_gradient(h):
    v0, k, d = 500.0, 25.0, 0.5
    vel  = grid(h, 's2.rsf', np.tile(v0 + k * d * np.arange(33), (81, 1)), d, d)
    rows = line_rows(5, 41, 40.0)
    got  = solvers(h, 'S2', vel, rows)
    if got is None:
        return
    far = rows[:, 2] >= 5.0
    ref = 2.0 / k * np.arcsinh(k * rows[:, 2] / (2.0 * v0))
    q   = {sv: got[sv][far, 3] / ref[far] - 1 for sv in got}
    for sv in got:
        h.check(f'S2 {sv} within 1 percent from 5 m on', np.abs(q[sv]).max() <= 0.01,
                f'{100 * q[sv].min():+.3f} to {100 * q[sv].max():+.3f} percent')
    print(f'  S2 from 5 m: paths {100 * q["paths"].min():+.3f} to {100 * q["paths"].max():+.3f} '
          f'percent, march {100 * q["march"].min():+.3f} to {100 * q["march"].max():+.3f} (1)')


def s3_two_layers(h):
    v1, v2, hd, d = 600.0, 2400.0, 8.0, 0.5
    zn   = d * np.arange(29)
    s    = np.where(zn < hd - 1e-9, 1 / v1, np.where(zn > hd + 1e-9, 1 / v2, 0.5 / v1 + 0.5 / v2))
    vel  = grid(h, 's3.rsf', np.tile(1 / s, (81, 1)), d, d)
    rows = line_rows(5, 41, 40.0)
    got  = solvers(h, 'S3', vel, rows)
    if got is None:
        return
    far = rows[:, 2] >= 5.0
    ic  = np.arcsin(v1 / v2)
    ref = np.minimum(rows[:, 2] / v1, rows[:, 2] / v2 + 2 * hd * np.cos(ic) / v1)
    q   = {sv: got[sv][far, 3] / ref[far] - 1 for sv in got}
    for sv in got:
        h.check(f'S3 {sv} within 1 percent of the direct or the head wave from 5 m on',
                np.abs(q[sv]).max() <= 0.01,
                f'{100 * q[sv].min():+.3f} to {100 * q[sv].max():+.3f} percent')
    print(f'  S3 from 5 m: paths {100 * q["paths"].min():+.3f} to {100 * q["paths"].max():+.3f} '
          f'percent, march {100 * q["march"].min():+.3f} to {100 * q["march"].max():+.3f} (1)')


def s4_valley(h):
    d, v   = 0.25, 1000.0
    nx, nz = 161, 37
    xn   = d * np.arange(nx)
    zn   = -6.0 + d * np.arange(nz)
    pf   = np.array([[0.0, 6.0], [20.0, 0.0], [40.0, 6.0]])
    gnd  = -zn[None, :] <= np.interp(xn, pf[:, 0], pf[:, 1])[:, None] + 1e-9
    vel  = grid(h, 's4.rsf', np.where(gnd, v, 0.0), d, d, -6.0, 0.0)
    sf   = h.write('s4s.rsf', pf)
    got  = solvers(h, 'S4', vel, np.array([[0.0, 40.0, 40.0, 0.0]]), [f'surface={sf}'])
    if got is None:
        return
    ref = 2 * np.hypot(20.0, 6.0) / v
    q   = {sv: got[sv][0, 3] / ref - 1 for sv in got}
    for sv in got:
        h.check(f'S4 {sv} end to end within 1 percent of the path along the valley',
                abs(q[sv]) <= 0.01, f'{100 * q[sv]:+.3f} percent')
    print(f'  S4 end to end against 2 hypot(20, 6) / v: paths {100 * q["paths"]:+.3f}, march '
          f'{100 * q["march"]:+.3f} percent (1)')


def s4b_flank(h):
    '''S4b: B3 with the paths, and a receiver no path reaches.'''
    b3_flank(h, 'paths')
    ## R4's receiver beyond a column of air: no path reaches it
    gap = np.full((61, 21), 1500.0)
    gap[30, :] = 0.0
    vg  = grid(h, 's4bg.rsf', gap, 1.0, 1.0)
    fo  = f's4bf{h.n}.rsf'
    q   = rays(h, vg, np.array([[10.3, 20.6, 10.3, 0.0], [10.3, 45.7, 35.4, 0.0]]),
               ['solver=paths', f'fieldout={fo}'])
    h.check('S4b a receiver no path reaches runs', q.ok, q.err)
    if not q.ok:
        return
    fld = np.asarray(h.read(fo).array, 'f8')
    h.check('S4b the receiver no path reaches fails, and only it; the stderr count is the rows the '
            'header names failed', q.fail == [1] and q.nf == 1, f'{q.nf} {q.fail}')
    h.check('S4b its row is the straight segment', abs(q.tot[1] / 35.4 - 1) < 1e-9, f'{q.tot[1]}')
    h.check('S4b its time is the field\'s largest', q.tab[1, 3] == fld.max(),
            f'{q.tab[1, 3]} against {fld.max()}')
    print(f'  S4b a receiver beyond a column of air: {q.nf} of 2 paths failed, rows {q.fail}, its '
          f'row {q.tot[1]:.6f} m against the straight 35.4 m, its time the field\'s largest '
          f'{q.tab[1, 3] == fld.max()}')


def s5_threads(h):
    vel  = grid(h, 's5.rsf', np.full((41, 21), 1000.0), 1.0, 1.0)
    rec  = ([(x, 0.0) for x in np.arange(0.0, 40.1, 1.0)]
            + [(x, 7.5) for x in np.arange(0.5, 40.0, 2.0)])
    rows = table6([(10.0, 0.0), (20.0, 0.0), (30.0, 0.0)], rec)

    def once(args, nt):
        r = rays(h, vel, rows, args, env={'OMP_NUM_THREADS': nt})
        h.check(f'S5 runs, {" ".join(args) or "no solver="} on {nt} thread', r.ok, r.err)
        return None if not r.ok else (r.tab.tobytes() + r.cov.tobytes() + r.tri.tobytes(), r.fail)

    pa = [once(['solver=paths'], nt) for nt in ('1', '4', '4')]
    ma = [once(['solver=march'], '1'), once(['solver=march'], '4'), once([], '4')]
    if None in pa or None in ma:
        return
    h.check('S5 the paths\' times, covout= and frechetout= the same bytes at 1 and 4 threads',
            pa[0] == pa[1])
    h.check('S5 the paths the same bytes on two runs', pa[1] == pa[2])
    h.check('S5 solver=march the bytes of no solver=', ma[1] == ma[2])
    print(f'  S5 paths the same bytes at 1 and 4 threads {pa[0] == pa[1]}, on two runs '
          f'{pa[1] == pa[2]}; march at 1 and 4 threads {ma[0] == ma[1]}, solver=march the bytes of '
          f'no solver= {ma[1] == ma[2]}')


def s6_derivative(h):
    d      = 1.0
    nx, nz = 81, 31
    xn   = d * np.arange(nx)
    zn   = d * np.arange(nz)
    vel  = np.tile(1000.0 + 20.0 * zn, (nx, 1))
    vel[np.ix_((xn >= 30.0) & (xn <= 50.0), (zn >= 8.0) & (zn <= 14.0))] = 1600.0
    v0   = grid(h, 's6.rsf', vel, d, d)
    rows = np.array([[5.0, 0.0, 75.0, 0.0, 70.0, 0.0], [10.0, 0.0, 60.3, -12.7, 50.3, 0.0],
                     [20.0, 0.0, 70.5, 0.0, 50.5, 0.0]])
    slo  = 1.0 / vel.ravel()
    errs = {}
    for sv in ('paths', 'march'):
        r = rays(h, v0, rows, [f'solver={sv}'])
        h.check(f'S6 {sv} runs', r.ok, r.err)
        if not r.ok:
            return
        errs[sv] = []
        for k in range(rows.shape[0]):
            tk     = r.tri[r.tri[:, 0] == k]
            j, wj  = int(tk[np.argmax(tk[:, 2]), 1]), tk[:, 2].max()
            v2     = vel.ravel().copy()
            v2[j]  = 1.0 / (slo[j] * (1.0 + 1e-6))
            vp     = grid(h, f's6{sv}{k}.rsf', v2.reshape(nx, nz), d, d)
            got, p = run(h, vp, rows, [f'solver={sv}'])
            h.check(f'S6 {sv} runs perturbed at pick {k}', got is not None, p.stderr.decode())
            if got is None:
                return
            dt = got[k, 5] - r.tab[k, 5]
            errs[sv].append(abs(dt - wj * (1.0 / v2[j] - slo[j])) / abs(dt))
    h.check('S6 the paths\' rows are the derivative of their times, within 1e-6 of dt',
            max(errs['paths']) <= 1e-6, f'{errs["paths"]}')
    print(f'  S6 |dt - row . ds| / |dt|: paths {", ".join(f"{e:.2e}" for e in errs["paths"])} '
          f'(1e-6), march {", ".join(f"{e:.2e}" for e in errs["march"])} (not held)')


def s7_refused(h):
    vel  = grid(h, 's7.rsf', np.full((41, 11), 1000.0), 1.0, 1.0)
    rows = np.array([[0.0, 20.0, 20.0, 0.0]])
    wt   = h.write('s7w.rsf', np.ones(1))
    for name, args, line in (
            ('star=0', ['solver=paths', 'star=0'], f'fbtime: star= is 1 to 10 {SPEC10}'),
            ('star=11', ['solver=paths', 'star=11'], f'fbtime: star= is 1 to 10 {SPEC10}'),
            ('solver=hops', ['solver=hops'], 'fbtime: solver=hops is not one of march or paths'),
            ('order= with the paths', ['solver=paths', 'order=2'],
             f'fbtime: order= is the march\'s stencil; give solver=march {SPEC10}'),
            ('r0= with the paths', ['solver=paths', 'r0=6'],
             f'fbtime: r0= is the march\'s start; give solver=march {SPEC10}'),
            ('gradout= with the paths', ['solver=paths', 'gradout=s7g.rsf'],
             f'fbtime: gradout= is the adjoint of the march; give solver=march {SPEC10}'),
            ('wts= with the paths', ['solver=paths', f'wts={wt}'],
             f'fbtime: wts= weights gradout=, the adjoint of the march; give solver=march '
             f'{SPEC10}')):
        p0  = h.write(f's7pk{h.n}.rsf', rows)
        o   = h.out()
        p   = h.run([f'picks={p0}'] + args + [vel, o])
        err = p.stderr.decode()
        h.check(f'S7 {name}: refused by its line', p.returncode == 1 and line in err, err)
        h.check(f'S7 {name}: one line', err.count('\n') == 1, err)
        h.check(f'S7 {name}: before the output exists', not h.exists(o) and not h.exists('s7g.rsf'))


def s7b_fresnel(h):
    '''S7b: fresnel= with solver=paths, otherwise a run, refused by its
    line before the output and covout= exist.'''
    vel  = grid(h, 's7b.rsf', np.full((41, 11), 1000.0), 1.0, 1.0)
    p0   = h.write('s7bpk.rsf', np.array([[0.0, 20.0, 20.0, 0.0]]))
    o    = h.out()
    p    = h.run([f'picks={p0}', 'solver=paths', 'fresnel=30', 'covout=s7bc.rsf', vel, o])
    err  = p.stderr.decode()
    line = f'fbtime: fresnel= widens the march\'s rays; give solver=march {SPEC10}'
    h.check('S7b fresnel= with the paths: refused by its line', p.returncode == 1 and line in err,
            err)
    h.check('S7b fresnel= with the paths: one line', err.count('\n') == 1, err)
    h.check('S7b fresnel= with the paths: before the output exists',
            not h.exists(o) and not h.exists('s7bc.rsf'))
    print(f'  S7b {err.strip()}')


def s8_memory(h):
    ## 1001 by 1001 nodes: the edge table of star=5 alone is 305 MB
    big   = grid(h, 's8b.rsf', np.full((1001, 1001), 1000.0, dtype='f4'), 1.0, 1.0)
    table = 1001 * 1001 * 40 * 8 / 2 ** 20
    p0    = h.write('s8pk.rsf', np.array([[100.0, 900.0, 800.0, 0.0]]))
    o     = h.out()
    wrap  = ('import resource, subprocess, sys; p = subprocess.run(sys.argv[1:]); '
             'print(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss); '
             'sys.exit(p.returncode)')
    res   = subprocess.run([sys.executable, '-c', wrap, str(h.build / 'gbfbtime'), f'picks={p0}',
                            'solver=paths', 'mem=100', big, o], capture_output=True, env=h.env,
                           cwd=h.work)
    err   = res.stderr.decode()
    m     = re.search(r'needs about ([0-9.]+) MB', err)
    rss   = int(res.stdout.split()[-1]) * (1 if sys.platform == 'darwin' else 1024) / 2 ** 20
    h.check('S8 refused, the estimate and mem= named', res.returncode == 1 and m is not None and
            'mem=100' in err and table <= float(m.group(1)) <= 2 * table, err)
    h.check('S8 one line, before the output exists', err.count('\n') == 1 and not h.exists(o), err)
    h.check('S8 refused before the edge table is made, the process far below the estimate',
            rss < 0.25 * table, f'{rss:.1f} MB')

    ## 101 by 201 nodes, the table 6.2 MB: run under 50 MB, refused under 2
    sm = grid(h, 's8s.rsf', np.full((201, 101), 1000.0), 1.0, 1.0)
    pk = np.array([[10.0, 190.0, 180.0, 0.0]])
    ok, p = run(h, sm, pk, ['solver=paths', 'mem=50'])
    h.check('S8 runs under a budget above its estimate', ok is not None, p.stderr.decode())
    no, q = run(h, sm, pk, ['solver=paths', 'mem=2'])
    h.check('S8 refused under a budget below its estimate', no is None and 'more than mem=2' in
            q.stderr.decode(), q.stderr.decode())
    print(f'  S8 1001 by 1001 nodes, mem=100: {err.strip()}; the process {rss:.1f} MB at most; '
          f'101 by 201 nodes run under mem=50 {ok is not None}, refused under mem=2 {no is None}')


def s9_pocket(h):
    '''S9: a pocket of air below the surface, 4 nodes wide (under star=5
    spacings) and 21 deep, between stations at its depth, so the straight
    segment between them crosses it.'''
    d, v   = 0.5, 1000.0
    nx, nz = 121, 61
    xn   = d * np.arange(nx)
    zn   = d * np.arange(nz)
    px   = (xn > 29.0 - 1e-9) & (xn < 30.5 + 1e-9)
    pz   = (zn > 10.0 - 1e-9) & (zn < 20.0 + 1e-9)
    vel  = np.full((nx, nz), v)
    vel[np.ix_(px, pz)] = 0.0
    vp   = grid(h, 's9.rsf', vel, d, d)
    hole = set((np.flatnonzero(px)[:, None] * nz + np.flatnonzero(pz)[None, :]).ravel())
    ## the paths: a point is in the pocket when its nearest node is
    ## (fa_ray's rule of the air), so the pocket's edge lies half a spacing
    ## outside its outer nodes, x 28.75 to 30.75 m, depth 9.75 to 20.25 m;
    ## the march marches no air node, so its obstacle reaches the ground
    ## nodes next to the pocket, x 28.5 to 31 m, depth 9.5 to 20.5 m, half
    ## a spacing wider on every side (sect. 10)
    edge = (29.0 - d / 2, 30.5 + d / 2, 10.0 - d / 2, 20.0 + d / 2)
    nodes = (29.0 - d, 30.5 + d, 10.0 - d, 20.0 + d)

    def around(x0, z0, x1, z1, box):
        '''the way around a box from one side to the other: to two of its
        corners and along its side, over the top or under it'''
        xa, xb, za, zb = box
        (x0, z0), (x1, z1) = sorted([(x0, z0), (x1, z1)])
        return min(np.hypot(xa - x0, z0 - ze) + (xb - xa) + np.hypot(x1 - xb, z1 - ze)
                   for ze in (za, zb)) / v

    rows = np.array([[20.0, -15.0, 40.0, -15.0, 20.0, 0.0], [40.0, -15.0, 20.0, -15.0, 20.0, 0.0],
                     [21.3, -12.2, 38.7, -17.6, 17.4, 0.0], [20.0, -15.0, 29.75, -15.0, 9.75, 0.0]])
    ref  = np.array([around(r[0], -r[1], r[2], -r[3], edge) for r in rows[:3]])
    refm = np.array([around(r[0], -r[1], r[2], -r[3], nodes) for r in rows[:3]])
    line = np.hypot(rows[:3, 2] - rows[:3, 0], rows[:3, 3] - rows[:3, 1]) / v
    fo   = f's9f{h.n}.rsf'
    q    = rays(h, vp, rows, ['solver=paths', f'fieldout={fo}'])
    mr, p = run(h, vp, rows, ['solver=march'])
    h.check('S9 runs with both solvers', q.ok and mr is not None, q.err + p.stderr.decode())
    if not q.ok or mr is None:
        return
    tp   = q.tab[:3, 5] / ref - 1
    tm   = mr[:3, 5] / refm - 1
    te   = mr[:3, 5] / ref - 1
    fld  = np.asarray(h.read(fo).array, 'f8').reshape(-1, nx, nz)[0]    # row 4's source's field
    h.check('S9 the paths never earlier than the way around the pocket\'s edge, to 1e-9',
            np.all(tp >= -1e-9), f'{tp}')
    h.check('S9 the paths within 1 percent of the way around the pocket\'s edge',
            np.all(np.abs(tp) <= 0.01), f'{tp}')
    h.check('S9 no row of the paths has weight on a pocket node',
            not (set(q.tri[:, 1].astype(int)) & hole))
    h.check('S9 the receiver in the pocket fails, and only it, its row the straight segment and '
            'its time the field\'s largest on the ground', q.fail == [3] and q.nf == 1
            and abs(q.tot[3] / 9.75 - 1) < 1e-9 and q.tab[3, 5] == fld[vel > 0].max(),
            f'{q.fail} {q.nf} {q.tot[3]} {q.tab[3, 5]} {fld[vel > 0].max()}')
    h.check('S9 the march within 1 percent of the way around its own obstacle, the box through the '
            'ground nodes next to the pocket', np.all(np.abs(tm) <= 0.01), f'{tm}')
    print(f'  S9 the way around the pocket\'s edge {", ".join(f"{1e3 * r:.4f}" for r in ref)} ms, '
          f'around the ground nodes next to it {", ".join(f"{1e3 * r:.4f}" for r in refm)} ms, the '
          f'straight line {", ".join(f"{1e3 * r:.4f}" for r in line)} ms; paths against the edge '
          f'{", ".join(f"{100 * e:+.3f}" for e in tp)} percent (0, 1); march against the ground '
          f'nodes {", ".join(f"{100 * e:+.3f}" for e in tm)} (1), against the edge '
          f'{", ".join(f"{100 * e:+.3f}" for e in te)} (not held); the receiver in the pocket: '
          f'failed {q.fail}, its row {q.tot[3]:.6f} m, its time {1e3 * q.tab[3, 5]:.4f} ms against '
          f'the largest {1e3 * fld[vel > 0].max():.4f}')


def s10_fill(h):
    '''S10: the air of each solver's fieldout= is the march's fill of its
    own ground times, on a stepped surface over a gradient.'''
    d      = 1.0
    nx, nz = 81, 41
    xn   = d * np.arange(nx)
    zn   = -6.0 + d * np.arange(nz)
    elev = np.select([xn < 20.0, xn < 40.0, xn < 60.0], [0.0, 3.0, 1.0], 6.0)
    gnd  = -zn[None, :] <= elev[:, None] + 1e-9
    vel  = np.where(gnd, 1000.0 + 20.0 * (zn[None, :] + 6.0), 0.0)
    vp   = grid(h, 's10.rsf', vel, d, d, -6.0, 0.0)
    rows = np.array([(s, r, abs(r - s), 0.0) for s in (10.0, 70.0)
                     for r in (0.0, 30.0, 50.0, 80.0)])
    top  = np.argmax(gnd, axis=1)
    for sv in ('paths', 'march'):
        fo     = f's10f{sv}.rsf'
        got, p = run(h, vp, rows, [f'solver={sv}', f'fieldout={fo}'])
        h.check(f'S10 {sv} runs', got is not None, p.stderr.decode())
        if got is None:
            return
        fld = np.asarray(h.read(fo).array, 'f8').reshape(2, nx, nz)
        ## an air node k rows above its column's first ground node b takes
        ## t_b + k (t_b - t_{b+1}) where t_{b+1} < t_b, the wave rising to
        ## it, and t_b otherwise, the wave along the surface; at the
        ## source's own column the fill is 0, and its air is held to it as is
        err, nrise, nflat = 0.0, 0, 0
        for f in fld:
            for ix in range(nx):
                b    = top[ix]
                rise = f[ix, b] - f[ix, b + 1] if f[ix, b + 1] < f[ix, b] else 0.0
                k    = b - np.arange(b)
                want = f[ix, b] + k * rise
                safe = np.where(want == 0.0, 1.0, want)
                dev  = np.where(want == 0.0, np.abs(f[ix, :b]), np.abs(f[ix, :b] / safe - 1))
                err  = max(err, dev.max(initial=0.0))
                nrise += b if rise > 0.0 else 0
                nflat += b if rise == 0.0 else 0
        h.check(f'S10 {sv}: both branches of the fill met', nrise > 0 and nflat > 0,
                f'{nrise} {nflat}')
        h.check(f'S10 {sv}: every air node is the fill of its own ground times, within 1e-12',
                err <= 1e-12, f'{err:.3e}')
        print(f'  S10 {sv}: {nrise} air nodes risen at the column\'s gradient, {nflat} at t_b; '
              f'largest relative departure from the fill {err:.3e} (1e-12)')


def n1_three(h):
    '''N1: the pick table of three columns against its n1 = 4 form, on
    S10's stepped surface, by either solver.'''
    d      = 1.0
    nx, nz = 81, 41
    xn   = d * np.arange(nx)
    zn   = -6.0 + d * np.arange(nz)
    elev = np.select([xn < 20.0, xn < 40.0, xn < 60.0], [0.0, 3.0, 1.0], 6.0)
    gnd  = -zn[None, :] <= elev[:, None] + 1e-9
    vp   = grid(h, 'n1.rsf', np.where(gnd, 1000.0 + 20.0 * (zn[None, :] + 6.0), 0.0), d, d, -6.0,
                0.0)
    four  = np.array([(s, r, abs(r - s), 0.0) for s in (10.0, 37.5, 70.0)
                      for r in np.arange(0.0, 80.1, 7.25) if r != s])
    three = four[:, [0, 1, 3]].copy()
    for sv in ('paths', 'march'):
        got = {}
        for name, rows in (('four', four), ('three', three)):
            fo = f'n1f{sv}{name}.rsf'
            r  = rays(h, vp, rows, [f'solver={sv}', f'fieldout={fo}'])
            h.check(f'N1 {sv} n1 = {3 if name == "three" else 4} runs', r.ok, r.err)
            if not r.ok:
                return
            got[name] = (r, np.asarray(h.read(fo).array, 'f8'), h.header(r.cvpath),
                         h.read(f'out{h.n}.rsf').axes[0].n)
        (a, fa, _, na), (b, fb, _, nb) = got['four'], got['three']
        same = (a.tab[:, 3].tobytes() == b.tab[:, 2].tobytes() and fa.tobytes() == fb.tobytes()
                and a.cov.tobytes() == b.cov.tobytes() and a.tri.tobytes() == b.tri.tobytes())
        h.check(f'N1 {sv} the times, fieldout=, covout= and frechetout= the bytes of n1 = 4\'s',
                same)
        h.check(f'N1 {sv} the table comes back with n1 = 3, xs and xr as they came',
                na == 4 and nb == 3 and b.tab[:, :2].tobytes() == three[:, :2].tobytes(),
                f'{na} {nb}')
        print(f'  N1 {sv}: {len(three)} picks of n1 = 3, the times, fieldout=, covout= and '
              f'frechetout= the bytes of n1 = 4\'s: {same}; the table back with n1 = {nb}')


def main():
    h = Harness.from_argv('fbtime')
    f1_constant(h)
    f2_f4_gradient(h)
    f3_head_wave(h)
    f5_topography(h)
    f6_reciprocity(h)
    f7_refusals(h)
    f8_contract(h)
    r1_constant(h)
    r2_frechet(h)
    r3_turning(h)
    r4_failures(h)
    a1_a3_adjoint(h)
    w1_fresnel(h)
    z3_top_elevation(h)
    b1_band(h)
    b2_node_row(h)
    b3_flank(h)
    b5_refused(h)
    b6_vertex(h)
    b7_deep_band(h)
    b8_above(h)
    s1_constant(h)
    s2_gradient(h)
    s3_two_layers(h)
    s4_valley(h)
    s4b_flank(h)
    s5_threads(h)
    s6_derivative(h)
    s7_refused(h)
    s7b_fresnel(h)
    s8_memory(h)
    s9_pocket(h)
    s10_fill(h)
    n1_three(h)
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
