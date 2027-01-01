#!/usr/bin/env python3
# fbtomo's tests: docs/specs/first-arrival-tomography-v1.md sect. 5.
#
# Written by Aaron Girard, Center for Wave Phenomena,
# Colorado School of Mines, December 2026.
# Updated January 2027.
#
# Copyright 2026 The gabbro authors
#
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 The gabbro authors
# Provenance: original work.
'''
fbtomo's tests, docs/specs/first-arrival-tomography-v1.md sect. 5.

T1, the start's fit: picks of t = (2 / g) asinh(g d / 2 v0) for v0 =
600 m/s and g = 2.0 1/s on a flat surface, 9 sources and 41
receivers, niter=0. T1 direct=n, the joint fit: the column of
startout= at the coarse nodes gives v0 and g within 1 percent of the
truth, and within 1e-6 of a numpy Gauss-Newton fit of the same
formula; and so again with 0.5 ms of seeded noise on the picks, where
the fit is no longer the truth. T1 direct=y, the default: a plain
gradient shows no distinct top layer (Schwarz's criterion), so with
and without the noise stderr says so and startout= is the bytes of
direct=n's.
D1, a top layer: 700 m/s over 12 m on 2000 m/s under a flat surface,
picks from gbfbtime on a 0.5 m grid, 9 sources every 50 m and
receivers every 2.5 m over 400 m, niter=0 and startout=. With
direct=y v0 is within 5 percent of 700 and stderr's top layer h
within 20 percent of 12 m; with direct=n v0 is above 910, 1.3 times
700. The picks to x_c show no further layer, so the start's line
shows one break; startout= at every coarse node is the rule of the two
gradients and the reach the line names (sect. 5's step 4), the
slower of them above the top layer's thickness h and the joint fit
below, and it is nowhere faster than direct=n's. With T1's 0.5 ms of
seeded noise on D1's picks, startout= at every coarse node is within
1e-6 of a numpy reference of the start written here from its
formulas: the two-line fit and its squared residuals over every pick,
the joint fit's (numpy's Gauss-Newton), the statistic n ln(SSR_joint
/ SSR_two) above 2 ln n (Schwarz, 1978, a distinct top layer), the
gradient of the picks at or below x_c, v0 and g both free, a least
squares in q = g^2 >= 0 by a scan and a golden-section search, and the
slower of it and the joint fit above h from the two lines, the joint
fit below; and the start's stderr line names the reference's segment,
its statistic and the threshold.
D2, a constant 1500 m/s on D1's line, noise-free, gbfbtime's
times and d / 1500 exactly (whose two lines agree to rounding, so the
intercept's rule is tested): stderr says the picks show no direct
segment, and startout= is the bytes of direct=n's. D3, D1 at dx=2.5:
with ncell=4 the cells (10 m) are deeper than h / 2 and stderr has the
note of sect. 5; with ncell=2 (5 m) it has none. D4, D1 at dx=6, where 6 node spacings reach past
the crossover x_c: stderr has the note of sect. 2; at dx=2.5 none.
D5, direct= given with start= is refused before the output exists.
D6, the fit nested: 600 m/s over 10 m and 1800 m/s to 100 m on 3500
m/s under a flat surface, gbfbtime's picks with T1's 0.5 ms of seeded
noise, 13 sources every 100 m and receivers every 2.5 m over 1200 m,
niter=0 and startout=. The two-line fit of every pick breaks at the
deeper refractor, and the fit again on the picks to that break at the
top layer, below which the picks show no further layer. stderr shows
the two breaks and names the outer one's x_c, both numpy's breaks;
v0 is within 5 percent of 600 and stderr's h within 20 percent of 10
m; startout= is the rule of the line's two gradients and the reach at
every coarse node, the joint fit's bytes, direct=n's, at every coarse
ground node at or below h (the guard that the direct waves' gradient
reaches no deeper than h, so that a top layer of constant speed does
not slow the start below it), and nowhere faster than direct=n's. M1,
D6's picks on a grid 140 m deep with T2's options: the final chi2
within 1.5 times direct=n's, measured 4.481 against 3.19. The segment
to the deeper refractor's break at 245 m alone would give v0 885.19
m/s, above 780 (1.3 times 600), and with 1800 m/s to 60 m in place of
100 m its v0 is below 600, so that line would not test the nesting.
The noise is there because noise-free, gbfbtime's own march error
shows as a third break at 20 m, a layer about 0.4 m thick (sect. 5).
D7, a top layer with a gradient of its own: 500 + 30 z m/s to 12 m on
2000 m/s, D1's line and T1's 0.5 ms of seeded noise, niter=0: the
direct waves' gradient is above zero and the slower at the surface,
startout= at every coarse node is within 1e-6 of D1 noisy's numpy
reference of steps 1 to 4, and the start's line names the reference's
two gradients and its segment.
D8, the joint fit the slower at the surface: 900 m/s over 8 m on 1000
+ 80 (z - 8) m/s, D1's line, gbfbtime's picks on a grid 60 m deep with
T1's noise, niter=0: the start's line is the joint fit's and names the
depth from which the direct waves' gradient is the slower to h, as the
two gradients' numbers give it; the joint fit it names is direct=n's
start; startout= is step 4's rule at every coarse ground node and
nowhere faster than direct=n's.
T2, a gradient recovered: v = 800 + 1.5 z' (z' the depth below the
surface) under hills of -5 + 5 cos(2 pi (x - 195) / 400) m, a line of
400 m, 21 sources every 20 m and 81 receivers every 5 m, each station
on the inversion grid's surface at its column. The times are
gbfbtime's on a grid of 1.25 m, twice as fine as the inversion's 2.5
m, so the test is no inverse crime of grids. method=rays sigma=0.0005
niter=8 from the fitted start reaches chi2 <= 1.2, and the rms
relative error of Vp is under 3 percent over the ground nodes whose
coverage (gbfbtime covout= through the truth on the inversion grid)
is one cell, dx=, or more. The grid's nodes are those of sect. 5's
rule, computed here. A plain gradient: stderr says the picks show no
distinct top layer and has no note of the cells.
T3, a fast block of 2000 m/s, 40 by 20 m with its top at 20 m depth,
in T2's gradient, with T2's options: the mean slowness
over the block and 10 m about it within 10 percent of the truth's
there, chi2 <= 1.2, and the mean recovered Vp over the block's
covered nodes at least 1.5 times the gradient's (the truth without the
block) at those nodes. First arrivals fitted to their sigma fix a
sharp fast body's integral, not its peak: the run stops at chi2 <= 1
on a smooth anomaly, measured 1333 m/s over the covered nodes against
2000, its integral within 4.6 percent. The block's edges lie on
coarse nodes, so the test is of the inversion and not of the
parameterization. The block, a sharp step under 20 m of ground, is a
top layer to the picks: the fit nested shows two breaks, the innermost
the block's top with h within 20 percent of its 20 m, the start's line
names the direct waves' gradient and the joint fit and where they
cross, as their numbers give, and the cells (10 m), within h / 2,
have no note.
T4, misout= is non-increasing over the first three iterations, and
resout= is NaN exactly at the rows left out: T2's zero offsets, a
time of NaN and a time below zero.
T5, out of bounds: T2's picks with 20 ms of seeded noise and
vmax=950 at sigma=0.0005. The run finishes, stderr counts clipped
nodes (more than none), and every ground node of the output is finite
and within [vmin, vmax]. (Review Focus 3) The start lies within
vmax= and the first update alone clips, so the count does not depend
on where the noisy run stops. The noise explains the two lines'
better fit, so the picks show no distinct top layer and the start is
the joint fit.
T6, zero offset and reciprocity: 1000 m/s under a flat surface, a pick
with xs == xr left out and counted, and five reciprocal pairs, one off
by 10 ms, give the line of 5 pairs, rms 4.472 ms, 1 beyond 3 sigma.
(Review Focus 4)
T7, the bytes: T2's outputs the same at 1 and 4 threads; start= on
the tool's frame and hung from the surface. The refusals, each by its
line before the output exists: no surface=, a start= that does not
cover the stations, ncell=0, and a station more than dx= above the
surface; one within dx= above it is moved down and counted.
T8, the step control: T2's picks with 1 ms of seeded
noise, sigma=0.001, lammin=0.1 and niter=12, so lambda falls past the
point where an update raises chi2. chi2 over the accepted updates
never rises, stderr counts the steps halved, the run stops on a rise
after six halvings and says so, and resout= is the kept model's: its
chi2 is misout='s last. The noisy gradient shows no distinct top
layer.
T9, the six halvings: T2's truth as start=, the picks the start's own
times with 0.2 ms of seeded noise, sigma=0.0001 and
lam0=lammin=10000, so the update is the smoothing of the gradient and
every share of it raises chi2. Six steps are halved, the sixth still
raises chi2 by more than 1 percent, and the run stops at the start:
misout= the start's alone, the model and resout= those of niter=0.
The count is the limit's; where an accepted update's halvings fall
depends on the compiler's arithmetic, so T9 does not count those.

The Fresnel volumes, docs/specs/first-arrival-tomography-v1.md sect. 6:
W2, T3's block with fresnel=60 and direct=n (its subject is the
widened rows, not the start): T3's three checks hold, and chi2 <=
1.2; stderr says the run switched to thin rays, so that path is
tested: widened rows are not the derivative of
the march's times, and the update that raises chi2 still after six
halvings hands the run to thin rays from the model before it.
W3, mem=1 on T2's geometry with fresnel=30 is refused before the
output exists, by a line naming the estimate in MB and mem=1. (Review
Focus 5)
W4, the fields in chunks: T2's picks with fresnel=30 and niter=2 give
the same bytes at 1 and 4 threads, and again with a mem= between the
run's estimate less its fields and the whole estimate, where stderr
says the receivers' fields are marched in more than one chunk.
W5, fresnel=0 gives the bytes of no fresnel=: T2's picks (niter=8) and
T3's block (direct=n), every output and stderr, at 1 and 4 threads.

The adjoint method, docs/specs/first-arrival-tomography-v1.md sect. 7:
J1, the gradient: method=adjoint niter=0 gradout= on T2's picks, from
a start= of T2's gradient with 3 percent of seeded noise on its nodes,
huber=0.001, eps=1 and lam0=20, against central differences of J at
20 active coarse nodes drawn with a seed. J is evaluated here: the
data's part from gbfbtime's times through the perturbed model on the
grid (P applied in numpy), Huber's weights from the start's residuals
(resout=), and the regularization of sect. 5 in numpy, with N, M and
the mean start slowness as sect. 7 states them. Each node's relative
error is below 1e-3, and the start's chi2 from gbfbtime's times is
misout='s first.
J2, T2 with method=adjoint: chi2 <= 1.2, the rms relative error of Vp
under 3 percent over T2's covered nodes, every ground node within the
bounds, and the same bytes at 1 and 4 threads.
J3, T3's block with method=adjoint nsub=20: T3's three checks and
chi2 <= 1.2, and Vp from the two methods
within 5 percent rms of each other over the nodes covered in both.
Each method is judged by its own coverage in its own final model,
one cell, dx=, or more: the rays' by gbfbtime covout= through the
rays' model (T3's run), the adjoint's by gbfbtime gradout= with unit
wts= through the adjoint's, the summed sensitivity of the kept picks'
times. So the block's covered mean is over the nodes the adjoint's
own model covers. From the same start the adjoint's descent ends at a
higher J than the rays', the block's interior slow and outside its own
coverage (sect. 7).

The measures of trust, docs/specs/first-arrival-tomography-v1.md sect. 8,
E1 to E4 for the rays on T2's picks and options on a grid 80 m deep
(zmax=80) with eps=1: eps above 0 ties each member to its
own start, so the spread shows what the picks leave free, and on T2's
grid the nodes below the deepest ray lie within half a square of
covered ones, where the smoothing carries the recovered pattern down.
At T2's grid and eps=0 sect. 8 measures E2's ratio at 1.68 and E3's
recovery below the rays at 0.434.
E1, the ensemble repeats: nens=4 seed=7 checker=4 and every output,
on 4 threads and again on 1, give the same bytes of vp.rsf, sdout=,
covout=, secout=, wayout=, chkout= and maskout=; seed=8 gives another vp.rsf
and sdout=. The ensemble's stderr line gives the lowest and the
largest final chi2 per pick of the members, member 0's between them,
and the line that eps=0 leaves the spread below the rays to the
picks' noise is absent at eps=1; on T2's setup at eps=0 it is on
stderr word for word with nens=2, and absent with nens=1.
E2, the spread where no ray goes: over the ground nodes below the
deepest ray (covout= 0) the median of sdout= is at least 3 times its
median over the well-covered shallow nodes, those within 15 m of the
surface with covout= of 10 dx= or more.
E3, the checkerboard: on E1's run, the median of chkout= is above 0.6
over the shallow covered nodes (within 15 m of the surface, covout= of
dx= or more) and below 0.2 below the deepest ray.
E4, the mask: maskout= is NaN exactly where sect. 8's rule says,
computed here from covout=, sdout=, chkout= and the air at the
defaults covmin=1, sdmax=0.05 and chkmin=0.5, and for the rays from
wayout= at the default twoway=y, and the bytes of vp.rsf elsewhere;
some ground is masked and some is not. covout= is
gbfbtime's covout= through vp.rsf of a run with nens=1 (member 0's
model) within 1e-6 of its sum, and so with fresnel=60 on both, every
node with coverage has a sector in secout= and a way in wayout=,
secout= is a whole number from 0 to 6 and wayout= from 0 to 3, each 0
in the air.
E5, method=adjoint on T2's setup (zmax=40, eps=0): E1 with nens=3 and
E4 hold, its covout= gbfbtime's gradout= with unit wts= through member
0's model within 1e-6, and the adjoint's eps=0 line, of its coverage
and no rays, is on stderr word for word, and not with nens=1.
Refused by their lines before the output exists: secout= with
method=adjoint, sdout= with nens=1 and chkout= without checker=.
E6, rays both ways in the mask (twoway=), on a small line:
T2's picks from the shots 100 to 300 m only, the receivers still 0 to
400 m. twoway_mask_recomputes, with nens=2 checker=4 and every output,
maskout= is NaN exactly where the rule recomputed here from covout=,
sdout=, chkout=, wayout=, the air and twoway=y says, the two-way rule
leaves out nodes the others keep, and stderr counts its nodes;
twoway_beyond_shot_masked, with nens=1, the shallow covered nodes
beyond the outermost shots (x of 85 m or less, or 315 m or more) are
crossed one way only and masked; twoway_between_kept, the shallow
covered nodes between the shots, 125 to 275 m, are crossed both ways
and kept (15 m inside the outermost shot the nodes below 10 m are
still crossed one way only, as the rays from it have not come down
there yet). On E1's grid and options, twoway_off_bytes, twoway=n with
direct=n gives the maskout= of the rule without ways, recomputed here
on any platform; its sha256 is printed and not held, since the solver
and the normals use libm and the compiler may contract to fused
multiply-adds, so the bytes are the same on one platform and may
differ across platforms. twoway_adjoint_refused, method=adjoint with
twoway=y, twoway=n or wayout=, is refused before the output exists.
E7, members that do not fit (chimax=), on E1's grid and options with
checker=4: chimax_all_fit_bytes, with every member at or below 5,
chimax=1e30 and the default give the same vp.rsf, sdout= and chkout=
bytes, and the ensemble's line says "used 4 of 4"; chimax_leaves_out,
chimax= between the lowest and the largest member's chi2 (the
ensemble's line of the first run) names the largest member, and each
member it leaves out with a chi2 above chimax=, says "used k of 4",
and changes vp.rsf and chkout=; chimax_refuses_below_two, chimax=
below every member's chi2 is refused before the output exists;
chimax_bad_refused, chimax=0 and chimax=-1 are refused; and with
nens=1 chimax= below member 0's chi2 changes nothing.
E8, a member's start against the rule: D8's picks, niter=0, nens=2,
ncell=1, chimax=1e30 and lx= and lz= of 1e9 m, so that phi is the same
on every node: member 1's start (twice vp.rsf less startout=) is
within 1e-6 of the rule of the two gradients each perturbed by the
same u1 and u2 (their factors, 1 + phi included, from its joint fit
below h), the slower above h and the joint fit below, at every node.
E9, the mask's notes on T2's line: method=adjoint with maskout= says
its mask has no rule of direction and method=rays does not; with every
receiver after its shot, the note that the rule of both ways leaves
out nearly all the covered ground names twoway=n, its counts the test's
from covout= and wayout=. E5 also refuses nsub= with method=rays.

Depth below the highest surface point (sect. 1), through top_elevation:
Z1, a profile of 100 m mean elevation sloping 0.05 up its length, with
a 6 m wave on it: vp.rsf and every grid output (startout=, sdout=,
covout=, secout=, wayout=, chkout=, maskout=, gradout=) have o1 = 0
and top_elevation equal to the profile's highest elevation over the
grid's columns, to 1e-9 m, and the profile's lowest ground lies
deeper than o1 = 0 by the profile's relief. Z2, start= as one file in
both conventions, o1 = -150 without the key and o1 = 0 with
top_elevation 150: the same startout= and vp.rsf bytes. Z4, startout=
fed back as start= gives the same startout= bytes at the coarse nodes
(the nodes between them next to the surface are interpolated from
coarse values at air nodes that startout= does not carry), and the
file in today's convention, o1 = -top_elevation without the key, fed
back gives the same startout= and vp.rsf bytes in full.

D9, the start's segments: Z1's picks with their stations on its hilly
profile, where the 10 m offsets' distances differ by the elevations
alone (10.031 to 10.273 m): the start's break lies above them and v0
is above vmin=. A segment below a break spans a tenth of its largest
distance (sect. 5).

Stations at their elevation on the surface profile (sect. 9):
B2, fbtomo's part: on a flat profile, the stations on it, the start's
residuals are gbfbtime's through startout= on the grid's own surface
within 1e-12 s, and a station given the profile's elevation is one
given none. B4, T2's picks with their stations at the profile's
elevation: no station moved down, and the profile as a geometry
station table, reversed with rows repeated, the same bytes. B6,
fbtime's B6 profile, a vertex 1 m up between two columns, with
stations at the profile's elevation on it and on columns: no station
moved down.

Shortest paths in the inversion (sect. 10), solver=paths:
P1, the I1 case of fbtomo's PR #17: exact times of 800 m/s on its
line(5, 21, 40), every one of five sources over 40 m to every one of
21 receivers at another position on a flat surface, dx=1 and zmax=16,
method=rays: every node maskout= keeps is within 2 percent of 800 m/s,
by either solver.
P2, T1's case by the paths: T1's picks, exact and with its noise,
inverted with solver=paths at the default niter=: chi2 per pick at
most 1 at the end, the start's v0 and g within T1's 1 percent of the
truth, and Vp within the same 1 percent of the truth over the ground
nodes the paths cover (covout= of one dx= or more); the march's
numbers printed beside.
P2b, T1's exact picks from start= T1's truth times 0.9, which does
not fit them, at the default niter=, by either solver: at least one
update, chi2 per pick at most 1 at the end, and the rms of Vp / truth
- 1 over the nodes covered by one dx= or more at most half the
start's. (A constant start, T1's mean of 660 m/s, tests its own
illumination and not the solver: its first arrivals run along the
flat surface, no ray samples depth, and neither solver reaches chi2 1,
as sect. 10 records.)
P3, P2's exact picks with nens=3 and checker=4: every output the same
bytes at 1 and 4 threads.
P4, refused by their lines, one line each, before the output exists:
method=adjoint and fresnel= with solver=paths, and star=11.
P5, mem=: P1's line at dx=0.1 under mem=1, refused by each solver's
estimate; the paths' exceeds the march's by the edge table and each
thread's work in place of the marcher's, within the rounding of the
lines, and names the table.
P6, the edge table kept for the next model: a probe built from
tools/fbtime's sources, as gbfbtomo's outputs give a forward through a
kept table no exact comparison from outside (start= and gbfbtime read
Vp and take its inverse, which need not be the slowness the inversion
held). It fills one table for a model, then for a second on the same
ground and a third with a pocket of air, keeping its arrays; for each,
the edges and the fields, times and rows of three sources' paths are
the bytes of a fresh table's on the same model, and not those of the
first model.

The pick table of three columns (sect. 11):
N1, T1's noisy picks as (xs, xr, time): every output the bytes of
their n1 = 4 form, the distance |xr - xs|, with the fitted start by
the march and by the paths, and from P2b's start by the rays and by
method=adjoint, where the runs update; a table of n1 = 5 refused by
its line, before the output exists.

The layered start from delaytime's refractor (sect. 11):
N2, fbtomo's PR #17 tests 20 and 21: the model (delay, v2, depth) =
(0.01, 2400, 4), (0, 1, 0) and (0.01, 2400, 6) on nodes 20 m apart from
0, v1=800, on P1's line at dx=1 and ncell=1, niter=0: stderr has the
fill's line, "1 of 3 refractor= nodes", and startout= is 800 m/s above
the depth and 2400 at it and below, the depth linear in x from 4 m to
the filled 5 m at x = 20 m and on to 6 m, held beyond the end nodes,
at every node of every column (1e-12 relative); with solver=paths and
with method=adjoint startout= is the march's bytes; with nens=2 the
members perturb the layered start, whose ensemble line names no v0
and g: at pert=0 and niter=0 the mean is its bytes and the spread 0.
N3, refused by their lines, one line each, before the output exists: a
refractor= with no usable node, refractor= without v1=, refractor= with
start=, v1= without refractor=, direct= with refractor=, and a
refractor= of n1 = 4.

The weight chosen on a ladder (sect. 11), T1's noisy picks at
sigma=0.0005 from P2b's start, lmax=1000 in C1 to C3:
C1, choose=lcurve: lcurveout= holds nlambda rows of the weights lmax
(lmin / lmax)^(i / (nlambda - 1)) within 1e-12, chi2 per pick
non-increasing down the ladder (each rung from the one before it,
whose update never raises chi2), and the rung stderr names is the
corner the test computes from lcurveout= by the curvature rule on
(ln sqrt(N chi2), ln R), at its weight.
C1b, choose=lcurve on P1's line, whose start fits exactly: every rung
keeps it, no interior rung's curvature is computed, and the rung is
the middle one, nlambda / 2 from 0.
C2, choose=chi: the same ladder, its lcurveout= the bytes of C1's, the
rule's rung the smoothest of chi2 at most 1 from the same table, with
rungs above and below 1 met.
C3, choose=lcurve with nens=3 and checker=4: stderr states the chosen
weight, member 0's line runs at it alone, and vp.rsf, misout=, sdout=
and chkout= are the bytes of choose=none with lam0= and lammin= that
weight and lamfac=1, so member 0, every member and the checkerboard
run at it; every output, lcurveout= too, the same bytes at 1 and 4
threads.
C4, refused by their lines, one line each, before the output exists:
lam0= with choose=lcurve, nlambda= and lcurveout= with choose=none,
nlambda=2, lmin= at lmax=, and niter=0 with choose=chi.
C5, choose=chi by solver=paths and by method=adjoint: each runs, and
its rung is the rule's from its own lcurveout=.

Another run's agreement, the full model for the wave tools and
jointvs' rows (sect. 12):
G1, T1's noisy picks with nens=2, so that vp.rsf is the members' mean:
agree= its own run's full=, float, gives maskout= the bytes of the run
without it, and the mask's line counts 0 disagreeing: from a float
table at maxdiff=0.2 and at 1e-9, with the full= and with its values
as double, and from a double table at 0.2.
G2, agree= twice that full=: every ground node NaN in maskout=, and the
mask's line counts them all disagreeing.
G3, P1's line: agree= a full= of dx=2 against dx=1, and the dx=1
run's full= with top_elevation 1 m off, o1 half a spacing off and o2
1e-3 of a spacing off: each refused by its line, the one line on
stderr, before any output exists.
G4, refused by their lines: maxdiff= without agree=, and maxdiff=0.
U1, T1's noisy picks, a double table, under a tent of a profile, so
the grid has air, two updates: full= float, every node positive and
finite, vp.rsf's values rounded to float on the ground nodes, each air
node its column's first ground node, on vp.rsf's axes and
top_elevation, in m/s.
V1, P1's run with three cells at x = 10, 20 and 30 m and
jvsdepth=2,4, the mask keeping every ground node (covmin=0 twoway=n):
six rows (0, value, 0.1, 4, 0, cell, depth), each value within 2
percent of 800 m/s and the rows those the test computes by the rule.
With the default mask, which keeps the surface row alone, the half
rule: no row at jvsdepth=2,4 (an empty table), and at jvsdepth=0.5,1
with jvswin=1 the rows of depth 0.5 only, as the test computes.
V2, P1's run with nens=3, pert=0.3 and sdmax=10: each row's sigma
the larger of 0.05 and the mean sdout= over vp.rsf of its kept
nodes, as the test computes, with rows on both sides of 0.05; vp.rsf,
jvsout=, maskout=, sdout= and full= the same bytes at 1 and 4
threads.
V3, 33 depths refused by their line, and 32 run.
V4, the core's jointvs reads V1's rows with its cells, no row refused:
every row a P refraction attached to its cell.
V5, a geometry station table as surface=, with its line's keys, a
profile of relief and start= of Vp rising along the line: each cell
placed at (x - line_x0) line_ux + (y - line_y0) line_uy, its column 2
off the line, and the rows those the test computes there.
V6, refused by their lines, one line each, before the output exists:
jvscells=, jvsdepth=, jvswin= and jvsx= without jvsout=; jvsout=
without jvscells= or jvsdepth=; a depth of 0, one below 0, one not a
number; jvswin=0, jvsx= below 0; and jvscells= of n1 = 4.

    tests/test_fbtomo.py --build build --core <core checkout>
'''
import hashlib
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import Harness                                     # noqa: E402

SPEC   = '(docs/specs/first-arrival-tomography-v1.md sect. 5)'
SPEC2  = '(docs/specs/first-arrival-tomography-v1.md sect. 2)'
SPEC6  = '(docs/specs/first-arrival-tomography-v1.md sect. 6)'
SPEC7  = '(docs/specs/first-arrival-tomography-v1.md sect. 7)'
SPEC8  = '(docs/specs/first-arrival-tomography-v1.md sect. 8)'
SPEC10 = '(docs/specs/first-arrival-tomography-v1.md sect. 10)'

## T2 and T3's line
DX     = 2.5            # [m] the inversion grid's spacing
NCELL  = 4              # the inversion's cell, in nodes
ZMAX   = 40.0           # [m] the grid's depth below the lowest surface
XS     = np.arange(0.0, 401.0, 20.0)     # [m] the sources
XR     = np.arange(0.0, 401.0, 5.0)      # [m] the receivers
BLOCK  = (175.0, 215.0, 20.0, 40.0)      # [m] the block's x and depth extent


def elevation(x):
    '''T2's hills, m: -5 + 5 cos(2 pi (x - 195) / 400).'''
    return -5.0 + 5.0 * np.cos(2 * np.pi * (np.asarray(x) - 195.0) / 400.0)


def profile(h, name, x0=-20.0, x1=420.0, step=5.0, elev=elevation):
    px = np.arange(x0, x1 + 0.5 * step, step)
    return h.write(name, np.stack([px, elev(px)], axis=1)), px


def fit_grid(px, pe, xmin, xmax, dx=DX, ncell=NCELL, zmax=ZMAX):
    '''sect. 5's grid: (nz, nx, oz, ox) and the column tops' depths.'''
    ox = xmin - 2 * dx
    nx = int(np.ceil((xmax - xmin) / dx - 1e-9)) + 5
    nx = (nx - 1 + ncell - 1) // ncell * ncell + 1
    xc = ox + dx * np.arange(nx)
    ec = np.interp(xc, px, pe)
    oz = -ec.max() + 0.0
    nz = int(np.ceil((ec.max() - ec.min() + zmax) / dx - 1e-9)) + 1
    nz = (nz - 1 + ncell - 1) // ncell * ncell + 1
    zn = oz + dx * np.arange(nz)
    gnd = zn[None, :] >= -ec[:, None] - 1e-9 * dx
    top = oz + dx * np.argmax(gnd, axis=1)
    return nz, nx, oz, ox, xc, top


def gn_fit(d, t, v0=500.0, g=1.0, niter=60):
    '''numpy Gauss-Newton of t = (2 / g) asinh(g d / 2 v0) in (v0, g).'''
    for _ in range(niter):
        a  = g * d / (2 * v0)
        f  = 2 / g * np.arcsinh(a)
        r  = np.sqrt(1 + a * a)
        jv = -d / (v0 * v0 * r)
        jg = -2 / g ** 2 * np.arcsinh(a) + d / (g * v0 * r)
        jm = np.stack([jv, jg], axis=1)
        step = np.linalg.lstsq(jm, t - f, rcond=None)[0]
        v0, g = v0 + step[0], g + step[1]
        if abs(step[0]) < 1e-14 * v0 and abs(step[1]) < 1e-14 * g:
            break
    return v0, g


def run(h, picks, args=(), env=None, outs=()):
    '''fbtomo on a pick table: (vp as (nx, nz) or None, the side
    outputs named in outs as arrays, the process, the seconds).'''
    p    = h.write(f'pk{h.n}.rsf', picks)
    o    = h.out()
    side = {k: f'{k}{h.n}.rsf' for k in outs}
    old  = h.env
    if env:
        h.env = dict(h.env, **env)
    t0    = time.perf_counter()
    res   = h.run(list(args) + [f'{k}={v}' for k, v in side.items()] + [p, o])
    sec   = time.perf_counter() - t0
    h.env = old
    if res.returncode != 0:
        return None, {}, res, sec
    vals = {k: np.asarray(h.read(v).array, 'f8') for k, v in side.items()}
    vals['path'] = o
    return np.asarray(h.read(o).array, 'f8'), vals, res, sec


DTI  = 1e-9            # the intercept above this share of the largest time (sect. 5)
SPAN = 0.1             # the distances below a break span this share of their largest or more (sect. 5)


def direct_lines(d, t):
    '''step 1 of sect. 5's start in numpy: (x_c, t_i, v1, v2, the
    squared residuals over every pick) of the two-line fit of least
    total squared residual, the smallest break on a tie, or None for no
    direct segment; each side of a break holds 3 distinct distances or
    more, those below it spanning SPAN of their largest.'''
    u    = np.unique(d)
    best = None
    for k in range(2, u.size - 3):
        if not u[k] - u[0] >= SPAN * u[k]:
            continue
        lo = d <= u[k]
        hi = ~lo
        p1 = (d[lo] @ t[lo]) / (d[lo] @ d[lo])
        ti, p2 = np.linalg.lstsq(np.stack([np.ones(hi.sum()), d[hi]], axis=1), t[hi],
                                 rcond=None)[0]
        ssr = np.sum((t[lo] - p1 * d[lo]) ** 2) + np.sum((t[hi] - ti - p2 * d[hi]) ** 2)
        if p1 > 0 and 0 < p2 < p1 and ti > DTI * t.max() and (best is None or ssr < best[0]):
            best = (ssr, u[k], ti, 1 / p1, 1 / p2)
    return None if best is None else best[1:] + best[:1]


def t_grad(d, v0, q):
    '''t = (2 / g) asinh(g d / 2 v0), g = sqrt(q), and d / v0 at q = 0.'''
    g = np.sqrt(q)
    return d / v0 if g == 0.0 else 2 / g * np.arcsinh(g * d / (2 * v0))


def v0_at(d, t, q, v0):
    '''the least-squares v0 at a fixed q, by Gauss-Newton in v0, each
    step halved until the cost falls.'''
    c = np.sum((t_grad(d, v0, q) - t) ** 2)
    for _ in range(100):
        a    = np.sqrt(q) * d / (2 * v0)
        jv   = -d / (v0 * v0 * np.sqrt(1 + a * a))
        step = (jv @ (t - t_grad(d, v0, q))) / (jv @ jv)
        for _ in range(60):
            vn = v0 + step
            cn = np.sum((t_grad(d, vn, q) - t) ** 2) if vn > 0 else np.inf
            if cn <= c:
                break
            step *= 0.5
        else:
            break
        done  = abs(vn - v0) <= 1e-15 * v0
        v0, c = vn, cn
        if done:
            break
    return v0


def q_fit(d, t, v0=None):
    '''the least-squares q = g^2 >= 0 of t_grad, v0 fitted with it or
    held: a scan of 201 values of q from 0 (g d_max / 2 v of 0 and
    0.001 to 10) and a golden-section search about the best, so a least
    at q = 0 is found too. (v0, g).'''
    vl = (d @ d) / (d @ t)

    def cost(q):
        v = v0_at(d, t, q, vl) if v0 is None else v0
        return np.sum((t_grad(d, v, q) - t) ** 2), v

    qs = np.concatenate([[0.0], (2 * vl / d.max()) ** 2 * np.logspace(-6, 2, 200)])
    k  = int(np.argmin([cost(q)[0] for q in qs]))
    lo, hi = qs[max(k - 1, 0)], qs[min(k + 1, qs.size - 1)]
    r  = (np.sqrt(5) - 1) / 2
    for _ in range(100):
        a, b = hi - r * (hi - lo), lo + r * (hi - lo)
        if cost(a)[0] < cost(b)[0]:
            hi = b
        else:
            lo = a
    q = 0.5 * (lo + hi)
    return cost(q)[1], np.sqrt(q)


def direct_fit(d, t):
    '''sect. 5's start with direct=y in numpy, steps 1 to 4 and the
    rule of a distinct top layer, Schwarz's (1978) for two more
    parameters and a variance not known, on one level (D1's picks to
    x_c show no further layer): (v0s, gs, v0j, gj, x_c, t_i, v1, v2,
    the two lines' squared residuals, the joint fit's, the statistic n
    ln(SSR_joint / SSR_two), the threshold 2 ln n), (v0s, gs) the
    gradient of the picks at or below x_c, both free, when the
    statistic is above the threshold and None otherwise, (v0j, gj) the
    joint fit; or None for no direct segment.'''
    dl = direct_lines(d, t)
    if dl is None:
        return None
    xc, ti, v1, v2 = dl[:4]
    ssr    = np.sum(np.where(d <= xc, t - d / v1, t - ti - d / v2) ** 2)
    vj, gj = gn_fit(d, t)
    ssrj   = np.sum((t_grad(d, vj, gj * gj) - t) ** 2)
    stat   = d.size * np.log(ssrj / ssr)
    thr    = 2 * np.log(d.size)
    tail   = (vj, gj, xc, ti, v1, v2, ssr, ssrj, stat, thr)
    if not stat > thr:
        return (None, None) + tail
    seg = d <= xc
    return q_fit(d[seg], t[seg]) + tail


def start_rule(zp, a, b, reach, vmin=200.0, vmax=6000.0):
    '''sect. 5's start of a distinct top layer at depths zp below the
    surface from the direct waves' gradient a = (v0s, gs) and the joint
    fit b = (v0j, gj), the direct waves' reaching to the top layer's
    thickness reach: the slower of the two above it and the joint fit
    below, held to [vmin, vmax].'''
    sa = a[0] + a[1] * zp
    jb = b[0] + b[1] * zp
    return np.clip(np.where(zp < reach, np.minimum(sa, jb), jb), vmin, vmax)


START_DIRECT = re.compile(r"fbtomo: the start v = (\S+) \+ (\S+) z' m/s, z' the depth below the "
                          r"surface, the direct waves' gradient fitted to the (\d+) picks to (\S+) m "
                          r"\(t = d / (\S+) m/s there, then t = (\S+) ms \+ d / (\S+) m/s; n "
                          r"ln\(SSR_joint / SSR_two\) = (\S+), above 2 ln n = (\S+)\), a top layer "
                          r"(\S+) m thick, (?:the only break the picks show|the innermost of the "
                          r"(\d+) breaks the picks show, the others? at (.+?) m), to z' = (\S+) m, "
                          r"(?:(where the joint fit becomes the slower)|the top layer's thickness "
                          r"from the intercept time), and below it v = (\S+) \+ (\S+) z' m/s, the "
                          r"joint fit to all (\d+) picks"
                          ## the joint fit the slower at the surface: the direct waves'
                          ## gradient the slower from j_zx to the reach j_h, or nowhere
                          r"|fbtomo: the start v = (?P<j_v0>\S+) \+ (?P<j_g>\S+) z' m/s, z' the "
                          r"depth below the surface, the joint fit to all (?P<j_n>\d+) picks, "
                          r"(?:but from z' = (?P<j_zx>\S+) m to z' = (?P<j_h>\S+) m, the top "
                          r"layer's thickness from the intercept time, v = (?P<j_v0b>\S+) \+ "
                          r"(?P<j_gb>\S+) z' m/s, the slower there|slower than v = (?P<j_v0c>\S+) "
                          r"\+ (?P<j_gc>\S+) z' m/s to z' = (?P<j_hc>\S+) m, the top layer's "
                          r"thickness from the intercept time), the direct waves' gradient fitted "
                          r"to the (?P<j_nseg>\d+) picks to (?P<j_xc>\S+) m \(t = d / "
                          r"(?P<j_v1>\S+) m/s there, then t = (?P<j_ti>\S+) ms \+ d / "
                          r"(?P<j_v2>\S+) m/s; n ln\(SSR_joint / SSR_two\) = (?P<j_stat>\S+), "
                          r"above 2 ln n = "
                          r"(?P<j_thr>\S+)\), a top layer (?P<j_th>\S+) m thick, (?:the only break "
                          r"the picks show|the innermost of the (?P<j_nb>\d+) breaks the picks "
                          r"show, the others? at (?P<j_xo>.+?) m), \d+ active node")
NO_DIRECT    = re.compile(r'fbtomo: the picks show no direct segment, .*, so the start is the '
                          r'joint fit to every pick, as direct=n ' + re.escape(SPEC))
NO_LAYER     = re.compile(r"fbtomo: the picks show no distinct top layer: one gradient fits them "
                          r"as well as two lines, given their noise, n ln\(SSR_joint / SSR_two\) "
                          r"= (\S+) not above 2 ln n = (\S+) .*, so the start is the joint fit to "
                          r"every pick, as direct=n " + re.escape(SPEC))
CELL_NOTE    = re.compile(r'fbtomo: the direct waves show a top layer (\S+) m thick, .* and the '
                          r'cells are (\S+) m deep, more than h / 2: .* ' + re.escape(SPEC))
RADIUS_NOTE  = re.compile(r'fbtomo: the march starts each source from straight rays within \S+ '
                          r'node spacings, (\S+) m at dx=\S+, past the direct waves\' crossover '
                          r'at (\S+) m: .* ' + re.escape(SPEC2))


def joint_first(m):
    '''whether a START_DIRECT match is the line of the joint fit
    slower at the surface.'''
    return m.group(1) is None


def breaks(m):
    '''the breaks a START_DIRECT match names: (their count, the outer
    ones' x_c in m, outermost first), (0, []) for no match.'''
    if m is None:
        return 0, []
    nb, xo = (m.group('j_nb'), m.group('j_xo')) if joint_first(m) else (m.group(11), m.group(12))
    if nb is None:
        return 1, []
    return int(nb), [float(x) for x in re.split(r', | and ', xo)]


def start_pair(m):
    '''the two gradients a START_DIRECT match names: (v0, g, v0b, gb,
    the depth where the second becomes the slower or None, the direct
    waves' reach), v0 + g z' the one slower at the surface.'''
    if joint_first(m):
        a, b = float(m.group('j_v0')), float(m.group('j_g'))
        if m.group('j_zx') is not None:
            return (a, b, float(m.group('j_v0b')), float(m.group('j_gb')), float(m.group('j_zx')),
                    float(m.group('j_h')))
        return a, b, float(m.group('j_v0c')), float(m.group('j_gc')), None, float(m.group('j_hc'))
    a, b, c, d = (float(m.group(k)) for k in (1, 2, 15, 16))
    if m.group(14) is not None:
        return a, b, c, d, float(m.group(13)), float(m.group(10))
    return a, b, c, d, None, float(m.group(13))


def start_grads(m):
    '''the direct waves' gradient, the joint fit and the reach a
    START_DIRECT match names: ((v0s, gs), (v0j, gj), h).'''
    v0, g, v0b, gb, _, rh = start_pair(m)
    return ((v0b, gb), (v0, g), rh) if joint_first(m) else ((v0, g), (v0b, gb), rh)


def pair_ok(m):
    '''whether a START_DIRECT match's first gradient is the slower at z'
    = 0, and its crossing above the reach, or none above it, follows
    from its numbers: (ok, the depth where they cross, inf for none).'''
    a, b, c, d, zx, rh = start_pair(m)
    z  = (c - a) / (b - d) if b > d else np.inf
    ok = a <= c and (abs(zx / z - 1) < 1e-3 and zx < rh * (1 + 5e-3) if zx is not None
                     else not 0.0 < z < rh * (1 - 1e-3))
    return ok, z


def start_check(st, m, ncell=NCELL, dz=DX):
    '''the largest relative difference of startout= at the coarse
    nodes of a flat line, the surface at 0, from sect. 5's start
    recomputed from the start line m's numbers, the reach included.'''
    c  = st[::ncell, ::ncell]
    zp = dz * ncell * np.arange(c.shape[1])
    a, b, rh = start_grads(m)
    v  = np.broadcast_to(start_rule(zp, a, b, rh), c.shape)
    gd = c > 0
    return np.abs(c[gd] / v[gd] - 1).max()


def start_column(vp, st, dz=2.5):
    '''v0 and g from startout='s middle column at the coarse nodes, and
    the column's gradients between them.'''
    col = st[vp.shape[0] // 2 // NCELL * NCELL]
    zc  = dz * np.arange(0, col.size, NCELL)
    vc  = col[::NCELL]
    gv  = (vc[1:] - vc[0]) / zc[1:]
    return vc[0], gv[-1], gv


T1_V0G = (600.0, 2.0)  # [m/s, 1/s] T1's gradient


def t1_case(h, name='t1s.rsf'):
    '''T1's flat surface and its rows, with the distances and the times
    exact and with 0.5 ms of seeded noise: (surface, rows, d, exact,
    noisy).'''
    v0, g = T1_V0G
    s, _  = profile(h, name, -20.0, 420.0, 20.0, elev=lambda x: 0.0 * x)
    rows  = [(xs, xr, abs(xr - xs), 0.0) for xs in np.arange(0.0, 401.0, 50.0)
             for xr in np.arange(0.0, 401.0, 10.0) if xr != xs]
    rows  = np.array(rows)
    d     = rows[:, 2]
    exact = 2 / g * np.arcsinh(g * d / (2 * v0))
    noisy = exact + np.random.default_rng(20261228).normal(0.0, 5e-4, d.size)
    return s, rows, d, exact, noisy


def t1_start(h):
    v0, g = T1_V0G
    s, rows, d, exact, noisy = t1_case(h)
    args  = [f'surface={s}', 'dx=2.5', 'zmax=60', 'niter=0']
    for name, t in (('exact', exact), ('noisy', noisy)):
        pk = rows.copy()
        pk[:, 3] = t

        ## direct=n: the joint fit against numpy's Gauss-Newton
        vp, side, p, _ = run(h, pk, args + ['direct=n'], outs=('startout',))
        h.check(f'T1 direct=n {name} runs', vp is not None, p.stderr.decode())
        if vp is None:
            return
        ve, ge, gv = start_column(vp, side['startout'])
        vn, gnum   = gn_fit(d, t)
        h.check(f'T1 direct=n {name} the column is linear at the coarse nodes',
                np.abs(gv / ge - 1).max() < 1e-9, f'{gv}')
        h.check(f'T1 direct=n {name} v0 and g within 1 percent of the truth',
                abs(ve / v0 - 1) < 0.01 and abs(ge / g - 1) < 0.01, f'{ve} {ge}')
        h.check(f'T1 direct=n {name} v0 and g within 1e-6 of numpy Gauss-Newton',
                abs(ve / vn - 1) < 1e-6 and abs(ge / gnum - 1) < 1e-6,
                f'{ve} {ge} against {vn} {gnum}')
        print(f'  T1 direct=n {name}: v0 {ve:.8f} g {ge:.8f}; numpy {vn:.8f} {gnum:.8f}; '
              f'relative {abs(ve / vn - 1):.2e} {abs(ge / gnum - 1):.2e} (1e-6), against the '
              f'truth {100 * abs(ve / v0 - 1):.3f} {100 * abs(ge / g - 1):.3f} percent (1)')

        ## direct=y, the default: a plain gradient shows no distinct top
        ## layer, so the start is the joint fit
        sn = side['startout']
        vp, side, p, _ = run(h, pk, args, outs=('startout',))
        err = p.stderr.decode()
        h.check(f'T1 direct=y {name} runs', vp is not None, err)
        if vp is None:
            return
        m    = NO_LAYER.search(err)
        same = side['startout'].tobytes() == sn.tobytes()
        h.check(f'T1 direct=y {name} stderr says the picks show no distinct top layer',
                m is not None, err)
        h.check(f'T1 direct=y {name} startout= is the bytes of direct=n\'s', same)
        print(f'  T1 direct=y {name}: no distinct top layer {m is not None}, n ln(SSR_joint / '
              f'SSR_two) {m.group(1) if m else "?"} against 2 ln n {m.group(2) if m else "?"}; '
              f'startout= the bytes of direct=n\'s {same}')


## D1 to D5's line
D1_LAYER = (700.0, 12.0, 2000.0)                 # [m/s, m, m/s] the top layer and the half space
D1_FDX   = 0.5                                   # [m] gbfbtime's grid
D1_XS    = np.arange(0.0, 401.0, 50.0)           # [m] the sources
D1_XR    = np.arange(0.0, 401.0, 2.5)            # [m] the receivers

## D6's line
D6_LAYERS = (600.0, 10.0, 1800.0, 100.0, 3500.0)  # [m/s, m, m/s, m, m/s] two layers on a half space
D6_XS     = np.arange(0.0, 1201.0, 100.0)         # [m] the sources
D6_XR     = np.arange(0.0, 1201.0, 2.5)           # [m] the receivers

## D7 and D8's models, on D1's line
D7_LAYER  = (500.0, 30.0, 12.0, 2000.0)           # [m/s, 1/s, m, m/s] v0 + g z to the base, below
D8_LAYER  = (900.0, 8.0, 1000.0, 80.0)            # [m/s, m, m/s, 1/s] the top layer, v0 + g z below
D8_ZMAX   = 60.0                                  # [m] gbfbtime's grid for D8's picks


def layer_picks(h, name, vel, xs=D1_XS, xr=D1_XR, zmax=40.0):
    '''D1's line, or sources xs and receivers xr over a model zmax deep:
    (the surface, the n1 = 4 picks with gbfbtime's times through
    vel(depth) under a flat surface, or None).'''
    s    = flat(h, f'{name}s.rsf', xr.max() + 20.0)
    rows = np.array([(a, b, abs(b - a), 0.0) for a in xs for b in xr if b != a])
    nx   = int(round(xr.max() / D1_FDX)) + 1
    zn   = D1_FDX * np.arange(int(round(zmax / D1_FDX)) + 1)
    v    = np.repeat(vel(zn)[None, :], nx, axis=0)
    vf   = h.write(f'{name}v.rsf', v, axes=[(zn.size, D1_FDX, 0.0), (nx, D1_FDX, 0.0)])
    pk   = h.write(f'{name}pk.rsf', rows)
    o    = h.out()
    p    = h.run([f'picks={pk}', vf, o], tool='fbtime')
    h.check(f'{name} fbtime runs', p.returncode == 0, p.stderr.decode())
    if p.returncode != 0:
        return s, None
    rows[:, 3] = np.asarray(h.read(o).array, 'f8').reshape(rows.shape)[:, 3]
    return s, rows


def d_direct(h):
    '''D1 to D5.'''
    v1, z1, v2 = D1_LAYER
    s, rows = layer_picks(h, 'D1', lambda z: np.where(z < z1 - 1e-9, v1, v2))
    if rows is None:
        return
    base = [f'surface={s}', 'zmax=40', 'niter=0']

    def one(extra):
        vp, side, p, _ = run(h, rows, base + list(extra), outs=('startout',))
        return vp, side, p.stderr.decode()

    ## D1: v0 from the direct waves, and the top layer's thickness
    vy, sy, ey = one(['dx=2.5'])
    vn, sn, en = one(['dx=2.5', 'direct=n'])
    h.check('D1 runs', vy is not None and vn is not None, ey + en)
    if vy is None or vn is None:
        return
    v0y = start_column(vy, sy['startout'])[0]
    v0n = start_column(vn, sn['startout'])[0]
    cn  = CELL_NOTE.search(ey)
    hh  = float(cn.group(1)) if cn else np.nan
    h.check('D1 direct=y v0 within 5 percent of 700', abs(v0y / v1 - 1) < 0.05, f'{v0y}')
    h.check('D1 direct=y stderr\'s h within 20 percent of 12 m', abs(hh / z1 - 1) < 0.2, ey)
    h.check('D1 direct=n v0 above 910 m/s', v0n > 1.3 * v1, f'{v0n}')
    m = START_DIRECT.search(ey)
    print(f'  D1 direct=y v0 {v0y:.2f} m/s (5 percent of {v1:g}), h {hh:g} m (20 percent of '
          f'{z1:g}); direct=n v0 {v0n:.2f} (above {1.3 * v1:g}); '
          + (f'x_c {m.group(4)} m, v1 {m.group(5)}, t_i {m.group(6)} ms, v2 {m.group(7)}'
             if m else 'no start line of the direct waves'))

    ## the picks to x_c show no further layer; the start is sect. 5's
    ## rule from the line's two gradients at every coarse ground node,
    ## and nowhere faster than direct=n's
    gd = sn['startout'] > 0
    h.check('D1 direct=y the start\'s line shows one break', breaks(m)[0] == 1, ey)
    h.check('D1 direct=y startout= is the rule of the start line\'s two gradients at every '
            'coarse ground node', m is not None and start_check(sy['startout'], m) < 1e-5, ey)
    h.check('D1 direct=y startout= is nowhere faster than direct=n\'s',
            np.all(sy['startout'][gd] <= sn['startout'][gd]))
    h.check('D1 direct=y the start\'s line names both gradients and the reach, no crossing above '
            'it as their numbers give', m is not None and pair_ok(m)[0], ey)
    if m is not None:
        p0, p1, q0, q1, zx, rh = start_pair(m)
        print(f'  D1 the start {p0:g} + {p1:g} z\' to ' + (f'z\' = {zx:g} m, where they cross'
              if zx is not None else f'the reach z\' = {rh:g} m') + f', then {q0:g} + {q1:g} z\'; '
              f'startout= against the rule {start_check(sy["startout"], m):.1e} (1e-5)')

    ## D1 with T1's 0.5 ms of seeded noise: the start within 1e-6 of the
    ## numpy reference of steps 1 to 4 at every coarse node, and the
    ## rule of a distinct top layer from both sums of squares
    noisy = rows.copy()
    noisy[:, 3] += np.random.default_rng(20261228).normal(0.0, 5e-4, rows.shape[0])
    vz, sz, pz, _ = run(h, noisy, base + ['dx=2.5'], outs=('startout',))
    ez = pz.stderr.decode()
    h.check('D1 noisy runs', vz is not None, ez)
    ref = direct_fit(rows[:, 2], noisy[:, 3])
    h.check('D1 noisy numpy\'s reference finds a direct segment', ref is not None)
    if vz is not None and ref is not None:
        vs, gs, vj, gj, xc, ti, r1, r2, ssr, ssrj, stat, thr = ref
        mz = START_DIRECT.search(ez)
        cz = sz['startout'][::NCELL, ::NCELL]
        zp = DX * NCELL * np.arange(cz.shape[1])
        rh   = ti * r1 * r2 / (2 * np.sqrt(r2 * r2 - r1 * r1))
        want = start_rule(zp, (vs, gs), (vj, gj), rh) if vs is not None else zp
        rel  = np.abs(cz / want[None, :] - 1).max()

        def near(k, x, tol):
            return abs(float(mz.group(k)) / x - 1) < tol

        h.check('D1 noisy numpy\'s statistic n ln(SSR_joint / SSR_two) is above 2 ln n, a '
                'distinct top layer', stat > thr, f'{stat} {thr}')
        h.check('D1 noisy startout= within 1e-6 of the numpy reference of steps 1 to 4 at every '
                'coarse node', rel < 1e-6, f'{rel}')
        h.check('D1 noisy the start\'s line names the reference\'s segment, its statistic and '
                'the threshold', mz is not None and float(mz.group(4)) == xc
                and int(mz.group(3)) == int(np.sum(rows[:, 2] <= xc)) and near(5, r1, 1e-5)
                and near(6, 1e3 * ti, 1e-5) and near(7, r2, 1e-5) and near(8, stat, 1e-3)
                and near(9, thr, 1e-3), ez)
        h.check('D1 noisy the start\'s line shows one break', breaks(mz)[0] == 1, ez)
        print(f'  D1 noisy: numpy\'s gradients {vs:.8f} + {gs:.3e} z\' (the segment, to h = '
              f'{rh:.4g} m) and {vj:.8f} + {gj:.8f} z\' (the joint fit); startout= at '
              f'the coarse nodes within {rel:.2e} of them (1e-6); the segment to x_c = '
              f'{xc:g} m, t = d / {r1:.6g} then {1e3 * ti:.6g} ms + d / {r2:.6g}; SSR '
              f'{ssr:.6g} s^2 for the two lines, {ssrj:.6g} for one gradient, n ln of their '
              f'ratio {stat:.6g} against 2 ln n {thr:.4g}; the line\'s '
              + (f'{mz.group(8)} and {mz.group(9)}' if mz else 'statistic missing'))

    ## D3: cells deeper than h / 2 have the note of sect. 5, at most h / 2 none
    v2c, _, e2c = one(['dx=2.5', 'ncell=2'])
    h.check('D3 ncell=4 at dx=2.5 has the cells\' note (sect. 5)',
            cn is not None and float(cn.group(2)) == 10.0, ey)
    h.check('D3 ncell=2 at dx=2.5 has none', v2c is not None
            and 'the direct waves show a top layer' not in e2c, e2c)

    ## D4: 6 node spacings past the crossover have the note of sect. 2
    v6, _, e6 = one(['dx=6'])
    r6 = RADIUS_NOTE.search(e6)
    h.check('D4 dx=6 has the start radius\'s note (sect. 2)', v6 is not None and r6 is not None
            and float(r6.group(1)) == 36.0 and m is not None and r6.group(2) == m.group(4), e6)
    h.check('D4 dx=2.5 has none', 'the march starts each source from straight rays' not in ey,
            ey)

    ## D2: a constant velocity shows no direct segment, gbfbtime's times
    ## and d / 1500 exactly, whose two lines agree to rounding
    s2, rows2 = layer_picks(h, 'D2', lambda z: np.full(z.shape, 1500.0))
    if rows2 is not None:
        a2    = [f'surface={s2}', 'dx=2.5', 'zmax=40', 'niter=0']
        exact = rows2.copy()
        exact[:, 3] = exact[:, 2] / 1500.0
        for name, pk in (('gbfbtime', rows2), ('d / 1500', exact)):
            vy2, sy2, py2, _ = run(h, pk, a2, outs=('startout',))
            vn2, sn2, pn2, _ = run(h, pk, a2 + ['direct=n'], outs=('startout',))
            e2 = py2.stderr.decode()
            h.check(f'D2 {name} runs', vy2 is not None and vn2 is not None,
                    e2 + pn2.stderr.decode())
            if vy2 is None or vn2 is None:
                continue
            same = sy2['startout'].tobytes() == sn2['startout'].tobytes()
            h.check(f'D2 {name} stderr says the picks show no direct segment',
                    NO_DIRECT.search(e2) is not None, e2)
            h.check(f'D2 {name} startout= is the bytes of direct=n\'s', same)
            print(f'  D2 {name}: no direct segment {NO_DIRECT.search(e2) is not None}; startout= '
                  f'the bytes of direct=n\'s {same}')

    ## D5: direct= given with start= is refused
    st = h.write('D5st.rsf', np.full((1, 17), 1000.0), axes=[(17, 2.5, 0.0), (1, 1.0, 0.0)])
    for what in ('direct=y', 'direct=n'):
        p0  = h.write(f'd5{h.n}.rsf', rows)
        o   = h.out()
        res = h.run(base + ['dx=2.5', f'start={st}', 'frame=ground', what, p0, o])
        err = res.stderr.decode()
        h.check(f'D5 {what} with start=: refused (sect. 5)',
                res.returncode == 1 and SPEC in err and 'direct=' in err, err)
        h.check(f'D5 {what} with start=: before the output exists', not h.exists(o))


def d6_nested(h):
    '''D6, a top layer under a long line's deeper refractor.'''
    a1, z1, a2, z2, a3 = D6_LAYERS
    s, rows = layer_picks(h, 'D6', lambda z: np.where(z < z1 - 1e-9, a1,
                                                      np.where(z < z2 - 1e-9, a2, a3)),
                          D6_XS, D6_XR, z2 + 40.0)
    if rows is None:
        return
    rows[:, 3] += np.random.default_rng(20261228).normal(0.0, 5e-4, rows.shape[0])
    args = [f'surface={s}', 'zmax=40', 'niter=0', 'dx=2.5']
    vp, side, p, _ = run(h, rows, args, outs=('startout',))
    vn, sn, pn, _  = run(h, rows, args + ['direct=n'], outs=('startout',))
    err = p.stderr.decode()
    h.check('D6 runs', vp is not None and vn is not None, err + pn.stderr.decode())
    if vp is None or vn is None:
        return
    v0 = start_column(vp, side['startout'])[0]
    m  = START_DIRECT.search(err)
    nb, xo = breaks(m)
    hh = float(m.group(10)) if m else np.nan

    ## numpy's two-line fit on every pick breaks at the deeper
    ## refractor, and again on the picks to that break at the top layer
    d, t = rows[:, 2], rows[:, 3]
    x0   = direct_lines(d, t)[0]
    x1   = direct_lines(d[d <= x0], t[d <= x0])[0]
    h.check('D6 stderr shows two breaks, the outer one\'s x_c named, both numpy\'s',
            nb == 2 and len(xo) == 1 and abs(xo[0] / x0 - 1) < 1e-5
            and abs(float(m.group(4)) / x1 - 1) < 1e-5, err)
    h.check('D6 v0 within 5 percent of 600', abs(v0 / a1 - 1) < 0.05, f'{v0}')
    h.check('D6 stderr\'s h within 20 percent of 10 m', abs(hh / z1 - 1) < 0.2, err)

    ## the start: the rule of the line's two gradients and the reach at
    ## every coarse ground node, the joint fit's bytes at or below the
    ## reach (the reach's guard), and nowhere faster than direct=n's
    gd  = sn['startout'] > 0
    p0, p1, q0, q1, zx, rh = start_pair(m) if m else (np.nan,) * 4 + (None, np.nan)
    rel = start_check(side['startout'], m) if m else np.inf
    cy  = side['startout'][::NCELL, ::NCELL]
    cn  = sn['startout'][::NCELL, ::NCELL]
    low = (DX * NCELL * np.arange(cy.shape[1]) >= rh)[None, :] & (cn > 0)
    h.check('D6 the start\'s line names both gradients and the reach, no crossing above it as '
            'their numbers give', m is not None and zx is None and pair_ok(m)[0], err)
    h.check('D6 startout= is the rule of the start line\'s two gradients and the reach at every '
            'coarse ground node', rel < 1e-5, f'{rel}')
    h.check('D6 startout= is the joint fit\'s, direct=n\'s bytes, at every coarse ground node at '
            'or below the reach', low.any() and cy[low].tobytes() == cn[low].tobytes(), f'{rh}')
    h.check('D6 startout= is nowhere faster than direct=n\'s',
            np.all(side['startout'][gd] <= sn['startout'][gd]))
    print(f'  D6 {rows.shape[0]} picks: v0 {v0:.2f} m/s (5 percent of {a1:g}), h {hh:g} m (20 '
          f'percent of {z1:g}); numpy\'s breaks at {x0:g} and {x1:g} m; '
          + (f'the line\'s {nb} breaks, the outer at {xo}, the segment to {m.group(4)} m, v1 '
             f'{m.group(5)}, t_i {m.group(6)} ms, v2 {m.group(7)}, n ln(SSR_joint / SSR_two) '
             f'{m.group(8)} against 2 ln n {m.group(9)}; the start {p0:g} + {p1:g} z\' to the reach '
             f'z\' = {rh:g} m, then {q0:g} + {q1:g} z\'; startout= against the rule {rel:.1e} '
             f'(1e-5), {low.sum()} coarse nodes at or below the reach'
             if m else 'no start line of the direct waves'))

    ## M1: D6's line on a grid deep enough for its 1800 and 3500 m/s
    ## layers, inverted with T2's options: the start's final chi2 within
    ## 1.5 times direct=n's
    deep = [f'surface={s}', 'dx=2.5', 'zmax=140', 'sigma=0.0005', 'niter=8']
    v8, s8, p8, t8 = run(h, rows, deep, env={'OMP_NUM_THREADS': '4'}, outs=('misout',))
    n8, m8, q8, u8 = run(h, rows, deep + ['direct=n'], env={'OMP_NUM_THREADS': '4'},
                         outs=('misout',))
    h.check('M1 runs', v8 is not None and n8 is not None, p8.stderr.decode() + q8.stderr.decode())
    if v8 is None or n8 is None:
        return
    cy8, cn8 = s8['misout'][-1], m8['misout'][-1]
    h.check('M1 D6 on a 140 m grid: the final chi2 within 1.5 times direct=n\'s', cy8 <= 1.5 * cn8,
            f'{cy8} against {cn8}')
    print(f'  M1 D6 at zmax=140: chi2 {s8["misout"][0]:.4g} to {cy8:.4g} after '
          f'{s8["misout"].size - 1} updates, direct=n {m8["misout"][0]:.4g} to {cn8:.4g} after '
          f'{m8["misout"].size - 1}: {cy8 / cn8:.3f} times (1.5); {t8 + u8:.2f} s')


def d7_gradient_layer(h):
    '''D7, a top layer with a gradient of its own, on D1's line.'''
    a0, ag, z1, v2 = D7_LAYER
    s, rows = layer_picks(h, 'D7', lambda z: np.where(z < z1 - 1e-9, a0 + ag * z, v2))
    if rows is None:
        return
    rows[:, 3] += np.random.default_rng(20261228).normal(0.0, 5e-4, rows.shape[0])
    vp, side, p, _ = run(h, rows, [f'surface={s}', 'zmax=40', 'niter=0', 'dx=2.5'],
                         outs=('startout',))
    err = p.stderr.decode()
    ref = direct_fit(rows[:, 2], rows[:, 3])
    h.check('D7 runs', vp is not None, err)
    h.check('D7 numpy\'s reference shows a distinct top layer',
            ref is not None and ref[0] is not None)
    if vp is None or ref is None or ref[0] is None:
        return
    vs, gs, vj, gj, xc, ti, r1, r2, ssr, ssrj, stat, thr = ref
    m   = START_DIRECT.search(err)
    cz  = side['startout'][::NCELL, ::NCELL]
    zp  = DX * NCELL * np.arange(cz.shape[1])
    rh  = ti * r1 * r2 / (2 * np.sqrt(r2 * r2 - r1 * r1))
    rel = np.abs(cz / start_rule(zp, (vs, gs), (vj, gj), rh)[None, :] - 1).max()

    def near(k, x, tol):
        return abs(float(m.group(k)) / x - 1) < tol

    h.check('D7 the direct waves\' gradient is above zero and the slower at the surface, in numpy '
            'and on the start\'s line', gs > 0 and vs < vj and m is not None and not joint_first(m)
            and float(m.group(2)) > 0, err)
    h.check('D7 startout= within 1e-6 of the numpy reference of steps 1 to 4 at every coarse node',
            rel < 1e-6, f'{rel}')
    h.check('D7 the start\'s line names the reference\'s two gradients, to its 6 digits, and '
            'segment',
            m is not None and near(1, vs, 1e-5) and near(2, gs, 1e-5) and near(15, vj, 1e-5)
            and near(16, gj, 1e-5) and float(m.group(4)) == xc and breaks(m)[0] == 1, err)
    print(f'  D7 numpy\'s gradients {vs:.6f} + {gs:.6f} z\' (the segment to x_c = {xc:g} m, to h = '
          f'{rh:.4g} m) and {vj:.6f} + {gj:.6f} z\' (the joint fit), the statistic {stat:.6g} '
          f'against {thr:.4g}; startout= at the coarse nodes within {rel:.2e} of them (1e-6)')


def d8_joint_first(h):
    '''D8, the joint fit the slower at the surface, on D1's line:
    (the surface, D8's picks) for E8, or None.'''
    v1, z1, vb, gb = D8_LAYER
    s, rows = layer_picks(h, 'D8', lambda z: np.where(z < z1 - 1e-9, v1, vb + gb * (z - z1)),
                          zmax=D8_ZMAX)
    if rows is None:
        return None
    rows[:, 3] += np.random.default_rng(20261228).normal(0.0, 5e-4, rows.shape[0])
    args = [f'surface={s}', 'zmax=40', 'niter=0', 'dx=2.5']
    vp, side, p, _ = run(h, rows, args, outs=('startout',))
    vn, sn, pn, _  = run(h, rows, args + ['direct=n'], outs=('startout',))
    err = p.stderr.decode()
    h.check('D8 runs', vp is not None and vn is not None, err + pn.stderr.decode())
    if vp is None or vn is None:
        return None
    m = START_DIRECT.search(err)
    h.check('D8 the start\'s line is the joint fit\'s, the slower at the surface',
            m is not None and joint_first(m), err)
    if m is None or not joint_first(m):
        return None
    (vs, gs), (vj, gj), rh = start_grads(m)
    ok, z = pair_ok(m)
    jn  = start_column(vn, sn['startout'])
    rel = start_check(side['startout'], m)
    gd  = sn['startout'] > 0
    h.check('D8 the start\'s line names both gradients and the reach, and where the direct waves\' '
            'becomes the slower as their numbers give', ok and m.group('j_zx') is not None, err)
    h.check('D8 the joint fit the line names is direct=n\'s start',
            abs(vj / jn[0] - 1) < 1e-5 and abs(gj / jn[1] - 1) < 1e-5,
            f'{vj} {gj} against {jn[:2]}')
    h.check('D8 startout= is the rule of the start line\'s two gradients and the reach at every '
            'coarse ground node', rel < 1e-5, f'{rel}')
    h.check('D8 startout= is nowhere faster than direct=n\'s',
            np.all(side['startout'][gd] <= sn['startout'][gd]))
    print(f'  D8 the start {vj:g} + {gj:g} z\', the joint fit, then from z\' = {z:.4g} m to the '
          f'reach {rh:g} m the direct waves\' {vs:g} + {gs:g} z\', breaks {breaks(m)}; startout= '
          f'against the rule {rel:.1e} (1e-5)')
    return s, rows


def e8_member_start(h, d8):
    '''E8, a member's start against the rule of sect. 8, on D8's picks.'''
    s, rows = d8
    args = [f'surface={s}', 'zmax=40', 'niter=0', 'dx=2.5', 'ncell=1', 'nens=2', 'chimax=1e30',
            'lx=1e9', 'lz=1e9']
    vp, side, p, _ = run(h, rows, args, outs=('startout',))
    err = p.stderr.decode()
    m   = START_DIRECT.search(err)
    h.check('E8 runs', vp is not None and m is not None, err)
    if vp is None or m is None:
        return
    ## member 1's start, from the mean of the two at niter=0: with
    ## lengths of 1e9 m phi is the same on every node, so the start is
    ## 1 + phi times the rule of the two gradients each perturbed alike,
    ## and the joint fit's line below the reach gives v0's and g's
    ## factors, 1 + phi included
    a, b, rh = start_grads(m)
    v1  = 2 * vp - side['startout']
    zp  = DX * np.arange(v1.shape[1])
    low = np.broadcast_to(zp >= rh, v1.shape)
    zl  = np.broadcast_to(zp, v1.shape)[low]
    i0, i1 = np.linalg.lstsq(np.stack([np.ones(zl.size), zl], axis=1), v1[low], rcond=None)[0]
    ra, rb = i0 / b[0], i1 / b[1]
    want = start_rule(zp, (a[0] * ra, a[1] * rb), (b[0] * ra, b[1] * rb), rh)
    rel  = np.abs(v1 / want[None, :] - 1).max()
    h.check('E8 member 1\'s start is the rule of the two gradients perturbed alike, the slower '
            'above the reach and the joint fit below, at every node', rel < 1e-6, f'{rel}')
    h.check('E8 member 1\'s v0 and g are perturbed, each its own way',
            abs(ra - 1) > 1e-3 and abs(rb - 1) > 1e-3 and abs(ra / rb - 1) > 1e-3, f'{ra} {rb}')
    print(f'  E8 member 1: v0 and g times {ra:.6f} and {rb:.6f} (1 + phi included); its start '
          f'within {rel:.1e} of the rule (1e-6) over {v1.size} nodes')


def truth(xn, zn, zs, block=False):
    '''T2's model on nodes xn by zn, zs the surface's depth at each
    column: (vel as (nx, nz) with air 0, the ground).'''
    zp  = zn[None, :] - zs[:, None]
    gnd = zp >= -1e-9
    vel = 800.0 + 1.5 * np.where(gnd, zp, 0.0)
    if block:
        x0, x1, z0, z1 = BLOCK
        inb = ((xn[:, None] >= x0 - 1e-9) & (xn[:, None] <= x1 + 1e-9)
               & (zn[None, :] >= z0 - 1e-9) & (zn[None, :] <= z1 + 1e-9))
        vel = np.where(inb, 2000.0, vel)
    return np.where(gnd, vel, 0.0), gnd


def line_case(h, name, block=False):
    '''T2 or T3's picks and grids: the surface's path, the n1 = 6
    table with the times through the fine truth (zero offsets and two
    bad times included), the grid of sect. 5 and the truth on it.'''
    s, px = profile(h, f'{name}s.rsf')
    pe    = elevation(px)
    nz, nx, oz, ox, xc, top = fit_grid(px, pe, 0.0, 400.0)
    ## each station on the grid's surface at its column
    zst  = {x: top[int(round((x - ox) / DX))] for x in XR}
    rows = np.array([(xs, -zst[xs], xr, -zst[xr], abs(xr - xs), 0.0) for xs in XS for xr in XR])
    ## the truth at 1.25 m, its nodes those of the grid and one between
    xf   = ox + 0.5 * DX * np.arange(2 * nx - 1)
    zf   = oz + 0.5 * DX * np.arange(2 * nz - 1)
    vf, _ = truth(xf, zf, -np.interp(xf, px, pe), block)
    vff  = h.write(f'{name}tf.rsf', vf, axes=[(zf.size, 0.5 * DX, oz), (xf.size, 0.5 * DX, ox)])
    pk   = h.write(f'{name}pk.rsf', rows)
    o    = h.out()
    p    = h.run([f'picks={pk}', vff, o], tool='fbtime')
    h.check(f'{name} fbtime runs on the truth', p.returncode == 0, p.stderr.decode())
    if p.returncode != 0:
        return None
    rows[:, 5] = np.asarray(h.read(o).array, 'f8').reshape(rows.shape)[:, 5]
    ## two rows with bad times, left out with the zero offsets
    bad  = rows[[30, 31]].copy()
    bad[0, 5] = np.nan
    bad[1, 5] = -0.01
    rows = np.concatenate([rows, bad])
    ## the truth on the inversion grid and its rays' coverage
    xn = ox + DX * np.arange(nx)
    zn = oz + DX * np.arange(nz)
    vc, gnd = truth(xn, zn, -np.interp(xn, px, pe), block)
    vcp = h.write(f'{name}tc.rsf', vc, axes=[(nz, DX, oz), (nx, DX, ox)])
    cv  = f'{name}cov.rsf'
    o   = h.out()
    good = rows[np.isfinite(rows[:, 5]) & (rows[:, 5] > 0) & (rows[:, 0] != rows[:, 2])]
    pk2 = h.write(f'{name}pk2.rsf', good)
    p   = h.run([f'picks={pk2}', f'covout={cv}', vcp, o], tool='fbtime')
    h.check(f'{name} fbtime covout= runs on the truth', p.returncode == 0, p.stderr.decode())
    if p.returncode != 0:
        return None
    cov = np.asarray(h.read(cv).array, 'f8')
    left = ~(np.isfinite(rows[:, 5]) & (rows[:, 5] > 0) & (rows[:, 0] != rows[:, 2]))
    return dict(surface=s, rows=rows, left=left, nz=nz, nx=nx, oz=oz, ox=ox, xn=xn, zn=zn,
                vel=vc, gnd=gnd, cov=cov, px=px, pe=pe)


T2_ARGS = ['dx=2.5', 'zmax=40', 'sigma=0.0005', 'niter=8']


def t2_t7_gradient(h):
    c = line_case(h, 'T2')
    if c is None:
        return None
    args = [f'surface={c["surface"]}'] + T2_ARGS
    outs = ('resout', 'misout', 'startout')
    vp, side, p, sec = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '4'}, outs=outs)
    err = p.stderr.decode()
    h.check('T2 runs', vp is not None, err)
    if vp is None:
        return None
    hd = h.read(side['path'])
    ax = hd.axes
    h.check('T2 the grid is sect. 5\'s', ax[0].n == c['nz'] and ax[1].n == c['nx']
            and ax[0].o == 0.0 and abs(float(hd.header['top_elevation']) + c['oz']) < 1e-9
            and abs(ax[1].o - c['ox']) < 1e-9
            and ax[0].d == DX and ax[1].d == DX,
            f'{[(a.n, a.d, a.o) for a in ax]} against {c["nz"]} {c["nx"]} 0 {c["ox"]}, top '
            f'{c["oz"]}')
    if vp.shape != c['vel'].shape:
        return None
    chi2 = side['misout']
    cov  = (c['cov'] >= DX) & c['gnd']
    rel  = np.sqrt(np.mean((vp[cov] / c['vel'][cov] - 1) ** 2))
    v0r  = np.sqrt(np.mean((side['startout'][cov] / c['vel'][cov] - 1) ** 2))
    h.check('T2 chi2 reaches 1.2 or less', chi2[-1] <= 1.2, f'{chi2}')
    h.check('T2 the rms relative error of Vp over covered nodes under 3 percent', rel < 0.03,
            f'{100 * rel:.3f} percent')
    h.check('T2 the air is 0 and the ground within the bounds',
            np.all(vp[~c['gnd']] == 0.0) and np.all(vp[c['gnd']] >= 200.0)
            and np.all(vp[c['gnd']] <= 6000.0))
    nl = NO_LAYER.search(err)
    h.check('T2 a plain gradient shows no distinct top layer, and no note of the cells',
            nl is not None and CELL_NOTE.search(err) is None, err)
    print(f'  T2 chi2 {np.array2string(chi2, precision=3)} (1.2); rms relative error over '
          f'{cov.sum()} covered nodes {100 * rel:.3f} percent (3), the start\'s '
          f'{100 * v0r:.3f}; {sec:.2f} s on 4 threads; no distinct top layer '
          + (f'(n ln(SSR_joint / SSR_two) {nl.group(1)} against 2 ln n {nl.group(2)})' if nl
             else 'not said'))

    ## T4 on T2's outputs
    res = side['resout']
    h.check('T4 resout= is NaN exactly at the rows left out',
            res.size == c['rows'].shape[0] and np.array_equal(np.isnan(res), c['left']),
            f'{res.size} {np.flatnonzero(np.isnan(res))} {np.flatnonzero(c["left"])}')
    k = min(chi2.size, 4)
    h.check('T4 T2\'s misout= non-increasing over the first three iterations',
            np.all(np.diff(chi2[:k]) <= 0.0), f'{chi2}')
    m = re.search(r'(\d+) picks left out: (\d+) with xs == xr or a distance of 0, (\d+) with a '
                  r'time not finite', err)
    h.check('T4 the left-out rows are counted', m is not None and int(m.group(2)) == XS.size
            and int(m.group(3)) == 2, err)

    ## T7: the same bytes on one thread
    v1, s1, p1, sec1 = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '1'}, outs=outs)
    h.check('T7 runs on 1 thread', v1 is not None, p1.stderr.decode())
    if v1 is not None:
        same = (vp.tobytes() == v1.tobytes()
                and all(side[k].tobytes() == s1[k].tobytes() for k in outs))
        h.check('T7 the same bytes at 1 and 4 threads', same)
        print(f'  T7 the same bytes at 1 and 4 threads: {same}; {sec1:.2f} s on 1 thread')

    ## T7: start= on the tool's frame (the truth on the grid) and hung
    ## from the surface (the gradient as one column of depth below it)
    el = h.write('T2st_el.rsf', c['vel'], axes=[(c['nz'], DX, c['oz']), (c['nx'], DX, c['ox'])])
    zp = np.arange(0.0, 61.0, 1.0)
    gr = h.write('T2st_gr.rsf', (800.0 + 1.5 * zp)[None, :], axes=[(zp.size, 1.0, 0.0),
                                                                   (1, 1.0, 0.0)])
    for name, extra in (('frame=elevation', [f'start={el}']),
                        ('frame=ground', [f'start={gr}', 'frame=ground'])):
        vs, ss, ps, _ = run(h, c['rows'], [f'surface={c["surface"]}', 'dx=2.5', 'zmax=40',
                                           'sigma=0.0005', 'niter=0'] + extra,
                            outs=('misout', 'startout'))
        h.check(f'T7 start= {name} runs', vs is not None, ps.stderr.decode())
        if vs is None:
            continue
        e0 = np.sqrt(np.mean((ss['startout'][cov] / c['vel'][cov] - 1) ** 2))
        h.check(f'T7 start= {name}: the truth resampled, chi2 below 1 at the start',
                ss['misout'][0] < 1.0 and e0 < 0.002, f'{ss["misout"]} {100 * e0:.3f} percent')
        print(f'  T7 start= {name}: chi2 {ss["misout"][0]:.3f} at the start, rms error '
              f'{100 * e0:.3f} percent (fitted start: chi2 {chi2[0]:.3f}, {100 * v0r:.3f})')
    return c


def t3_block(h):
    c = line_case(h, 'T3', block=True)
    if c is None:
        return None
    args = [f'surface={c["surface"]}'] + T2_ARGS
    vp, side, p, sec = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '4'},
                           outs=('misout',))
    h.check('T3 runs', vp is not None, p.stderr.decode())
    if vp is None or vp.shape != c['vel'].shape:
        return c
    c['vp'] = vp
    chi2 = side['misout']
    block_checks(h, 'T3', c, vp, chi2, sec)
    ## the block, a sharp step under 20 m of ground, is a top layer to
    ## the picks: the fit nested breaks twice, the innermost at the
    ## block's top, the start is the direct waves' and the cells, within
    ## h / 2, have no note
    err    = p.stderr.decode()
    sd     = START_DIRECT.search(err)
    nb, xo = breaks(sd)
    hh     = float(sd.group(10)) if sd else np.nan
    h.check('T3 the block shows a distinct top layer at the innermost of two breaks, h within 20 '
            'percent of the block\'s 20 m', nb == 2 and abs(hh / BLOCK[2] - 1) < 0.2, err)
    h.check('T3 the cells, within h / 2, have no note', CELL_NOTE.search(err) is None, err)
    p0, p1, q0, q1, zx, zg = start_pair(sd) if sd else (np.nan,) * 4 + (None, None)
    h.check('T3 the start\'s line names both gradients and where they cross',
            sd is not None and zx is not None and pair_ok(sd)[0], err)
    print('  T3 ' + (f'{nb} breaks, the outer at {xo} m, the segment to {sd.group(4)} m, n '
                     f'ln(SSR_joint / SSR_two) {sd.group(8)} against 2 ln n {sd.group(9)}, h {hh:g} '
                     f'm (20 percent of {BLOCK[2]:g}); the start {p0:g} + {p1:g} z\' to z\' = {zx} '
                     f'm, then {q0:g} + {q1:g} z\'' if sd else 'no distinct top layer'))
    k = min(chi2.size, 4)
    h.check('T4 T3\'s misout= non-increasing over the first three iterations',
            chi2.size >= 4 and np.all(np.diff(chi2[:k]) <= 0.0), f'{chi2}')
    return c


def block_checks(h, name, c, vp, chi2, sec, cov=None):
    '''T3's three checks and chi2 <= 1.2 on a run of T3's
    block, named name; the covered nodes by cov, the truth's rays' when
    None.'''
    x0, x1, z0, z1 = BLOCK
    inb = ((c['xn'][:, None] >= x0 - 1e-9) & (c['xn'][:, None] <= x1 + 1e-9)
           & (c['zn'][None, :] >= z0 - 1e-9) & (c['zn'][None, :] <= z1 + 1e-9))
    sel  = inb & ((c['cov'] if cov is None else cov) >= DX)
    box  = ((c['xn'][:, None] >= x0 - 10.0 - 1e-9) & (c['xn'][:, None] <= x1 + 10.0 + 1e-9)
            & (c['zn'][None, :] >= z0 - 10.0 - 1e-9) & (c['zn'][None, :] <= z1 + 10.0 + 1e-9)
            & c['gnd'])
    bg, _ = truth(c['xn'], c['zn'], -np.interp(c['xn'], c['px'], c['pe']), block=False)
    mean = vp[sel].mean() if sel.any() else np.nan
    back = bg[sel].mean() if sel.any() else np.nan
    sint = (1.0 / vp[box]).mean() / (1.0 / c['vel'][box]).mean() - 1
    h.check(f'{name} the block has covered nodes', sel.sum() > 0, f'{sel.sum()}')
    h.check(f'{name} the mean slowness over the block and 10 m about it within 10 percent of the '
            'truth\'s', abs(sint) < 0.1, f'{100 * sint:+.2f} percent over {box.sum()} nodes')
    h.check(f'{name} chi2 reaches 1.2 or less', chi2[-1] <= 1.2, f'{chi2}')
    h.check(f'{name} the covered mean in the block at least 1.5 times the gradient\'s there',
            mean >= 1.5 * back, f'{mean:.1f} against {back:.1f} m/s')
    print(f'  {name} slowness over the block and 10 m about it {100 * sint:+.2f} percent of the '
          f'truth\'s over {box.sum()} nodes (10); chi2 {np.array2string(chi2, precision=3)} '
          f'(1.2); covered mean {mean:.1f} m/s over {sel.sum()} of {inb.sum()} nodes, '
          f'{mean / back:.3f} times the gradient\'s {back:.1f} (1.5), against 2000; {sec:.2f} s')


def w2_fresnel_block(h, c):
    ## direct=n: W2's subject is sect. 6's widened rows, not the start (sect. 5)
    args = [f'surface={c["surface"]}'] + T2_ARGS + ['fresnel=60', 'direct=n']
    vp, side, p, sec = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '4'},
                           outs=('misout',))
    err = p.stderr.decode()
    h.check('W2 runs', vp is not None, err)
    if vp is None or vp.shape != c['vel'].shape:
        return
    block_checks(h, 'W2', c, vp, side['misout'], sec)
    m = SWITCH.search(err)
    h.check('W2 stderr says the run switched to thin rays', m is not None, err)
    print(f'  W2 {m.group(0) if m else "no switch"}')


ESTIMATE = re.compile(r'fbtomo: rays widened to their Fresnel volumes at [\d.]+ Hz: the run '
                      r'estimated at ([\d.]+) MB, ([\d.]+) MB of it the fields of (\d+) receiver '
                      r'stations, against mem=')
CHUNKS   = re.compile(r'marched (\d+) at a time in (\d+) chunks')
SWITCH   = re.compile(r'fbtomo: update (\d+) with Fresnel rows raised chi2 from \S+ to \S+ still '
                      r'after 6 halvings, so the run went on from the model of update (\d+) with '
                      r'thin rays ' + re.escape(SPEC6))


def w3_w4_memory(h, c):
    base = [f'surface={c["surface"]}', 'dx=2.5', 'zmax=40', 'sigma=0.0005']
    ## W3: a budget the rows alone exceed
    p0  = h.write(f'w3pk{h.n}.rsf', c['rows'])
    o   = h.out()
    res = h.run(base + ['niter=8', 'fresnel=30', 'mem=1', p0, o])
    err = res.stderr.decode()
    m   = re.search(r'fbtomo: the run needs about (\d+) MB, more than mem=1\b', err)
    h.check('W3 mem=1 with fresnel=30 is refused by a line naming the estimate and mem=1',
            res.returncode == 1 and m is not None and SPEC6 in err, err)
    h.check('W3 before the output exists', not h.exists(o))
    print(f'  W3 refused: {m.group(0) if m else err.strip()}')

    ## W4: the bytes at 1 and 4 threads, then with the fields in chunks
    args = base + ['niter=2', 'fresnel=30']
    outs = ('misout', 'resout')
    v4, s4, p4, sec = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '4'}, outs=outs)
    err = p4.stderr.decode()
    h.check('W4 runs on 4 threads', v4 is not None, err)
    if v4 is None:
        return
    m = ESTIMATE.search(err)
    h.check('W4 stderr gives the estimate and the fields\' share of it', m is not None, err)
    v1, s1, p1, _ = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '1'}, outs=outs)
    h.check('W4 the same bytes at 1 and 4 threads', v1 is not None
            and v1.tobytes() == v4.tobytes()
            and all(s1[k].tobytes() == s4[k].tobytes() for k in outs), p1.stderr.decode())
    if m is None:
        return
    tot, fld = float(m.group(1)), float(m.group(2))
    mem      = tot - 2.0 * fld / 3.0
    vc, sc, pc, _ = run(h, c['rows'], args + [f'mem={mem:.3f}'], env={'OMP_NUM_THREADS': '4'},
                        outs=outs)
    errc = pc.stderr.decode()
    mc   = CHUNKS.search(errc)
    h.check(f'W4 mem={mem:.3f} marches the fields in more than one chunk',
            vc is not None and mc is not None and int(mc.group(2)) > 1, errc)
    h.check('W4 the same bytes with the fields in chunks', vc is not None
            and vc.tobytes() == v4.tobytes()
            and all(sc[k].tobytes() == s4[k].tobytes() for k in outs))
    print(f'  W4 estimate {tot} MB, {fld} MB of it the fields of {m.group(3)} receivers; at '
          f'mem={mem:.3f} {mc.group(0) if mc else "no chunks"}; the same bytes at 1 and 4 '
          f'threads and in chunks; {sec:.2f} s on 4 threads')


def w5_fresnel_zero(h, c, c3):
    '''W5: fresnel=0 against no fresnel=, sect. 6 "Bytes".'''
    outs  = ('misout', 'resout', 'startout', 'covout')
    cases = (('T2', c, []), ('T3 block', c3, ['direct=n']))
    for name, cc, extra in cases:
        args = [f'surface={cc["surface"]}'] + T2_ARGS + extra
        for thr in ('1', '4'):
            r = {}
            for tag, fr in (('no fresnel=', []), ('fresnel=0', ['fresnel=0'])):
                r[tag] = run(h, cc['rows'], args + fr, env={'OMP_NUM_THREADS': thr}, outs=outs)
            (va, sa, pa, _), (vb, sb, pb, _) = r['no fresnel='], r['fresnel=0']
            h.check(f'W5 {name} at {thr} threads: fresnel=0 gives the bytes of no fresnel=',
                    va is not None and vb is not None and va.tobytes() == vb.tobytes()
                    and all(sa[k].tobytes() == sb[k].tobytes() for k in outs)
                    and pa.stderr == pb.stderr, pb.stderr.decode())
    print('  W5 fresnel=0 against no fresnel= on T2 and T3\'s block, 1 and 4 threads: same bytes')


HALVED = re.compile(r'fbtomo: (\d+) steps? halved toward the model before it where chi2 rose '
                    + re.escape(SPEC))
STOP6  = re.compile(r'fbtomo: update (\d+) raised chi2 from \S+ to \S+ still after 6 halvings, so '
                    r'the model of update (\d+) is kept and the run stops ' + re.escape(SPEC))


def t8_rows(c):
    '''T8's picks: T2's with 1 ms of seeded noise.'''
    rows = c['rows'].copy()
    ok   = ~c['left']
    rows[ok, 5] += np.random.default_rng(8).normal(0.0, 0.001, ok.sum())
    return rows


T8_ARGS = ['dx=2.5', 'zmax=40', 'sigma=0.001', 'lammin=0.1']


def t8_step_control(h, c):
    rows = t8_rows(c)
    args = [f'surface={c["surface"]}'] + T8_ARGS + ['niter=12']
    vp, side, p, sec = run(h, rows, args, env={'OMP_NUM_THREADS': '4'},
                           outs=('misout', 'resout'))
    err = p.stderr.decode()
    h.check('T8 runs', vp is not None, err)
    if vp is None:
        return
    chi2 = side['misout']
    m    = HALVED.search(err)
    nh   = int(m.group(1)) if m else 0
    res  = side['resout']
    rchi = np.mean((res[np.isfinite(res)] / 0.001) ** 2)
    stop = STOP6.search(err)
    h.check('T8 chi2 over the accepted updates never rises', np.all(np.diff(chi2) <= 0.0),
            f'{chi2}')
    h.check('T8 stderr counts the steps halved, more than none', nh > 0, err)
    h.check('T8 the run stops on a rise after six halvings, the model of the update before it '
            'kept, and says so', stop is not None and int(stop.group(2)) == chi2.size - 1
            and int(stop.group(1)) == chi2.size, err)
    h.check('T8 the noisy gradient shows no distinct top layer, the start the joint fit',
            NO_LAYER.search(err) is not None, err)
    h.check('T8 resout= is the kept model\'s: its chi2 is misout=\'s last',
            abs(rchi / chi2[-1] - 1) < 1e-9, f'{rchi} {chi2[-1]}')
    v1, s1, p1, _ = run(h, rows, args, env={'OMP_NUM_THREADS': '1'}, outs=('misout', 'resout'))
    h.check('T8 the same bytes at 1 and 4 threads, the halvings included',
            v1 is not None and vp.tobytes() == v1.tobytes()
            and all(side[k].tobytes() == s1[k].tobytes() for k in ('misout', 'resout')),
            p1.stderr.decode())
    print(f'  T8 chi2 {np.array2string(chi2, precision=3)}; {nh} steps halved; '
          f'{"stopped on a rise" if stop else "no stop on a rise"}; the same bytes on 1 '
          f'thread: {v1 is not None and vp.tobytes() == v1.tobytes()}; {sec:.2f} s')


T9_ARGS = ['dx=2.5', 'zmax=40', 'sigma=0.0001', 'lam0=10000', 'lammin=10000']
RISE6   = re.compile(r'fbtomo: update (\d+) raised chi2 from (\S+) to (\S+) still after 6 halvings, '
                     r'so the model of update (\d+) is kept and the run stops ' + re.escape(SPEC))


def t9_six_halvings(h, c):
    '''T9: from T2's truth, the picks the start's own times with 0.2 ms
    of seeded noise, and a weight on roughness that makes the update the
    smoothing of the gradient: every share of it raises chi2, so it is
    halved six times, still raises chi2, and the run stops at the start.'''
    ok   = ~c['left']
    st   = h.write('T9st.rsf', c['vel'], axes=[(c['nz'], DX, c['oz']), (c['nx'], DX, c['ox'])])
    base = [f'surface={c["surface"]}', f'start={st}'] + T9_ARGS
    v, s, p, _ = run(h, c['rows'], base + ['niter=0'], outs=('resout',))
    h.check('T9 runs at niter=0 on T2\'s picks', v is not None, p.stderr.decode())
    if v is None:
        return
    ## the start's own times, with 0.2 ms of seeded noise
    rows = c['rows'].copy()
    rows[ok, 5] += s['resout'][ok] + np.random.default_rng(9).normal(0.0, 0.0002, ok.sum())
    v0, s0, p0, _ = run(h, rows, base + ['niter=0'], outs=('misout', 'resout'))
    vp, s3, p3, sec = run(h, rows, base + ['niter=3'], env={'OMP_NUM_THREADS': '4'},
                          outs=('misout', 'resout'))
    err = p3.stderr.decode()
    h.check('T9 runs at niter=0 and niter=3 on its picks', v0 is not None and vp is not None,
            p0.stderr.decode() + err)
    if v0 is None or vp is None:
        return
    chi0 = s0['misout'][0]
    m    = HALVED.search(err)
    nh   = int(m.group(1)) if m else 0
    rise = RISE6.search(err)
    x, y = (float(rise.group(2)), float(rise.group(3))) if rise else (np.nan, np.nan)
    h.check('T9 the start fits its picks to their noise, chi2 3 to 5, so the run makes an update',
            3.0 < chi0 < 5.0, f'{chi0}')
    h.check('T9 six steps halved, then the stop on a rise at update 1, the start kept, and '
            'stderr says so', nh == 6 and rise is not None and int(rise.group(1)) == 1
            and int(rise.group(4)) == 0, err)
    h.check('T9 the sixth halving still raises chi2 by more than 1 percent, far from rounding',
            y > 1.01 * x, f'{x} to {y}')
    h.check('T9 misout= is the start\'s alone, and the model and resout= are those of niter=0',
            s3['misout'].size == 1 and s3['misout'].tobytes() == s0['misout'].tobytes()
            and vp.tobytes() == v0.tobytes() and s3['resout'].tobytes() == s0['resout'].tobytes())
    print(f'  T9 chi2 {chi0:.4f} at the start; {nh} steps halved; update 1 still raised it to {y} '
          f'at 1/64 of its step ({100 * (y / x - 1):.1f} percent), so the start was kept; '
          f'{sec:.2f} s')


T5_VMAX = 950.0        # [m/s] above the start's fastest node, below the first update's


def t5_bounds(h, c):
    rows = c['rows'].copy()
    ok   = ~c['left']
    rows[ok, 5] += np.random.default_rng(5).normal(0.0, 0.02, ok.sum())
    rows[ok, 5] = np.abs(rows[ok, 5]) + 1e-3
    args = [f'surface={c["surface"]}'] + T2_ARGS + [f'vmax={T5_VMAX:g}']
    clip = re.compile(rf'fbtomo: (\d+) node values? clipped to vmin=200 or vmax={T5_VMAX:g} ')
    vp, s, p, sec = run(h, rows, args, outs=('startout',))
    err = p.stderr.decode()
    h.check(f'T5 runs with noise of 20 ms and vmax={T5_VMAX:g}', vp is not None, err)
    if vp is None:
        return
    m  = clip.search(err)
    nc = int(m.group(1)) if m else -1
    h.check('T5 stderr counts clipped nodes, more than none', nc > 0, err)
    gv = vp[c['gnd']]
    h.check('T5 every ground node finite and within [vmin, vmax]',
            np.all(np.isfinite(gv)) and gv.min() >= 200.0 and gv.max() <= T5_VMAX,
            f'{gv.min()} {gv.max()}')
    ## the bound bites in the first update, so the count does not hang on
    ## where the noisy run stops
    sv = s['startout'][c['gnd']]
    v1, _, p1, _ = run(h, rows, [a for a in args if not a.startswith('niter=')] + ['niter=1'])
    m1 = clip.search(p1.stderr.decode())
    n1 = int(m1.group(1)) if m1 else -1
    h.check('T5 the start lies within vmax=, and the first update alone clips more than none',
            sv.max() < T5_VMAX and v1 is not None and n1 > 0,
            f'the start to {sv.max()}; {p1.stderr.decode()}')
    ## the noise explains the two lines' better fit (Schwarz's criterion)
    nl = NO_LAYER.search(err)
    sj = re.search(r"fbtomo: the start v = (\S+) \+ (\S+) z' m/s, z' the depth below the surface, "
                   r"fitted to", err)
    h.check('T5 the noisy picks show no distinct top layer, the start the joint fit',
            nl is not None and sj is not None, err)
    print(f'  T5 {nc} values clipped, {n1} in the first update; ground Vp {gv.min():.1f} to '
          f'{gv.max():.1f} m/s ([200, {T5_VMAX:g}]), the start\'s to {sv.max():.1f}; the start: '
          + (f'the joint fit, v0 {sj.group(1)} m/s, n ln(SSR_joint / SSR_two) {nl.group(1)} '
             f'against 2 ln n {nl.group(2)}' if nl and sj else 'not the joint fit')
          + f'; {sec:.2f} s')


def flat(h, name, x1=420.0):
    s, _ = profile(h, name, -20.0, x1, 20.0, elev=lambda x: 0.0 * x)
    return s


def t6_reciprocal(h):
    s     = flat(h, 't6s.rsf')
    pairs = [(100.0, 200.0), (50.0, 300.0), (120.0, 380.0), (60.0, 240.0), (10.0, 390.0)]
    rows  = []
    for a, b in pairs:
        rows += [(a, b, abs(b - a), abs(b - a) / 1000.0), (b, a, abs(b - a), abs(b - a) / 1000.0)]
    rows += [(150.0, 150.0, 0.0, 0.001), (150.0, 30.0, 120.0, 0.12)]
    rows  = np.array(rows)
    rows[4, 3] += 0.010
    vp, side, p, _ = run(h, rows, [f'surface={s}', 'dx=2.5', 'zmax=20', 'niter=1'],
                         outs=('resout',))
    err = p.stderr.decode()
    h.check('T6 runs', vp is not None, err)
    if vp is None:
        return
    line = (f'fbtomo: 5 reciprocal pairs, rms difference {1e3 * np.sqrt(1e-4 / 5):.3f} ms, '
            f'1 beyond 3 sigma {SPEC}')
    h.check('T6 the reciprocal pairs\' line: 5 pairs, 1 beyond 3 sigma', line in err, err)
    h.check('T6 the zero offset left out and counted',
            f'fbtomo: 1 pick left out: 1 with xs == xr or a distance of 0, 0 with a time not '
            f'finite or not above zero {SPEC}' in err, err)
    h.check('T6 its residual NaN, and only its', np.flatnonzero(np.isnan(side['resout'])).tolist()
            == [10], f'{side["resout"]}')
    print(f'  T6 {line}')


def t7_refusals(h):
    s    = flat(h, 't7s.rsf')
    rows = np.array([(100.0, 200.0, 100.0, 0.1), (50.0, 300.0, 250.0, 0.25),
                     (300.0, 120.0, 180.0, 0.18)])

    def refused(name, picks, args, line):
        p0  = h.write(f'r{h.n}.rsf', picks)
        o   = h.out()
        res = h.run(list(args) + [p0, o])
        err = res.stderr.decode()
        h.check(f'T7 {name}: refused by its line', res.returncode == 1 and line in err, err)
        h.check(f'T7 {name}: before the output exists', not h.exists(o))

    refused('no surface=', rows, ['dx=2.5', 'zmax=20'],
            f'fbtomo: surface= must be given, the profile of (distance, elevation) rows, n1 = 2 '
            f'{SPEC}')
    refused('ncell=0', rows, [f'surface={s}', 'dx=2.5', 'zmax=20', 'ncell=0'],
            f'fbtomo: ncell= is 1 or more, and dx= and zmax= above zero {SPEC}')
    st = h.write('t7start.rsf', np.full((81, 21), 1000.0), axes=[(21, 2.5, 0.0), (81, 2.5, 100.0)])
    refused('a start= that does not cover the stations', rows,
            [f'surface={s}', 'dx=2.5', 'zmax=20', f'start={st}'],
            f'fbtomo: start= does not cover the source of row 2, at x = 50 m and depth 0 m: it '
            f'spans x = 100 to 300 m and depth 0 to 50 m {SPEC}')
    six = np.array([(100.0, 0.0, 200.0, 0.0, 100.0, 0.1), (50.0, 0.0, 300.0, 4.0, 250.0, 0.25)])
    refused('a station more than dx= above the surface', six,
            [f'surface={s}', 'dx=2.5', 'zmax=20'],
            f'fbtomo: the receiver of row 2, at x = 300 m and elevation 4 m, is in the air: the '
            f'surface there is at elevation 0 m, more than d1 = 2.5 m below it {SPEC}')
    six[1, 3] = 1.5
    vp, _, p, _ = run(h, six, [f'surface={s}', 'dx=2.5', 'zmax=20', 'niter=0'])
    err = p.stderr.decode()
    h.check('T7 a station within dx= above the surface is moved down and counted',
            vp is not None and f'fbtomo: 1 station of 1 pick above the surface by at most d1 = '
            f'2.5 m moved down to it {SPEC}' in err, err)


def coarse_nodes(gnd, ncell=NCELL):
    '''sect. 5's coarse nodes on a grid whose ground is gnd, (nx, nz):
    the active ones as (ncx, ncz), a ground node taking a share of
    each, and the pairs of active neighbours along x and along z.'''
    nx, nz = gnd.shape
    ncx, ncz = (nx - 1) // ncell + 1, (nz - 1) // ncell + 1
    act = np.zeros((ncx, ncz), bool)
    for jx in range(ncx):
        for jz in range(ncz):
            x0, z0 = max(jx * ncell - ncell + 1, 0), max(jz * ncell - ncell + 1, 0)
            act[jx, jz] = gnd[x0:jx * ncell + ncell, z0:jz * ncell + ncell].any()
    return act, act[1:, :] & act[:-1, :], act[:, 1:] & act[:, :-1]


def to_fine(sc, nz, nx, ncell=NCELL):
    '''s_fine = P s_coarse, sect. 5's bilinear map, sc as (ncx, ncz).'''
    iz, ix = np.arange(nz), np.arange(nx)
    jz, fz = iz // ncell, (iz % ncell) / ncell
    jx, fx = ix // ncell, (ix % ncell) / ncell
    kz, kx = np.minimum(jz + 1, sc.shape[1] - 1), np.minimum(jx + 1, sc.shape[0] - 1)
    return ((1 - fx)[:, None] * ((1 - fz)[None, :] * sc[jx][:, jz] + fz[None, :] * sc[jx][:, kz])
            + fx[:, None] * ((1 - fz)[None, :] * sc[kx][:, jz] + fz[None, :] * sc[kx][:, kz]))


def j1_gradient(h, c):
    '''J1: gradout= against central differences of J, sect. 7.'''
    rng  = np.random.default_rng(71)
    lam, hv, eps, hub, sig = 20.0, 0.5, 1.0, 0.001, 0.0005
    ## the start: T2's gradient defined in the air too (the surface's
    ## velocity there), so start= is read at each coarse node exactly
    zs   = -np.interp(c['xn'], c['px'], c['pe'])
    zp   = c['zn'][None, :] - zs[:, None]
    vst  = (800.0 + 1.5 * np.maximum(zp, 0.0)) * (1.0 + 0.03 * rng.standard_normal(zp.shape))
    st   = h.write('J1st.rsf', vst, axes=[(c['nz'], DX, c['oz']), (c['nx'], DX, c['ox'])])
    args = [f'surface={c["surface"]}', 'dx=2.5', 'zmax=40', f'sigma={sig}', 'method=adjoint',
            'niter=0', f'start={st}', f'huber={hub}', f'eps={eps}', f'lam0={lam}']
    vp, side, p, sec = run(h, c['rows'], args, outs=('gradout', 'resout', 'misout'))
    h.check('J1 runs with gradout=', vp is not None, p.stderr.decode())
    if vp is None:
        return
    act, xp, zq = coarse_nodes(c['gnd'])
    grad = side['gradout']
    h.check('J1 gradout= is on the coarse nodes', grad.shape == act.shape,
            f'{grad.shape} against {act.shape}')
    if grad.shape != act.shape:
        return
    s0   = 1.0 / vst[::NCELL, ::NCELL]
    good = c['rows'][~c['left']]
    res  = side['resout'][~c['left']]
    om   = np.where(np.abs(res) > hub, hub / np.abs(res), 1.0)
    n, m = good.shape[0], act.sum()
    sbar = s0[act].mean()
    pk   = h.write('J1pk.rsf', good)

    def jdat(sc):
        vel = np.where(c['gnd'], 1.0 / to_fine(sc, c['nz'], c['nx']), 0.0)
        vf  = h.write(f'J1v{h.n}.rsf', vel, axes=[(c['nz'], DX, c['oz']), (c['nx'], DX, c['ox'])])
        o   = h.out()
        q   = h.run([f'picks={pk}', f'surface={c["surface"]}', vf, o], tool='fbtime')
        if q.returncode != 0:
            raise RuntimeError(q.stderr.decode())
        t   = np.asarray(h.read(o).array, 'f8').reshape(good.shape)[:, 5]
        return (t - good[:, 5]) / sig

    def jval(sc):
        rk = jdat(sc)
        dx = (sc[1:, :] - sc[:-1, :])[xp]
        dz = (sc[:, 1:] - sc[:, :-1])[zq]
        dd = 0.5 * np.sum(om * rk ** 2)
        dr = 0.5 * n / m / sbar ** 2 * (lam ** 2 * (np.sum(dx ** 2) + hv ** 2 * np.sum(dz ** 2))
                                        + eps ** 2 * np.sum((sc - s0)[act] ** 2))
        return dd + dr, dd

    chi2 = np.mean(jdat(s0) ** 2)
    h.check('J1 the start\'s chi2 from gbfbtime is misout=\'s first',
            abs(chi2 / side['misout'][0] - 1) < 1e-9, f'{chi2} {side["misout"][0]}')
    ## 20 active nodes within 25 m of the surface, where the picks are
    zc   = c['oz'] + DX * NCELL * np.arange(act.shape[1])
    near = act & (zc[None, :] - zs[::NCELL][:, None] < 25.0)
    pick = rng.choice(np.flatnonzero(near), 20, replace=False)
    errs, shr = [], []
    for j in pick:
        jx, jz = np.unravel_index(j, act.shape)
        dh = 1e-6 * s0[jx, jz]
        sp, sm = s0.copy(), s0.copy()
        sp[jx, jz] += dh
        sm[jx, jz] -= dh
        (jp, dp), (jm, dm) = jval(sp), jval(sm)
        fd = (jp - jm) / (2 * dh)
        errs.append(abs(grad[jx, jz] - fd) / abs(fd))
        shr.append(abs((dp - dm) / (2 * dh)) / abs(fd))
    errs = np.array(errs)
    h.check('J1 the gradient within 1e-3 of the central differences at 20 nodes',
            np.all(errs < 1e-3), f'{errs}')
    print(f'  J1 relative error at 20 coarse nodes: largest {errs.max():.2e}, median '
          f'{np.median(errs):.2e} (1e-3); the data\'s share of the difference {min(shr):.2f} to '
          f'{max(shr):.2f}; chi2 at the start {chi2:.3f}')


def j2_adjoint(h, c):
    '''J2: T2 by the adjoint method, sect. 7.'''
    args = [f'surface={c["surface"]}'] + T2_ARGS + ['method=adjoint']
    outs = ('resout', 'misout')
    vp, side, p, sec = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '4'}, outs=outs)
    err = p.stderr.decode()
    h.check('J2 runs', vp is not None, err)
    if vp is None or vp.shape != c['vel'].shape:
        return
    chi2 = side['misout']
    cov  = (c['cov'] >= DX) & c['gnd']
    rel  = np.sqrt(np.mean((vp[cov] / c['vel'][cov] - 1) ** 2))
    h.check('J2 chi2 reaches 1.2 or less', chi2[-1] <= 1.2, f'{chi2}')
    h.check('J2 the rms relative error of Vp over covered nodes under 3 percent', rel < 0.03,
            f'{100 * rel:.3f} percent')
    h.check('J2 the air is 0 and the ground within the bounds',
            np.all(vp[~c['gnd']] == 0.0) and np.all(vp[c['gnd']] >= 200.0)
            and np.all(vp[c['gnd']] <= 6000.0))
    v1, s1, p1, sec1 = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '1'}, outs=outs)
    same = (v1 is not None and vp.tobytes() == v1.tobytes()
            and all(side[k].tobytes() == s1[k].tobytes() for k in outs))
    h.check('J2 the same bytes at 1 and 4 threads', same, p1.stderr.decode())
    print(f'  J2 chi2 {np.array2string(chi2, precision=3)} (1.2); rms relative error over '
          f'{cov.sum()} covered nodes {100 * rel:.3f} percent (3); the same bytes at 1 and 4 '
          f'threads: {same}; {sec:.2f} s on 4 threads, {sec1:.2f} s on 1')


def own_coverage(h, c, vp, kind, name='J3', extra=()):
    '''a method's coverage in its own final model vp, through gbfbtime
    on the run's surface= (sect. 9): covout= for the rays, gradout= with
    unit wts= for the adjoint, over the kept picks, in metres, extra
    gbfbtime's other options; None when gbfbtime fails.'''
    good = c['rows'][~c['left']]
    pk   = h.write(f'oc{h.n}.rsf', good)
    vf   = h.write(f'ov{h.n}.rsf', vp, axes=[(c['nz'], DX, c['oz']), (c['nx'], DX, c['ox'])])
    cv   = f'oc{h.n}c.rsf'
    o    = h.out()
    args = [f'picks={pk}', f'surface={c["surface"]}', f'{kind}={cv}'] + list(extra)
    if kind == 'gradout':
        args.append(f'wts={h.write(f"ow{h.n}.rsf", np.ones(good.shape[0]))}')
    p = h.run(args + [vf, o], tool='fbtime')
    h.check(f'{name} fbtime {kind}= runs through the model', p.returncode == 0, p.stderr.decode())
    return np.asarray(h.read(cv).array, 'f8') if p.returncode == 0 else None


def j3_adjoint_block(h, c):
    '''J3: T3's block by the adjoint method, against the rays, each
    judged by its own coverage, sect. 7.'''
    args = [f'surface={c["surface"]}'] + T2_ARGS + ['method=adjoint', 'nsub=20']
    vp, side, p, sec = run(h, c['rows'], args, env={'OMP_NUM_THREADS': '4'},
                           outs=('misout',))
    h.check('J3 runs', vp is not None, p.stderr.decode())
    h.check('J3 the rays\' T3 ran', 'vp' in c)
    if vp is None or vp.shape != c['vel'].shape or 'vp' not in c:
        return
    ca = own_coverage(h, c, vp, 'gradout')
    cr = own_coverage(h, c, c['vp'], 'covout')
    if ca is None or cr is None:
        return
    block_checks(h, 'J3', c, vp, side['misout'], sec, cov=ca)
    both = (cr >= DX) & (ca >= DX) & c['gnd']
    diff = np.sqrt(np.mean((vp[both] / c['vp'][both] - 1) ** 2))
    h.check('J3 rays and adjoint within 5 percent rms over the nodes covered in both',
            diff < 0.05, f'{100 * diff:.3f} percent over {both.sum()} nodes')
    print(f'  J3 rays and adjoint differ by {100 * diff:.3f} percent rms over the {both.sum()} '
          f'nodes covered in both (5); the adjoint\'s own coverage covers '
          f'{((ca >= DX) & c["gnd"]).sum()} nodes, the rays\' {((cr >= DX) & c["gnd"]).sum()}')


## sect. 8's defaults of the mask, held by E4
COVMIN = 1.0            # [dx] the least coverage of a constrained node
SDMAX  = 0.05           # the largest spread over the mean
CHKMIN = 0.5            # the least checkerboard recovery
CHIMAX = 5.0            # the largest final chi2 per pick of a member in the mean
TRUST  = ('sdout', 'covout', 'secout', 'wayout', 'chkout', 'maskout')

def below_surface(c):
    '''each node's depth below the surface, m, as (nx, nz).'''
    zs = -np.interp(c['xn'], c['px'], c['pe'])
    return c['zn'][None, :] - zs[:, None]


def same_bytes(a, b, keys):
    return all(a[k].tobytes() == b[k].tobytes() for k in keys)


EPS0     = re.compile(r"fbtomo: with eps=0 the members' spread .* " + re.escape(SPEC8))
EPS0_RAY = ("fbtomo: with eps=0 the members' spread below the rays is the picks' noise alone: the "
            "roughness fixes the nodes no ray reaches from the covered ones, the same way in every "
            "member; eps= above 0 ties each member to its own start, so that the spread shows "
            f"what the picks leave free {SPEC8}")
EPS0_ADJ = ("fbtomo: with eps=0 the members' spread where the coverage is low is what each "
            "member's descent leaves of its start, the roughness moving the model there more than "
            f"the picks do {SPEC8}")
ENS  = re.compile(r'fbtomo: an ensemble of (\d+) members, .* final chi2 per pick (\S+) to (\S+), '
                  r"the largest member (\d+)'s, ")


def deeper(c, zmax):
    '''T2's case on the grid of sect. 5 for another zmax=: the same
    picks, the stations on the same surface.'''
    nz, nx, oz, ox, xc, top = fit_grid(c['px'], c['pe'], 0.0, 400.0, zmax=zmax)
    zn       = oz + DX * np.arange(nz)
    vel, gnd = truth(c['xn'], zn, -np.interp(c['xn'], c['px'], c['pe']))
    return dict(c, nz=nz, oz=oz, zn=zn, vel=vel, gnd=gnd, zmax=zmax)


def e_trust(h, c, name, extra, outs):
    '''E1 to E4 on T2's picks for one method, extra its options, on
    c's grid: the run on 4 threads and on 1, seed=8, the stderr lines,
    the spread, the checkerboard, the mask, and covout= against
    gbfbtime through member 0's model (sect. 8).'''
    targs = [f'zmax={c.get("zmax", ZMAX):g}' if a.startswith('zmax=') else a for a in T2_ARGS]
    args  = [f'surface={c["surface"]}'] + targs + extra
    outs = tuple(outs) + ('misout',)
    keys = [k for k in outs if k != 'maskout']
    v4, s4, p4, sec4 = run(h, c['rows'], args + ['seed=7'], env={'OMP_NUM_THREADS': '4'},
                           outs=outs)
    err = p4.stderr.decode()
    h.check(f'{name} runs with the ensemble, the checkerboard and the mask', v4 is not None, err)
    if v4 is None or v4.shape != c['vel'].shape:
        return
    v1, s1, p1, sec1 = run(h, c['rows'], args + ['seed=7'], env={'OMP_NUM_THREADS': '1'},
                           outs=outs)
    same = (v1 is not None and v1.tobytes() == v4.tobytes() and same_bytes(s1, s4, keys)
            and np.array_equal(np.isnan(s1['maskout']), np.isnan(s4['maskout']))
            and s1['maskout'].tobytes() == s4['maskout'].tobytes())
    h.check(f'{name} E1 the same bytes on 4 threads and on 1, every output', same,
            p1.stderr.decode())
    v8, s8, p8, _ = run(h, c['rows'], args + ['seed=8'], env={'OMP_NUM_THREADS': '4'},
                        outs=('sdout',))
    h.check(f'{name} E1 seed=8 gives another vp.rsf and sdout=', v8 is not None
            and v8.tobytes() != v4.tobytes() and s8['sdout'].tobytes() != s4['sdout'].tobytes(),
            p8.stderr.decode())

    ## the ensemble's line, member 0's chi2 between its lowest and largest,
    ## and the line of eps=0 where eps= is 0
    m    = ENS.search(err)
    nens = int(next(x for x in extra if x.startswith('nens='))[5:])
    c0   = s4['misout'][-1]
    h.check(f'{name} E1 the ensemble\'s line gives the largest final chi2 per pick',
            m is not None and int(m.group(1)) == nens and 0 <= int(m.group(4)) < nens
            and float(m.group(2)) <= float(m.group(3))
            and float(m.group(2)) * (1 - 1e-3) <= c0 <= float(m.group(3)) * (1 + 1e-3), err)
    eps0 = not any(x.startswith('eps=') and float(x[4:]) > 0 for x in extra)
    line = EPS0_ADJ if 'method=adjoint' in extra else EPS0_RAY
    h.check(f'{name} E1 the line of eps=0 is ' + ('its method\'s, on stderr' if eps0
                                                  else 'absent at eps above 0'),
            (line in err) if eps0 else EPS0.search(err) is None, err)
    if m is not None:
        print(f'  {name} the members\' final chi2 per pick {m.group(2)} to {m.group(3)}, the '
              f'largest member {m.group(4)}\'s, member 0\'s {c0:.4g}; the line of eps=0 '
              f'{"printed" if EPS0.search(err) else "not printed"}')

    ## E2 and E3 over the nodes below the deepest ray and the shallow ones
    gnd  = c['gnd']
    zp   = below_surface(c)
    cov, sd, chk = s4['covout'], s4['sdout'], s4['chkout']
    deep = gnd & (cov == 0.0)
    well = gnd & (cov >= 10 * DX) & (zp <= 15.0)
    shal = gnd & (cov >= DX) & (zp <= 15.0)
    sdd  = np.median(sd[deep]) if deep.any() else np.nan
    sdw  = np.median(sd[well]) if well.any() else np.nan
    cks  = np.median(chk[shal]) if shal.any() else np.nan
    ckd  = np.median(chk[deep]) if deep.any() else np.nan
    ## E4 from the outputs as written
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = np.where(gnd, sd / np.where(gnd, v4, 1.0), 0.0)
    mask = ~gnd | (cov < COVMIN * DX) | (rel > SDMAX) | (chk < CHKMIN)
    if 'wayout' in s4:
        mask |= s4['wayout'] < 3
    mo   = s4['maskout']
    h.check(f'{name} E4 maskout= is NaN exactly where the rule says',
            np.array_equal(np.isnan(mo), mask),
            f'{np.sum(np.isnan(mo) != mask)} nodes differ of {mask.size}')
    h.check(f'{name} E4 maskout= is vp.rsf elsewhere', mo[~mask].tobytes() == v4[~mask].tobytes())
    h.check(f'{name} E4 some ground is masked and some is not',
            (mask & gnd).any() and (~mask).any(), f'{(mask & gnd).sum()} of {gnd.sum()}')
    if name == 'E1 rays':
        h.check(f'{name} E2 the spread below the deepest ray at least 3 times the shallow one\'s',
                sdd >= 3.0 * sdw, f'{sdd:.3f} against {sdw:.3f} m/s')
        h.check(f'{name} E3 the recovery above 0.6 over the shallow covered nodes', cks > 0.6,
                f'{cks:.3f}')
        h.check(f'{name} E3 the recovery below 0.2 below the deepest ray', ckd < 0.2, f'{ckd:.3f}')
        sct = s4['secout']
        h.check(f'{name} E4 secout= a whole number from 0 to 6, 0 in the air',
                np.all(sct == np.round(sct)) and sct.min() >= 0 and sct.max() <= 6
                and np.all(sct[~gnd] == 0))
        h.check(f'{name} E4 every node with coverage has a sector', np.all(sct[cov > 0] >= 1),
                f'{np.sum(sct[cov > 0] < 1)} nodes')
        way = s4['wayout']
        h.check(f'{name} E4 wayout= a whole number from 0 to 3, 0 in the air, and every node with '
                f'coverage crossed one way or both', np.all(np.isin(way, (0, 1, 2, 3)))
                and np.all(way[~gnd] == 0) and np.all(way[cov > 0] >= 1),
                f'{np.unique(way)}, {np.sum(way[cov > 0] < 1)} covered nodes with none')
    m = re.search(r'fbtomo: maskout= leaves out (\d+) of (\d+) ground nodes', err)
    h.check(f'{name} E4 stderr counts the masked ground', m is not None
            and int(m.group(1)) == (mask & gnd).sum() and int(m.group(2)) == gnd.sum(), err)
    print(f'  {name}: the same bytes on 1 thread {same}; spread median {sdd:.2f} m/s below the '
          f'deepest ray ({deep.sum()} nodes) against {sdw:.2f} over {well.sum()} well-covered '
          f'shallow ones, {sdd / sdw:.2f} times (3); recovery median {cks:.3f} over {shal.sum()} '
          f'shallow covered nodes (0.6) and {ckd:.3f} below the deepest ray (0.2); '
          f'{(mask & gnd).sum()} of {gnd.sum()} ground nodes masked; {sec4:.2f} s on 4 threads, '
          f'{sec1:.2f} s on 1')

    ## covout= is member 0's, gbfbtime's through its final model
    kind = 'covout' if 'method=adjoint' not in extra else 'gradout'
    v0, s0, p0, _ = run(h, c['rows'], [f'surface={c["surface"]}'] + targs
                        + [x for x in extra if x.startswith(('method=', 'eps='))],
                        outs=('covout',))
    h.check(f'{name} E4 nens=1 with covout= runs', v0 is not None, p0.stderr.decode())
    if v0 is None:
        return
    h.check(f'{name} E1 no line of eps=0 with nens=1', EPS0.search(p0.stderr.decode()) is None,
            p0.stderr.decode())
    ref = own_coverage(h, c, v0, kind, name)
    if ref is None:
        return
    off = np.abs(s0['covout'] - ref).sum() / np.abs(ref).sum()
    h.check(f'{name} E4 covout= is gbfbtime {kind}= through member 0\'s model', off < 1e-6,
            f'{off:.2e}')
    h.check(f'{name} E4 covout= is member 0\'s whatever nens=',
            s0['covout'].tobytes() == cov.tobytes())
    print(f'  {name} covout= against gbfbtime {kind}= through member 0\'s model: {off:.2e} of '
          f'its sum (1e-6)')
    if kind != 'covout':
        return

    ## with fresnel=, the rows widened to their Fresnel volumes
    vf, sf, pf, _ = run(h, c['rows'], [f'surface={c["surface"]}'] + targs + ['fresnel=60'],
                        outs=('covout',))
    h.check(f'{name} E4 fresnel=60 with covout= runs', vf is not None, pf.stderr.decode())
    ref = own_coverage(h, c, vf, kind, name, ['fresnel=60']) if vf is not None else None
    if ref is None:
        return
    off = np.abs(sf['covout'] - ref).sum() / np.abs(ref).sum()
    h.check(f'{name} E4 covout= with fresnel=60 is gbfbtime covout= fresnel=60 through member '
            f'0\'s model', off < 1e-6, f'{off:.2e}')
    print(f'  {name} covout= with fresnel=60 against gbfbtime\'s: {off:.2e} of its sum (1e-6)')


def e1_eps0_rays(h, c):
    '''the rays' line of eps=0 on T2's setup: on stderr with nens=2,
    word for word, and not with nens=1 (sect. 8).'''
    args = [f'surface={c["surface"]}'] + T2_ARGS
    v2, _, p2, _ = run(h, c['rows'], args + ['nens=2'])
    v1, _, p1, _ = run(h, c['rows'], args + ['nens=1'])
    e2, e1 = p2.stderr.decode(), p1.stderr.decode()
    h.check('E1 rays nens=2 at eps=0: the rays\' line of eps=0 on stderr',
            v2 is not None and EPS0_RAY in e2, e2)
    h.check('E1 rays nens=1 at eps=0: no line of eps=0', v1 is not None
            and EPS0.search(e1) is None, e1)
    print(f'  E1 rays at eps=0: the line of eps=0 with nens=2 {EPS0_RAY in e2}, with nens=1 '
          f'{EPS0.search(e1) is not None}')


def e5_refusals(h, c):
    def refused(what, args, line):
        p0  = h.write(f'e5{h.n}.rsf', c['rows'])
        o   = h.out()
        res = h.run([f'surface={c["surface"]}'] + T2_ARGS + list(args) + [p0, o])
        err = res.stderr.decode()
        h.check(f'E5 {what}: refused by its line', res.returncode == 1 and line in err, err)
        h.check(f'E5 {what}: before the output exists', not h.exists(o))

    refused('secout= with method=adjoint', ['method=adjoint', 'secout=s.rsf'],
            f'fbtomo: secout= counts the directions of the rays, which method=adjoint does not '
            f'trace {SPEC8}')
    refused('sdout= with nens=1', ['sdout=s.rsf'],
            f'fbtomo: sdout= is the spread of an ensemble, which needs nens= of 2 or more {SPEC8}')
    refused('chkout= without checker=', ['chkout=k.rsf'],
            f'fbtomo: chkout= is the checkerboard\'s recovery, which needs checker= of 1 or more '
            f'{SPEC8}')
    refused('nsub= with method=rays', ['nsub=5'],
            f'fbtomo: nsub= is method=adjoint\'s quasi-Newton steps per update, and method=rays '
            f'takes none {SPEC7}')


def e1_args(c, extra=()):
    '''E1's options on c's grid (zmax=80), its seed and extra.'''
    targs = [f'zmax={c["zmax"]:g}' if a.startswith('zmax=') else a for a in T2_ARGS]
    return [f'surface={c["surface"]}'] + targs + ['nens=4', 'checker=4', 'eps=1', 'seed=7',
                                                  *extra]


def mask_rule(c, s, vp, two):
    '''sect. 8's mask recomputed from the outputs s as written, vp and
    the air at the defaults, the rule of rays both ways with two.'''
    gnd = c['gnd']
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = np.where(gnd, s['sdout'] / np.where(gnd, vp, 1.0), 0.0)
    mask = ~gnd | (s['covout'] < COVMIN * DX) | (rel > SDMAX) | (s['chkout'] < CHKMIN)
    return mask | (s['wayout'] < 3) if two else mask


MASKLINE = re.compile(r'fbtomo: maskout= leaves out (\d+) of (\d+) ground nodes: (\d+) below '
                      r'covmin=\S+ times dx=, (\d+) above sdmax=\S+, (\d+) below chkmin=\S+'
                      r'(?:, (\d+) not crossed by rays both ways)? ' + re.escape(SPEC8))


def small_line(c):
    '''E6's small line: T2's picks from the shots 100 to 300 m only, the
    receivers still 0 to 400 m, so the grid is T2's.'''
    keep = (c['rows'][:, 0] >= 100.0) & (c['rows'][:, 0] <= 300.0)
    return dict(c, rows=c['rows'][keep], left=c['left'][keep])


def twoway_mask_recomputes(h, c):
    '''E6: the mask recomputed here from every output, twoway=y.'''
    args = [f'surface={c["surface"]}'] + T2_ARGS + ['nens=2', 'checker=4', 'seed=7']
    v, s, p, _ = run(h, c['rows'], args, outs=TRUST)
    err = p.stderr.decode()
    h.check('twoway_mask_recomputes runs', v is not None, err)
    if v is None:
        return
    gnd  = c['gnd']
    mask = mask_rule(c, s, v, True)
    mo   = s['maskout']
    m    = MASKLINE.search(err)
    nway = int(np.sum(gnd & (s['wayout'] < 3)))
    only = int(np.sum(mask & ~mask_rule(c, s, v, False)))
    h.check('twoway_mask_recomputes maskout= is NaN exactly where the rule with twoway=y says',
            np.array_equal(np.isnan(mo), mask),
            f'{np.sum(np.isnan(mo) != mask)} nodes differ of {mask.size}')
    h.check('twoway_mask_recomputes maskout= is vp.rsf elsewhere',
            mo[~mask].tobytes() == v[~mask].tobytes())
    h.check('twoway_mask_recomputes the rule of both ways leaves out nodes the others keep',
            only > 0, f'{only}')
    h.check('twoway_mask_recomputes stderr counts the masked ground and the nodes not crossed '
            'both ways', m is not None and int(m.group(1)) == (mask & gnd).sum()
            and m.group(6) is not None and int(m.group(6)) == nway, err)
    print(f'  E6 twoway=y on the small line: {(mask & gnd).sum()} of {gnd.sum()} ground nodes '
          f'masked, {nway} not crossed both ways, {only} of them by that rule alone')


def twoway_beyond_between(h, c):
    '''E6: twoway_beyond_shot_masked and twoway_between_kept, nens=1.'''
    args = [f'surface={c["surface"]}'] + T2_ARGS
    v, s, p, _ = run(h, c['rows'], args, outs=('covout', 'wayout', 'maskout'))
    h.check('twoway_beyond_between runs', v is not None, p.stderr.decode())
    if v is None:
        return
    x    = c['xn'][:, None] + 0.0 * c['zn'][None, :]
    shal = c['gnd'] & (s['covout'] >= DX) & (below_surface(c) <= 15.0)
    out  = shal & ((x <= 85.0) | (x >= 315.0))
    mid  = shal & (x >= 125.0) & (x <= 275.0)
    way, mo = s['wayout'], s['maskout']
    h.check('twoway_beyond_shot_masked the shallow covered nodes beyond the outermost shots are '
            'crossed one way only and masked', out.any() and np.all(way[out] < 3)
            and np.all(np.isnan(mo[out])), f'{out.sum()} nodes, {np.sum(way[out] == 3)} both ways')
    h.check('twoway_between_kept the shallow covered nodes between the shots are crossed both '
            'ways and kept', mid.any() and np.all(way[mid] == 3) and np.all(np.isfinite(mo[mid])),
            f'{mid.sum()} nodes, {np.sum(way[mid] < 3)} not both ways')
    print(f'  E6 the small line, nens=1: {out.sum()} shallow covered nodes beyond the outermost '
          f'shots, {np.sum(np.isnan(mo[out]))} masked; {mid.sum()} between them, '
          f'{np.sum(np.isfinite(mo[mid]))} kept')


def twoway_off_bytes(h, c):
    '''E6: twoway=n is the rule without ways, with direct=n, the joint
    start.'''
    v, s, p, _ = run(h, c['rows'], e1_args(c, ['twoway=n', 'direct=n']),
                     outs=('sdout', 'covout', 'chkout', 'maskout'))
    err = p.stderr.decode()
    h.check('twoway_off_bytes runs', v is not None, err)
    if v is None:
        return
    ## the rule without ways recomputed; the bytes' sha256 printed, not
    ## held, since libm and fused multiply-adds may change them across
    ## platforms and compilers (sect. 8)
    mask = mask_rule(c, s, v, False)
    h.check('twoway_off_bytes maskout= is NaN exactly where the rule without ways says',
            np.array_equal(np.isnan(s['maskout']), mask)
            and s['maskout'][~mask].tobytes() == v[~mask].tobytes())
    h.check('twoway_off_bytes no count of the ways on stderr', 'both ways' not in err, err)
    print(f'  E6 twoway=n: maskout= the rule without ways; its sha256 '
          f'{hashlib.sha256(s["maskout"].tobytes()).hexdigest()[:16]}, printed, not held')


def twoway_adjoint_refused(h, c):
    '''E6: twoway= or wayout= with method=adjoint, refused.'''
    for what in ('twoway=y', 'twoway=n', 'wayout=w.rsf'):
        p0  = h.write(f'e6{h.n}.rsf', c['rows'])
        o   = h.out()
        res = h.run([f'surface={c["surface"]}'] + T2_ARGS + ['method=adjoint', what, p0, o])
        err = res.stderr.decode()
        h.check(f'twoway_adjoint_refused method=adjoint {what}: refused (sect. 8)',
                res.returncode != 0 and SPEC8 in err, err)
        h.check(f'twoway_adjoint_refused method=adjoint {what}: before the output exists',
                not h.exists(o))


ADJ_MASK = ("fbtomo: method=adjoint's mask has no rule of direction: it does not leave out ground "
            "crossed from one side only, such as the line beyond the outermost shots, where the "
            f"model can be wrong while the members agree {SPEC8}")
ONE_WAY  = re.compile(r'fbtomo: the rule of both ways leaves out (\d+) of the (\d+) ground nodes '
                      r'the coverage keeps, nearly all: .* twoway=n leaves the mask to its other '
                      r'rules ' + re.escape(SPEC8))


def mask_notes(h, c):
    '''E9, the mask's notes on T2's line: method=adjoint's line that its
    mask has no rule of direction, and the note when the rule of both
    ways leaves out nearly all the covered ground, on T2's picks with
    every receiver after its shot.'''
    base = [f'surface={c["surface"]}'] + T2_ARGS
    va, _, pa, _ = run(h, c['rows'], base + ['method=adjoint'], outs=('maskout',))
    vr, _, pr, _ = run(h, c['rows'], base, outs=('maskout',))
    ea, er = pa.stderr.decode(), pr.stderr.decode()
    h.check('E9 method=adjoint with maskout= says its mask has no rule of direction',
            va is not None and ADJ_MASK in ea, ea)
    h.check('E9 method=rays says neither that nor the note of one way on T2\'s line',
            vr is not None and 'has no rule of direction' not in er and ONE_WAY.search(er) is None,
            er)
    one = c['rows'][:, 2] > c['rows'][:, 0]
    vo, so, po, _ = run(h, c['rows'][one], base, outs=('maskout', 'covout', 'wayout'))
    eo = po.stderr.decode()
    m  = ONE_WAY.search(eo)
    h.check('E9 every receiver after its shot: the note names twoway=n', vo is not None
            and m is not None, eo)
    if vo is None or m is None:
        return
    cov  = c['gnd'] & (so['covout'] >= COVMIN * DX)
    nwc  = int(np.sum(cov & (so['wayout'] < 3)))
    h.check('E9 the note\'s counts are the covered ground nodes and those not crossed both ways',
            int(m.group(2)) == int(cov.sum()) and int(m.group(1)) == nwc,
            f'{m.group(0)} against {nwc} of {cov.sum()}')
    print(f'  E9 every receiver after its shot: the rule of both ways leaves out {nwc} of the '
          f'{cov.sum()} covered ground nodes; T2\'s whole line has no note')


USED = re.compile(r'; used (\d+) of (\d+), those at or below chimax=')
LEFT = re.compile(r"fbtomo: member (\d+)'s final chi2 per pick (\S+) is above chimax=\S+, so it "
                  r'is left out of the mean and the spread ' + re.escape(SPEC8))


def chimax_tests(h, c):
    '''E7: chimax_all_fit_bytes, chimax_leaves_out,
    chimax_refuses_below_two and chimax_bad_refused.'''
    outs = ('sdout', 'chkout')
    vd, sd, pd, _ = run(h, c['rows'], e1_args(c), outs=outs)
    vi, si, pi, _ = run(h, c['rows'], e1_args(c, ['chimax=1e30']), outs=outs)
    ed, ei = pd.stderr.decode(), pi.stderr.decode()
    h.check('chimax_all_fit_bytes the runs', vd is not None and vi is not None, ed + ei)
    if vd is None or vi is None:
        return
    m  = ENS.search(ed)
    u  = USED.search(ed)
    lo, hi, khi = (float(m.group(2)), float(m.group(3)), int(m.group(4))) if m else (0, 0, -1)
    h.check('chimax_all_fit_bytes every member at or below the default', m is not None
            and hi <= CHIMAX and LEFT.search(ed) is None, ed)
    h.check('chimax_all_fit_bytes the ensemble\'s line says used 4 of 4',
            u is not None and u.groups() == ('4', '4'), ed)
    h.check('chimax_all_fit_bytes chimax=1e30 and the default give the same bytes',
            vd.tobytes() == vi.tobytes() and same_bytes(sd, si, outs))

    ## between the lowest and the largest member's chi2
    cm = lo + 0.99 * (hi - lo)
    vl, sl, pl, _ = run(h, c['rows'], e1_args(c, [f'chimax={cm:.6g}']), outs=outs)
    el   = pl.stderr.decode()
    left = [(int(k), float(x)) for k, x in LEFT.findall(el)]
    u    = USED.search(el)
    h.check('chimax_leaves_out runs', vl is not None, el)
    if vl is None:
        return
    h.check('chimax_leaves_out stderr names the largest member, each above chimax=',
            khi in [k for k, _ in left] and all(x > cm * (1 - 1e-3) for _, x in left), el)
    h.check(f'chimax_leaves_out the ensemble\'s line says used {4 - len(left)} of 4',
            u is not None and u.groups() == (str(4 - len(left)), '4'), el)
    h.check('chimax_leaves_out vp.rsf and chkout= differ from the chimax=1e30 run',
            vl.tobytes() != vi.tobytes() and sl['chkout'].tobytes() != si['chkout'].tobytes())
    print(f'  E7 the members\' final chi2 per pick {lo:g} to {hi:g} (chimax={CHIMAX:g}); at '
          f'chimax={cm:.6g} left out {left}, '
          + (f'used {u.group(1)} of {u.group(2)}' if u else 'no line of the members used'))

    ## below every member's chi2, and not above 0
    for what, val in (('chimax_refuses_below_two', f'{0.5 * lo:.6g}'),
                      ('chimax_bad_refused chimax=0', '0'),
                      ('chimax_bad_refused chimax=-1', '-1')):
        p0  = h.write(f'e7{h.n}.rsf', c['rows'])
        o   = h.out()
        res = h.run(e1_args(c, [f'chimax={val}']) + [p0, o])
        err = res.stderr.decode()
        h.check(f'{what}: refused (sect. 8)', res.returncode != 0 and SPEC8 in err, err)
        h.check(f'{what}: before the output exists', not h.exists(o))

    ## with nens=1, chimax= below member 0's chi2 changes nothing
    one = [a for a in e1_args(c) if not a.startswith(('nens=', 'checker='))]
    v1, _, p1, _ = run(h, c['rows'], one)
    v2, _, p2, _ = run(h, c['rows'], one + [f'chimax={0.5 * lo:.6g}'])
    h.check('E7 with nens=1, chimax= below member 0\'s chi2 changes nothing',
            v1 is not None and v2 is not None and v1.tobytes() == v2.tobytes()
            and p1.stderr == p2.stderr, p2.stderr.decode())


ZSIDES = ('startout', 'sdout', 'covout', 'secout', 'wayout', 'chkout', 'maskout')


def z_case(h):
    ## Z1's line: a sloping profile 100 m above elevation zero
    def zelev(x):
        return 100.0 + 0.05 * np.asarray(x) + 6.0 * np.sin(2 * np.pi * np.asarray(x) / 200.0)

    s, px = profile(h, 'zs.rsf', elev=zelev)
    pe    = zelev(px)
    nz, nx, oz, ox, xc, top = fit_grid(px, pe, 0.0, 400.0)
    xs    = np.arange(0.0, 401.0, 40.0)
    xr    = np.arange(0.0, 401.0, 10.0)
    rows  = np.array([(a, b, abs(b - a), abs(b - a) / 1200.0 + 0.002) for a in xs for b in xr if a != b])
    return dict(surface=s, rows=rows, top=np.interp(xc, px, pe).max(), nz=nz, nx=nx, ox=ox,
                zelev=zelev)


def zrun(h, c, extra, outs):
    '''run on the Z line: (vp, the outputs' arrays, their files by name, the process).'''
    vp, side, p, _ = run(h, c['rows'], [f'surface={c["surface"]}', 'dx=2.5', 'zmax=40',
                                        'sigma=0.0005'] + extra, outs=outs)
    files = {k: f'{k}{h.n}.rsf' for k in outs}
    if vp is not None:
        files['vp'] = side['path']
    return vp, side, files, p


def z_axes(h):
    c  = z_case(h)
    for name, extra, outs in (('rays', ['niter=2', 'nens=3', 'checker=4', 'eps=1'], ZSIDES),
                              ('adjoint', ['method=adjoint', 'niter=1'], ('startout', 'gradout'))):
        vp, side, files, p = zrun(h, c, extra, outs)
        h.check(f'Z1 {name} runs', vp is not None, p.stderr.decode())
        if vp is None:
            return None
        for o, fn in files.items():
            f   = h.read(fn)
            key = f.header.get('top_elevation')
            h.check(f'Z1 {name} {o}: o1 = 0 and top_elevation the profile\'s highest elevation',
                    f.axes[0].o == 0.0 and key is not None and abs(float(key) - c['top']) < 1e-9,
                    f'o1 = {f.axes[0].o}, top_elevation = {key}, expected {c["top"]}')
        print(f'  Z1 {name}: o1 = 0, top_elevation = {c["top"]:.6f} on {len(files)} grids')
    return c


def z_start(h, c):
    '''Z2, one start in both conventions, and Z4, startout= fed back.'''
    nzs, nxs = 140, 170
    arr  = 1000.0 + 2.0 * np.arange(nzs)[None, :] + 0.3 * np.arange(nxs)[:, None]
    sa   = h.write('z2a.rsf', arr, axes=[(nzs, 2.5, -150.0), (nxs, 2.5, -10.0)])
    sb   = h.write('z2b.rsf', arr, axes=[(nzs, 2.5, 0.0), (nxs, 2.5, -10.0)],
                   keys={'top_elevation': 150.0})
    va, sa_, fa, pa = zrun(h, c, ['niter=2', f'start={sa}'], ('startout',))
    vb, sb_, fb, pb = zrun(h, c, ['niter=2', f'start={sb}'], ('startout',))
    h.check('Z2 both conventions run', va is not None and vb is not None,
            pa.stderr.decode() + pb.stderr.decode())
    if va is None or vb is None:
        return
    h.check('Z2 start= of o1 = -150 and of o1 = 0 with top_elevation 150: the same startout= bytes',
            sa_['startout'].tobytes() == sb_['startout'].tobytes())
    h.check('Z2 the same vp.rsf bytes', va.tobytes() == vb.tobytes())
    h.check('Z2 the start was read: startout= varies with x',
            np.ptp(sa_['startout'][:, c['nz'] // 2]) > 1.0)
    vc, sc_, fc, pc = zrun(h, c, ['niter=2'], ('startout',))
    h.check('Z4 the fitted start runs', vc is not None, pc.stderr.decode())
    if vc is None:
        return
    vd, sd_, fd, pd = zrun(h, c, ['niter=2', f'start={fc["startout"]}'], ('startout',))
    h.check('Z4 startout= fed back as start= runs', vd is not None, pd.stderr.decode())
    if vd is None:
        return
    ## the nodes between the coarse ones, next to the surface, are interpolated from coarse
    ## values that startout= does not carry (air nodes), so the round trip is held at the
    ## coarse nodes, and the file in either convention gives the same bytes in full
    cs = np.ix_(np.arange(0, c['nx'], NCELL), np.arange(0, c['nz'], NCELL))
    h.check('Z4 startout= fed back as start= gives the same startout= bytes at the coarse nodes',
            sd_['startout'][cs].tobytes() == sc_['startout'][cs].tobytes(),
            f'{np.abs(sd_["startout"][cs] - sc_["startout"][cs]).max()}')
    ax  = h.read(fc['startout']).axes
    top = float(h.read(fc['startout']).header['top_elevation'])
    old = h.write('z4old.rsf', np.asarray(h.read(fc['startout']).array),
                  axes=[(ax[0].n, ax[0].d, ax[0].o - top), (ax[1].n, ax[1].d, ax[1].o)])
    ve, se_, fe, pe_ = zrun(h, c, ['niter=2', f'start={old}'], ('startout',))
    h.check('Z4 startout= in today\'s convention (o1 = -top_elevation, no key) fed back gives '
            'the same startout= and vp.rsf bytes', ve is not None
            and se_['startout'].tobytes() == sd_['startout'].tobytes()
            and ve.tobytes() == vd.tobytes(), pe_.stderr.decode())


def b2_flat_row(h):
    '''B2, fbtomo's part: on a flat profile, which passes through the
    grid's first row, the stations on it, the start's residuals are those
    of gbfbtime through startout= on the grid's own surface (no
    surface=), and a station given the profile's elevation is one given
    none.'''
    s    = flat(h, 'b2s.rsf')
    rows = np.array([(a, b, abs(b - a), abs(b - a) / 1000.0 + 0.001 * (b % 7) / 7)
                     for a in (60.0, 180.0, 310.0) for b in np.arange(10.0, 401.0, 15.0) if a != b])
    six  = np.stack([rows[:, 0], 0 * rows[:, 0], rows[:, 1], 0 * rows[:, 0], rows[:, 2], rows[:, 3]],
                    axis=1)
    args = [f'surface={s}', 'dx=2.5', 'zmax=20', 'niter=0']
    vp4, s4, p4, _ = run(h, rows, args, outs=('resout', 'startout'))
    vp6, s6, p6, _ = run(h, six, args, outs=('resout', 'startout'))
    h.check('B2 fbtomo runs on a flat profile', vp4 is not None and vp6 is not None,
            p4.stderr.decode() + p6.stderr.decode())
    if vp4 is None or vp6 is None:
        return
    h.check('B2 a station given the profile\'s elevation is one given none',
            vp4.tobytes() == vp6.tobytes() and s4['resout'].tobytes() == s6['resout'].tobytes())
    sp = h.write('b2st.rsf', s6['startout'], axes=[(a.n, a.d, a.o) for a in h.read(s6['path']).axes],
                 keys={'top_elevation': float(h.read(s6['path']).header['top_elevation'])})
    pk = h.write('b2pk.rsf', six)
    o  = h.out()
    q  = h.run([f'picks={pk}', sp, o], tool='fbtime')
    h.check('B2 gbfbtime runs through startout=', q.returncode == 0, q.stderr.decode())
    if q.returncode != 0:
        return
    t   = np.asarray(h.read(o).array, 'f8').reshape(six.shape)[:, 5]
    err = np.abs(s6['resout'] - (t - six[:, 5])).max()
    h.check('B2 the start\'s residuals are gbfbtime\'s on the grid\'s own surface, within 1e-12 s',
            err < 1e-12, f'{err:.3e} s')
    print(f'  B2 fbtomo on a flat profile: the residuals against gbfbtime on the grid\'s surface '
          f'within {err:.1e} s')


def b4_no_move(h, c):
    '''B4: T2's picks with their stations at the profile's elevation are
    not moved, and the profile as a geometry station table gives the
    same bytes.'''
    rows = c['rows'].copy()
    rows[:, 1] = elevation(rows[:, 0])
    rows[:, 3] = elevation(rows[:, 2])
    args = ['dx=2.5', 'zmax=40', 'niter=0']
    vp, side, p, _ = run(h, rows, [f'surface={c["surface"]}'] + args, outs=('resout',))
    err = p.stderr.decode()
    h.check('B4 runs with the stations at the profile\'s elevation', vp is not None, err)
    if vp is None:
        return
    h.check('B4 stderr reports no station moved down', 'moved down' not in err, err)
    px  = c['px'][::-1]
    geo = np.stack([px + 10.0, 0 * px, elevation(px), px, 0 * px, np.arange(px.size)], axis=1)
    geo = np.concatenate([geo, geo[:3]])
    sg  = h.write('b4geo.rsf', geo)
    vg, sideg, pg, _ = run(h, rows, [f'surface={sg}'] + args, outs=('resout',))
    h.check('B4 the profile as a geometry station table (n1 = 6, reversed, rows repeated) gives '
            'the same bytes', vg is not None and vg.tobytes() == vp.tobytes()
            and sideg['resout'].tobytes() == side['resout'].tobytes(), pg.stderr.decode())
    print(f'  B4 no station moved: {"moved down" not in err}; the station table the same bytes: '
          f'{vg is not None and vg.tobytes() == vp.tobytes()}')


def d9_offsets(h, c):
    '''D9: Z1's picks on its hilly profile, each offset's distances apart
    by the stations' elevations: the start's break lies above the 10 m
    offsets' distances and v0 is above vmin=.'''
    vp, _, p, _ = run(h, c['rows'], [f'surface={c["surface"]}', 'dx=2.5', 'zmax=40',
                                     'sigma=0.0005', 'niter=0'])
    err = p.stderr.decode()
    h.check('D9 runs', vp is not None, err)
    m = START_DIRECT.search(err)
    h.check('D9 the start\'s line names the direct waves\' gradient', m is not None and m.group(1),
            err)
    if m is None or not m.group(1):
        return
    zel  = c['zelev']
    d    = np.hypot(c['rows'][:, 1] - c['rows'][:, 0], zel(c['rows'][:, 1]) - zel(c['rows'][:, 0]))
    ten  = d[np.abs(c['rows'][:, 1] - c['rows'][:, 0]) == 10.0]
    xc, v0 = float(m.group(4)), float(m.group(1))
    h.check('D9 the break lies above the 10 m offsets\' distances', xc > ten.max(),
            f'{xc} against {ten.min():.4f} to {ten.max():.4f} m')
    h.check('D9 v0 is above vmin=', v0 > 200.0, f'{v0}')
    print(f'  D9 the 10 m offsets at {ten.min():.4f} to {ten.max():.4f} m; the break at {xc} m '
          f'({m.group(3)} picks), v0 {v0} m/s (above 200)')


def b6_vertex_fbtomo(h):
    '''B6, fbtomo's part: B6's profile, a vertex 1 m up at x = 11.25 m
    between the grid's columns, and stations at the profile's elevation
    on it and on columns: none is moved down.'''
    pf   = np.array([[0.0, 0.0], [11.25, 1.0], [25.0, 0.0]])
    sf   = h.write('b6s.rsf', pf)
    xr   = np.array([2.5, 5.0, 7.5, 11.25, 15.0, 17.5, 20.0, 22.5])
    rows = []
    for xs in (0.0, 25.0):
        for x in xr:
            es, er = np.interp(xs, pf[:, 0], pf[:, 1]), np.interp(x, pf[:, 0], pf[:, 1])
            d = np.hypot(x - xs, er - es)
            rows.append((xs, es, x, er, abs(x - xs), d / 1000.0))
    vp, _, p, _ = run(h, np.array(rows), [f'surface={sf}', 'dx=2.5', 'zmax=10', 'niter=0'])
    err = p.stderr.decode()
    h.check('B6 fbtomo runs with a station at the vertex', vp is not None, err)
    h.check('B6 fbtomo moves no station down', vp is not None and 'moved down' not in err, err)
    print(f'  B6 fbtomo: no station moved: {vp is not None and "moved down" not in err}')


def line(ns, nr, length):
    '''the line of fbtomo's PR #17: every one of ns sources on 0 to
    length m to every one of nr receivers on it at another position,
    (xs, xr).'''
    xs, xr = np.meshgrid(np.linspace(0.0, length, ns), np.linspace(0.0, length, nr), indexing='ij')
    keep   = np.abs(xr - xs) > 1e-9
    return xs[keep], xr[keep]


def p1_rows():
    '''P1's picks: exact times of 800 m/s on line(5, 21, 40).'''
    xs, xr = line(5, 21, 40.0)
    return np.column_stack([xs, xr, np.abs(xr - xs), np.abs(xr - xs) / 800.0])


def p1_constant(h):
    '''P1, PR #17's I1: every node maskout= keeps within 2 percent of
    800 m/s, by either solver with method=rays.'''
    s = flat(h, 'p1s.rsf', 60.0)
    for sv in ('march', 'paths'):
        vp, side, p, _ = run(h, p1_rows(), [f'surface={s}', 'dx=1', 'zmax=16', 'method=rays',
                                            f'solver={sv}'], outs=('maskout', 'misout'))
        h.check(f'P1 {sv} runs', vp is not None, p.stderr.decode())
        if vp is None:
            continue
        kept = ~np.isnan(side['maskout'])
        dev  = np.abs(side['maskout'][kept] / 800.0 - 1.0).max() if kept.any() else np.inf
        h.check(f'P1 {sv} every kept node within 2 percent of 800 m/s', kept.any() and dev <= 0.02,
                f'{kept.sum()} kept, {100 * dev:.3f} percent')
        print(f'  P1 {sv}: {kept.sum()} of {vp.size} nodes kept, the largest departure from 800 '
              f'm/s {100 * dev:.4f} percent (2); chi2 {np.array2string(side["misout"], precision=4)}')


def p2_paths(h):
    '''P2, T1's case by the paths, exact and noisy, beside the march.'''
    v0, g = T1_V0G
    s, rows, _, exact, noisy = t1_case(h, 'p2s.rsf')
    args = [f'surface={s}', 'dx=2.5', 'zmax=60']
    for name, t in (('exact', exact), ('noisy', noisy)):
        pk = rows.copy()
        pk[:, 3] = t
        got = {}
        for sv in ('paths', 'march'):
            vp, side, p, _ = run(h, pk, args + [f'solver={sv}'],
                                 outs=('misout', 'startout', 'covout'))
            h.check(f'P2 {name} {sv} runs', vp is not None, p.stderr.decode())
            if vp is None:
                continue
            ve, ge, _ = start_column(vp, side['startout'])
            zn   = 2.5 * np.arange(vp.shape[1])
            cov  = side['covout'] >= 2.5
            err  = np.abs(vp / (v0 + g * zn)[None, :] - 1.0)
            got[sv] = (side['misout'], ve, ge, err[cov].max() if cov.any() else np.inf, cov.sum())
        if 'paths' not in got:
            continue
        chi2, ve, ge, emax, ncov = got['paths']
        h.check(f'P2 {name} chi2 per pick at most 1', chi2[-1] <= 1.0, f'{chi2}')
        h.check(f'P2 {name} the start\'s v0 and g within T1\'s 1 percent of the truth',
                abs(ve / v0 - 1) < 0.01 and abs(ge / g - 1) < 0.01, f'{ve} {ge}')
        h.check(f'P2 {name} Vp within 1 percent of the truth over the covered nodes',
                ncov > 0 and emax < 0.01, f'{ncov} nodes, {100 * emax:.3f} percent')
        for sv, (c2, a, b, em, nc) in got.items():
            print(f'  P2 {name} {sv}: chi2 {np.array2string(c2, precision=4)} (1); the start v0 '
                  f'{a:.4f} g {b:.6f} ({100 * abs(a / v0 - 1):.3f} and {100 * abs(b / g - 1):.3f} '
                  f'percent, 1); Vp over {nc} covered nodes at most {100 * em:.3f} percent from the '
                  f'truth (1)' + ('' if sv == 'paths' else ', printed'))


P2B_SCALE = 0.9        # P2b's start, T1's truth times this


def p2b_unfit_start(h):
    '''P2b: T1's exact picks inverted from T1's truth times 0.9, a start
    that does not fit them, by either solver.'''
    v0, g = T1_V0G
    s, rows, _, exact, _ = t1_case(h, 'p2bs.rsf')
    pk  = rows.copy()
    pk[:, 3] = exact
    zs  = 2.0 * np.arange(41)
    st  = h.write('p2bst.rsf', np.broadcast_to(P2B_SCALE * (v0 + g * zs), (89, 41)).copy(),
                  axes=[(41, 2.0, 0.0), (89, 5.0, -20.0)])
    got = {}
    for sv in ('paths', 'march'):
        vp, side, p, _ = run(h, pk, [f'surface={s}', 'dx=2.5', 'zmax=60', f'start={st}',
                                     f'solver={sv}'], outs=('misout', 'startout', 'covout'))
        h.check(f'P2b {sv} runs', vp is not None, p.stderr.decode())
        if vp is None:
            continue
        truth = (v0 + g * 2.5 * np.arange(vp.shape[1]))[None, :]
        cov   = side['covout'] >= 2.5
        e1    = np.sqrt(np.mean((vp[cov] / np.broadcast_to(truth, vp.shape)[cov] - 1) ** 2))
        e0    = np.sqrt(np.mean((side['startout'][cov] / np.broadcast_to(truth, vp.shape)[cov] - 1)
                                ** 2))
        chi2  = side['misout']
        got[sv] = (chi2, e0, e1, cov.sum())
        h.check(f'P2b {sv} at least one update', chi2.size >= 2, f'{chi2}')
        h.check(f'P2b {sv} chi2 per pick at most 1 at the end', chi2[-1] <= 1.0, f'{chi2}')
        h.check(f'P2b {sv} the rms error over the covered nodes at most half the start\'s',
                cov.any() and e1 <= 0.5 * e0, f'{100 * e1:.3f} against {100 * e0:.3f} percent')
    for sv, (c2, a, b, nc) in got.items():
        nu = c2.size - 1
        print(f'  P2b {sv}: chi2 {np.array2string(c2, precision=4)} ({nu} update'
              f'{"s" * (nu != 1)}; 1); rms of Vp / truth - 1 over {nc} covered nodes '
              f'{100 * b:.3f} percent, the start\'s {100 * a:.3f} ({100 * b / a:.1f} percent of '
              f'it; 50)')


P3_OUTS = ('resout', 'misout', 'startout', 'sdout', 'covout', 'secout', 'wayout', 'chkout',
           'maskout')


def p3_threads(h):
    '''P3: P2's exact picks with nens=3 and checker=4 by the paths, every
    output the same bytes at 1 and 4 threads.'''
    s, rows, _, exact, _ = t1_case(h, 'p3s.rsf')
    pk = rows.copy()
    pk[:, 3] = exact
    args = [f'surface={s}', 'dx=2.5', 'zmax=60', 'solver=paths', 'nens=3', 'checker=4']
    res  = {}
    for nt in ('4', '1'):
        res[nt] = run(h, pk, args, env={'OMP_NUM_THREADS': nt}, outs=P3_OUTS)
        h.check(f'P3 runs on {nt} thread{"s" if nt != "1" else ""}', res[nt][0] is not None,
                res[nt][2].stderr.decode())
    if res['4'][0] is None or res['1'][0] is None:
        return
    same = (res['4'][0].tobytes() == res['1'][0].tobytes()
            and same_bytes(res['4'][1], res['1'][1], P3_OUTS))
    h.check('P3 every output the same bytes at 1 and 4 threads', same)
    m = ENS.search(res['4'][2].stderr.decode())
    print(f'  P3 the same bytes at 1 and 4 threads, {len(P3_OUTS) + 1} outputs: {same}; '
          f'{res["4"][3]:.2f} and {res["1"][3]:.2f} s; members\' final chi2 per pick '
          f'{m.group(2) + " to " + m.group(3) if m else "?"}')


def p4_refused(h):
    '''P4: method=adjoint and fresnel= with the paths, and star=11.'''
    s    = flat(h, 'p4s.rsf')
    rows = np.array([(100.0, 200.0, 100.0, 0.1), (50.0, 300.0, 250.0, 0.25)])
    for name, extra, line_ in (
            ('method=adjoint with the paths', ['solver=paths', 'method=adjoint'],
             f'fbtomo: method=adjoint is the adjoint of the march; give solver=march {SPEC10}'),
            ('fresnel= with the paths', ['solver=paths', 'fresnel=30'],
             f'fbtomo: fresnel= widens the march\'s rays; give solver=march {SPEC10}'),
            ('star=11', ['solver=paths', 'star=11'], f'fbtomo: star= is 1 to 10 {SPEC10}')):
        p0  = h.write(f'p4pk{h.n}.rsf', rows)
        o   = h.out()
        res = h.run([f'surface={s}', 'dx=2.5', 'zmax=20'] + extra + [p0, o])
        err = res.stderr.decode()
        h.check(f'P4 {name}: refused by its line', res.returncode == 1 and line_ in err, err)
        h.check(f'P4 {name}: one line', err.count('\n') == 1, err)
        h.check(f'P4 {name}: before the output exists', not h.exists(o))
        print(f'  P4 {err.strip()}')


NEEDS = re.compile(r'the run needs about (\d+) MB, more than mem=1(?:, (\d+) MB of it the edge '
                   r'table of solver=paths)?')


def p5_memory(h):
    '''P5: the paths' estimate is the march's, each thread's work the
    paths' in place of the marcher's 25 bytes a node, and the edge
    table.'''
    s, px = profile(h, 'p5s.rsf', -20.0, 60.0, 20.0, elev=lambda x: 0.0 * x)
    nz, nx = fit_grid(px, 0.0 * px, 0.0, 40.0, dx=0.1, zmax=16.0)[:2]
    n   = nz * nx
    tab = (n * 40 * 8 + (11 * 11 + 2 * 40) * 4 + nx * 8) / 2 ** 20
    wk  = (33 - 25) * n / 2 ** 20
    mb  = {}
    for sv in ('march', 'paths'):
        p0    = h.write(f'p5pk{sv}.rsf', p1_rows())
        o     = h.out()
        old   = h.env
        h.env = dict(old, OMP_NUM_THREADS='1')
        res   = h.run([f'surface={s}', 'dx=0.1', 'zmax=16', 'mem=1', f'solver={sv}', p0, o])
        h.env = old
        err   = res.stderr.decode()
        m   = NEEDS.search(err)
        h.check(f'P5 {sv} refused under mem=1 by its estimate',
                res.returncode == 1 and m is not None and not h.exists(o)
                and (m.group(2) is not None) == (sv == 'paths'), err)
        if m is not None:
            mb[sv] = (int(m.group(1)), m.group(2))
    if len(mb) < 2 or mb['paths'][1] is None:
        return
    d = mb['paths'][0] - mb['march'][0]
    h.check('P5 the paths\' estimate the march\'s and the table and works, within the rounding',
            abs(d - (tab + wk)) <= 1.0, f'{d} MB against {tab + wk:.3f}')
    h.check('P5 the paths\' line names the table', int(mb['paths'][1]) == round(tab),
            f'{mb["paths"][1]} against {tab:.3f}')
    print(f'  P5 {n} nodes on 1 thread: the march about {mb["march"][0]} MB, the paths about '
          f'{mb["paths"][0]} MB, {mb["paths"][1]} of it the table ({tab:.3f} MB and {wk:.3f} MB of '
          f'work more, computed)')


P6_PROBE = r'''
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gb/error.h"
#include "fa_core.h"
#include "fa_paths.h"

typedef struct { unsigned char *b; size_t n, cap; } rec;

static void put(rec *r, const void *p, size_t k)
{
    if (r->n + k > r->cap) {
        r->cap = 2 * (r->n + k);
        r->b   = realloc(r->b, r->cap);
        if (r->b == NULL) exit(2);
    }
    memcpy(r->b + r->n, p, k);
    r->n += k;
}

/* v = 1000 + 20 z under a surface of 3 + 2 sin(x / 8) m, with a block of
 * 1600 m/s, and with a pocket of air below the surface */
typedef struct { double *vel, *slo, *zs; unsigned char *gnd; int64_t *top; fa_surf sf; } model;

static void make(const fa_grid *g, int block, int pocket, model *m)
{
    int64_t n = g->nz * g->nx, ix, iz, i;
    gb_error e;

    m->vel = malloc((size_t)n * sizeof *m->vel);
    m->slo = malloc((size_t)n * sizeof *m->slo);
    m->gnd = malloc((size_t)n);
    m->top = malloc((size_t)g->nx * sizeof *m->top);
    m->zs  = malloc((size_t)g->nx * sizeof *m->zs);
    if (!m->vel || !m->slo || !m->gnd || !m->top || !m->zs) exit(2);
    for (ix = 0; ix < g->nx; ix++)
        for (iz = 0; iz < g->nz; iz++) {
            double x = g->ox + (double)ix * g->dx, z = g->oz + (double)iz * g->dz;
            double v = 1000.0 + 20.0 * z;

            if (block && x >= 25.0 && x <= 35.0 && z >= 10.0 && z <= 18.0) v = 1600.0;
            if (pocket && x >= 40.0 && x <= 42.0 && z >= 12.0 && z <= 20.0) v = NAN;
            m->vel[ix * g->nz + iz] = z < 3.0 + 2.0 * sin(x / 8.0) ? NAN : v;
        }
    if (fa_ground(g, m->vel, 0.0, m->gnd, m->top, &e) != 0) exit(3);
    for (i = 0; i < n; i++) m->slo[i] = m->gnd[i] ? 1.0 / m->vel[i] : 0.0;
    fa_grid_zs(g, m->top, m->zs);
    memset(&m->sf, 0, sizeof m->sf);
    m->sf.zs = m->zs;
}

/* three sources' paths through et: each field, and at five receivers
 * each time and row, into r */
static void trace(const fa_grid *g, const fa_edgetab *et, fa_pwork *w, rec *r)
{
    static const double s[3][2] = {{5.0, 6.0}, {30.3, 21.7}, {55.0, 8.0}};
    static const double q[5][2] = {{12.5, 7.3}, {33.0, 25.0}, {47.0, 9.5}, {58.6, 28.0},
                                   {41.0, 16.0}};
    int64_t  n = g->nz * g->nx;
    double  *t = malloc((size_t)n * sizeof *t);
    fa_row   row;
    gb_error e;
    int      a, b, rc;

    if (t == NULL) exit(2);
    fa_row_init(&row);
    for (a = 0; a < 3; a++) {
        rc = fa_paths(g, et, s[a][0], s[a][1], w, t, &e);
        put(r, &rc, sizeof rc);
        if (rc != 0) continue;
        put(r, t, (size_t)n * sizeof *t);
        for (b = 0; b < 5; b++) {
            double tt = fa_path_time(g, et, w, q[b][0], q[b][1]);

            put(r, &tt, sizeof tt);
            rc = fa_path_ray(g, et, w, q[b][0], q[b][1], &row, &e);
            put(r, &rc, sizeof rc);
            if (rc != 0) continue;
            put(r, &row.n, sizeof row.n);
            put(r, row.node, (size_t)row.n * sizeof *row.node);
            put(r, row.w, (size_t)row.n * sizeof *row.w);
            put(r, &row.len, sizeof row.len);
            put(r, &row.failed, sizeof row.failed);
        }
    }
    fa_row_free(&row);
    free(t);
}

static int same(const rec *a, const rec *b)
{
    return a->n == b->n && memcmp(a->b, b->b, a->n) == 0;
}

int main(void)
{
    fa_grid     g = {31, 61, 1.0, 1.0, 0.0, 0.0};
    model       ma, mb, mc;
    const model *mm[2];
    const char  *name[2] = {"B", "C"};
    fa_edgetab  kept, fresh;
    fa_pwork   *wk = fa_pwork_new(&g, 5), *wf = fa_pwork_new(&g, 5);
    rec         ra = {NULL, 0, 0};
    gb_error    e;
    int         k;

    if (wk == NULL || wf == NULL) return 2;
    make(&g, 0, 0, &ma);
    make(&g, 1, 0, &mb);
    make(&g, 1, 1, &mc);
    mm[0] = &mb;
    mm[1] = &mc;
    fa_edgetab_init(&kept);
    if (fa_edges(&g, ma.slo, ma.gnd, &ma.sf, 5, &kept, &e) != 0) return 3;
    trace(&g, &kept, wk, &ra);
    for (k = 0; k < 2; k++) {
        rec         rk = {NULL, 0, 0}, rf = {NULL, 0, 0};
        const void *cost = kept.cost;
        size_t      nb;
        int         tab;

        if (fa_edges(&g, mm[k]->slo, mm[k]->gnd, &mm[k]->sf, 5, &kept, &e) != 0) return 3;
        trace(&g, &kept, wk, &rk);
        fa_edgetab_init(&fresh);
        if (fa_edges(&g, mm[k]->slo, mm[k]->gnd, &mm[k]->sf, 5, &fresh, &e) != 0) return 3;
        trace(&g, &fresh, wf, &rf);
        nb  = (size_t)(kept.n * kept.nh) * sizeof *kept.cost;
        tab = kept.nedge == fresh.nedge && memcmp(kept.cost, fresh.cost, nb) == 0 &&
              memcmp(kept.top, fresh.top, (size_t)g.nx * sizeof *kept.top) == 0;
        printf("%s: kept %d table %d record %d of %zu bytes, unlike A's %d, %lld edges\n", name[k],
               kept.cost == cost, tab, same(&rk, &rf), rk.n, !same(&rk, &ra),
               (long long)kept.nedge);
        fa_edgetab_free(&fresh);
        free(rk.b);
        free(rf.b);
    }
    fa_edgetab_free(&kept);
    fa_pwork_free(wk);
    fa_pwork_free(wf);
    free(ra.b);
    return 0;
}
'''


def p6_reused_table(h):
    '''P6: a forward through a table kept for the next model, by a probe
    built from tools/fbtime's sources, against a fresh table's.'''
    src = Path(__file__).resolve().parent.parent / 'tools' / 'fbtime'
    c   = h.work / 'p6probe.c'
    exe = h.work / 'p6probe'
    c.write_text(P6_PROBE)
    q = subprocess.run([os.environ.get('CC') or 'cc', '-std=c99', '-O2',
                        f'-I{h.core / "src" / "libgb" / "include"}', f'-I{src}', str(c),
                        str(src / 'fa_paths.c'), str(src / 'fa_core.c'),
                        str(h.core / 'src' / 'libgb' / 'error.c'), '-lm', '-o', str(exe)],
                       capture_output=True)
    h.check('P6 the probe builds', q.returncode == 0, q.stderr.decode())
    if q.returncode != 0:
        return
    r   = subprocess.run([str(exe)], capture_output=True)
    out = r.stdout.decode()
    h.check('P6 the probe runs', r.returncode == 0, out + r.stderr.decode())
    for name, what in (('B', 'on the same ground'), ('C', 'with a pocket of air')):
        m = re.search(rf'^{name}: kept (\d) table (\d) record (\d) of (\d+) bytes, unlike A\'s (\d), '
                      r'(\d+) edges$', out, re.M)
        h.check(f'P6 {name}, {what}: the table\'s arrays kept', m is not None and m.group(1) == '1',
                out)
        h.check(f'P6 {name}, {what}: the edges the bytes of a fresh table\'s',
                m is not None and m.group(2) == '1', out)
        h.check(f'P6 {name}, {what}: the fields, times and rows the bytes of a fresh table\'s, '
                f'and not the first model\'s', m is not None and m.group(3) == '1'
                and m.group(5) == '1', out)
        if m is not None:
            print(f'  P6 {name} {what}: arrays kept {m.group(1)}, edges the same {m.group(2)} '
                  f'({m.group(6)} taken), paths the same {m.group(3)} over {m.group(4)} bytes, '
                  f'unlike the first model\'s {m.group(5)}')


N1_OUTS = ('resout', 'misout', 'startout', 'covout')


def n1_three(h):
    '''N1: T1's noisy picks of three columns against their n1 = 4 form.'''
    v0, g = T1_V0G
    s, rows, _, _, noisy = t1_case(h, 'n1s.rsf')
    four  = rows.copy()
    four[:, 3] = noisy
    three = four[:, [0, 1, 3]].copy()
    zs    = 2.0 * np.arange(41)
    st    = h.write('n1st.rsf', np.broadcast_to(P2B_SCALE * (v0 + g * zs), (89, 41)).copy(),
                    axes=[(41, 2.0, 0.0), (89, 5.0, -20.0)])
    base  = [f'surface={s}', 'dx=2.5', 'zmax=60']
    for name, args in (('the march', []), ('the paths', ['solver=paths']),
                       ('the rays from P2b\'s start', [f'start={st}']),
                       ('method=adjoint from P2b\'s start', [f'start={st}', 'method=adjoint'])):
        got = {}
        for n1, pk in ((4, four), (3, three)):
            vp, side, p, _ = run(h, pk, base + args, outs=N1_OUTS)
            h.check(f'N1 {name} n1 = {n1} runs', vp is not None, p.stderr.decode())
            if vp is None:
                return
            got[n1] = (vp, side)
        same = (got[4][0].tobytes() == got[3][0].tobytes()
                and same_bytes(got[4][1], got[3][1], N1_OUTS))
        h.check(f'N1 {name}: every output the bytes of n1 = 4\'s', same)
        nu = got[3][1]['misout'].size - 1
        print(f'  N1 {name}: vp.rsf and {", ".join(N1_OUTS)} of n1 = 3 the bytes of n1 = 4\'s: '
              f'{same}; {nu} update{"s" * (nu != 1)}')
    p0  = h.write('n1bad.rsf', np.zeros((2, 5)))
    o   = h.out()
    res = h.run(base + [p0, o])
    err = res.stderr.decode()
    h.check('N1 a table of n1 = 5 refused by its line',
            res.returncode == 1 and 'fbtomo: the picks are n1 = 3 (xs, xr, time), 4 (xs, xr, '
            'distance, time), 6 (xs, es, xr, er, distance, time) or 7 (the same and the time\'s '
            f'uncertainty), not n1 = 5 {SPEC}' in err, err)
    h.check('N1 a table of n1 = 5 refused before the output exists', not h.exists(o))


SPEC11   = '(docs/specs/first-arrival-tomography-v1.md sect. 11)'
N2_MODEL = np.array([[0.01, 2400.0, 4.0], [0.0, 1.0, 0.0], [0.01, 2400.0, 6.0]])
N2_FILL  = ('fbtomo: 1 of 3 refractor= nodes have no depth or no v2 above v1=; filled from their '
            f'neighbours {SPEC11}')


def n2_case(h):
    '''N2's surface, refractor= and arguments, on P1's line.'''
    s  = flat(h, 'n2s.rsf', 60.0)
    rf = h.write('n2r.rsf', N2_MODEL, axes=[(3, 1.0, 0.0), (3, 20.0, 0.0)])
    return s, rf, [f'surface={s}', 'dx=1', 'zmax=16', 'ncell=1', f'refractor={rf}', 'v1=800']


def n2_refractor(h):
    '''N2: PR #17's filled refractor node, and the layered start.'''
    s, rf, args = n2_case(h)
    vp, side, p, _ = run(h, p1_rows(), args + ['niter=0'], outs=('startout',))
    err = p.stderr.decode()
    h.check('N2 runs', vp is not None, err)
    if vp is None:
        return
    h.check('N2 stderr has the fill\'s line, 1 of 3 refractor= nodes', N2_FILL in err, err)
    st   = side['startout']
    xn   = -2.0 + np.arange(st.shape[0])
    zn   = np.arange(st.shape[1], dtype=float)
    dep  = np.interp(xn, [0.0, 20.0, 40.0], [4.0, 5.0, 6.0])
    want = np.where(zn[None, :] < dep[:, None], 800.0, 2400.0)
    ok   = np.allclose(st, want, rtol=1e-12, atol=0.0)
    c20  = st[22]
    h.check('N2 startout= is 800 m/s above the depth and 2400 at it and below, the depth linear '
            'between the nodes and held beyond them, at every node', ok,
            f'{np.argwhere(~np.isclose(st, want, rtol=1e-12, atol=0.0))[:5]}')
    h.check('N2 at x = 20 m 800 above 5 m and 2400 below',
            np.allclose(c20[:5], 800.0, rtol=1e-12, atol=0.0) and
            np.allclose(c20[6:], 2400.0, rtol=1e-12, atol=0.0), f'{c20}')
    print(f'  N2 the fill\'s line {N2_FILL in err}; startout= the rule at all {st.size} nodes '
          f'{ok}; at x = 20 m, depths 0 to 7 m: {np.array2string(c20[:8], precision=6)}')
    for name, extra in (('solver=paths', ['solver=paths']), ('method=adjoint', ['method=adjoint'])):
        vq, sq, q, _ = run(h, p1_rows(), args + ['niter=0'] + extra, outs=('startout',))
        h.check(f'N2 {name} runs', vq is not None, q.stderr.decode())
        if vq is not None:
            h.check(f'N2 {name} startout= the march\'s bytes',
                    sq['startout'].tobytes() == st.tobytes())
    ## the members perturb the layered start: with pert=0 and niter=0
    ## member 1 is member 0's start, so the mean is it and the spread 0
    ve, se, q, _ = run(h, p1_rows(), args + ['niter=0', 'nens=2', 'pert=0', 'chimax=1e9'],
                       outs=('sdout',))
    err = q.stderr.decode()
    h.check('N2 nens=2 runs, no v0 and g named', ve is not None and ENS.search(err) is not None
            and 'v0 and g each within pert=' not in err, err)
    if ve is not None:
        h.check('N2 nens=2 pert=0 niter=0: the mean the layered start\'s bytes, the spread 0',
                ve.tobytes() == st.tobytes() and not se['sdout'].any())


def n3_refused(h):
    '''N3: the refractor's refusals, one line each, before the output.'''
    s, rf, _ = n2_case(h)
    pk   = h.write('n3p.rsf', p1_rows())
    none = N2_MODEL.copy()
    none[:, 2] = 0.0
    rn   = h.write('n3none.rsf', none, axes=[(3, 1.0, 0.0), (3, 20.0, 0.0)])
    four = h.write('n3four.rsf', np.ones((3, 4)))
    st   = h.write('n3st.rsf', np.full((41, 21), 800.0), axes=[(21, 1.0, 0.0), (41, 1.0, -2.0)])
    base = [f'surface={s}', 'dx=1', 'zmax=16', 'ncell=1']
    for name, extra, line in (
            ('no usable node', [f'refractor={rn}', 'v1=800'],
             'refractor= has no node with a depth above zero and v2 above v1='),
            ('refractor= without v1=', [f'refractor={rf}'],
             "refractor= is delaytime's model and needs v1=, the velocity above it, m/s"),
            ('refractor= with start=', [f'refractor={rf}', 'v1=800', f'start={st}'],
             'start= and refractor= are two start models; give one'),
            ('v1= without refractor=', ['v1=800'],
             "v1= is the velocity above refractor='s depth, and has no use without it"),
            ('direct= with refractor=', [f'refractor={rf}', 'v1=800', 'direct=y'],
             'direct= chooses where the fitted start takes its surface speed, and refractor= '
             'gives the start itself, so direct= has no use with it'),
            ('refractor= of n1 = 4', [f'refractor={four}', 'v1=800'],
             "refractor= is delaytime's model, n1 = 3 (delay, v2, depth) by its nodes along the "
             'line, their spacing above zero')):
        o   = h.out()
        res = h.run(base + extra + [pk, o])
        err = res.stderr.decode()
        h.check(f'N3 {name}: refused by its line, one line',
                res.returncode == 1 and err == f'fbtomo: {line} {SPEC11}\n', err)
        h.check(f'N3 {name}: before the output exists', not h.exists(o))


LADDER = re.compile(r'fbtomo: choose=(\w+) on a ladder of (\d+) weights .* rung,? (\d+) of '
                    r'(\d+), lambda (\S+), fixed for member 0, every member and the '
                    r'checkerboard ' + re.escape(SPEC11))


def corner(chi2, rough, npk):
    '''the test's own corner: of the interior rungs, the one of greatest
    signed curvature through its neighbours on (ln sqrt(N chi2), ln R),
    and the curvatures, NaN where left out.'''
    best, most, ks = -1, -np.inf, []
    with np.errstate(divide='ignore', invalid='ignore'):
        x, y = 0.5 * np.log(npk * chi2), np.log(rough)
        for i in range(1, len(x) - 1):
            ax, ay = x[i] - x[i - 1], y[i] - y[i - 1]
            bx, by = x[i + 1] - x[i], y[i + 1] - y[i]
            cx, cy = x[i + 1] - x[i - 1], y[i + 1] - y[i - 1]
            d = np.hypot(ax, ay) * np.hypot(bx, by) * np.hypot(cx, cy)
            if not (np.isfinite(d) and d > 1e-12):
                ks.append(np.nan)
                continue
            k = -2.0 * (ax * by - ay * bx) / d
            ks.append(k)
            if k > most:
                best, most = i, k
    return best, np.array(ks)


def c_case(h):
    '''the C cases' picks and arguments: T1's noisy picks at their
    noise, from P2b's start.'''
    v0, g = T1_V0G
    s, rows, _, _, noisy = t1_case(h, 'cs.rsf')
    pk = rows.copy()
    pk[:, 3] = noisy
    zs = 2.0 * np.arange(41)
    st = h.write('cst.rsf', np.broadcast_to(P2B_SCALE * (v0 + g * zs), (89, 41)).copy(),
                 axes=[(41, 2.0, 0.0), (89, 5.0, -20.0)])
    return pk, [f'surface={s}', 'dx=2.5', 'zmax=60', f'start={st}', 'sigma=0.0005']


def ladder(h, pk, args, name):
    '''a run with choose= and lcurveout=: (the table as (n, 3), the
    match of its ladder's line, the process, the seconds), or None.'''
    vp, side, p, sec = run(h, pk, args, outs=('lcurveout',))
    err = p.stderr.decode()
    m   = LADDER.search(err)
    h.check(f'{name} runs and states its rung and weight', vp is not None and m is not None, err)
    if vp is None or m is None:
        return None
    return side['lcurveout'].reshape(-1, 3), m, p, sec


C_LMAX = 1000.0         # C1 to C3's smoothest weight, so that the ladder starts above chi2 1


def c_weights(h):
    '''C1 to C3: the corner, the rule of chi2, and the weight fixed.'''
    pk, args = c_case(h)
    args = args + [f'lmax={C_LMAX:g}']
    r1 = ladder(h, pk, args + ['choose=lcurve'], 'C1')
    r2 = ladder(h, pk, args + ['choose=chi'], 'C2')
    if r1 is None or r2 is None:
        return
    tab, m, p, sec = r1
    n    = tab.shape[0]
    want = C_LMAX * (1.0 / C_LMAX) ** (np.arange(n) / (n - 1))
    h.check('C1 lcurveout= holds nlambda=8 rows of the ladder\'s weights within 1e-12',
            n == 8 and np.abs(tab[:, 0] / want - 1).max() <= 1e-12, f'{tab[:, 0]}')
    h.check('C1 chi2 per pick non-increasing down the ladder', (np.diff(tab[:, 1]) <= 0).all(),
            f'{tab[:, 1]}')
    best, ks = corner(tab[:, 1], tab[:, 2], pk.shape[0])
    got  = int(m.group(3)) - 1
    lam  = float(m.group(5))
    h.check('C1 the corner found by the curvature rule',
            best >= 0 and "the L-curve's corner at rung" in p.stderr.decode(), f'{ks}')
    h.check('C1 the rung stderr names is the test\'s corner, at its weight',
            got == best and abs(lam / tab[best, 0] - 1) < 1e-5, f'{got} {best} {lam} {ks}')
    print(f'  C1 the ladder, (lambda, chi2, R) by rung: {np.array2string(tab, precision=4)}; '
          f'curvatures {np.array2string(ks, precision=3)}; the corner rung {best + 1} of {n}, '
          f'stderr\'s {got + 1}, lambda {lam}; {sec:.2f} s')
    tab2, m2, _, _ = r2
    rule = next((i for i in range(n) if tab2[i, 1] <= 1.0), n - 1)
    got2 = int(m2.group(3)) - 1
    h.check('C2 the ladder the bytes of C1\'s', tab2.tobytes() == tab.tobytes())
    h.check('C2 rungs above chi2 1 and at or below it met', tab2[0, 1] > 1.0 >= tab2[-1, 1],
            f'{tab2[:, 1]}')
    h.check('C2 the rung stderr names is the smoothest of chi2 at most 1, at its weight',
            got2 == rule and abs(float(m2.group(5)) / tab2[rule, 0] - 1) < 1e-5, f'{got2} {rule}')
    print(f'  C2 chi2 per pick down the ladder {np.array2string(tab2[:, 1], precision=4)}: the '
          f'smoothest at most 1 is rung {rule + 1}, stderr\'s {got2 + 1}, lambda {m2.group(5)}')

    ## C3: the chosen weight fixed for member 0, every member and the
    ## checkerboard, against the same weight given by hand
    outs = ('misout', 'sdout', 'chkout')
    ens  = ['nens=3', 'checker=4']
    vc, sc, pc, _ = run(h, pk, args + ens + ['choose=lcurve'], outs=outs)
    errc = pc.stderr.decode()
    mc   = LADDER.search(errc)
    h.check('C3 runs and stderr states the chosen weight', vc is not None and mc is not None, errc)
    if vc is None or mc is None:
        return
    w    = float(tab[int(mc.group(3)) - 1, 0])
    hand = [a for a in args if not a.startswith('lmax=')] + [f'lam0={w!r}', 'lamfac=1',
                                                             f'lammin={w!r}']
    vf, sf, pf, _ = run(h, pk, hand + ens, outs=outs)
    h.check('C3 the weight fixed by hand runs', vf is not None, pf.stderr.decode())
    if vf is None:
        return
    m0   = re.search(r'fbtomo: chi2 \S+ at the start, \S+ after \d+ updates?, lambda (\S+) to '
                     r'(\S+)\n', errc)
    same = vc.tobytes() == vf.tobytes() and same_bytes(sc, sf, outs)
    h.check('C3 member 0\'s line at the chosen weight alone',
            m0 is not None and m0.group(1) == m0.group(2) and
            abs(float(m0.group(1)) / w - 1) < 1e-5, errc)
    h.check('C3 vp.rsf, misout=, sdout= and chkout= the bytes of choose=none at that weight', same)

    ## and the ladder's run the same bytes on one thread
    outs1 = outs + ('lcurveout',)
    v4, s4, _, _ = run(h, pk, args + ens + ['choose=lcurve'], env={'OMP_NUM_THREADS': '4'},
                       outs=outs1)
    v1, s1, p1, _ = run(h, pk, args + ens + ['choose=lcurve'], env={'OMP_NUM_THREADS': '1'},
                        outs=outs1)
    thr = (v4 is not None and v1 is not None and v4.tobytes() == v1.tobytes() and
           same_bytes(s4, s1, outs1))
    h.check('C3 every output the same bytes at 1 and 4 threads', thr, p1.stderr.decode())
    print(f'  C3 nens=3 checker=4 at lambda {w!r}: member 0 at {m0.group(1) if m0 else "?"} to '
          f'{m0.group(2) if m0 else "?"}; vp.rsf, misout=, sdout= and chkout= the bytes of '
          f'lam0= and lammin= that weight with lamfac=1: {same}; at 1 and 4 threads, with '
          f'lcurveout=, the same bytes: {thr}')


def c1b_middle(h):
    '''C1b: P1's constant line, whose start fits exactly, so that every
    rung keeps it and no interior rung's curvature is computed: the
    middle rung, nlambda / 2 from 0.'''
    s = flat(h, 'c1bs.rsf', 60.0)
    r = ladder(h, p1_rows(), [f'surface={s}', 'dx=1', 'zmax=16', 'choose=lcurve'], 'C1b')
    if r is None:
        return
    tab, m, p, _ = r
    best, ks = corner(tab[:, 1], tab[:, 2], p1_rows().shape[0])
    got  = int(m.group(3)) - 1
    h.check('C1b no interior rung\'s curvature, the middle rung',
            best < 0 and got == tab.shape[0] // 2 and 'so the middle rung' in p.stderr.decode(),
            f'{best} {got} {ks}')
    print(f'  C1b P1\'s line: chi2 {np.array2string(tab[:, 1], precision=4)} and R '
          f'{np.array2string(tab[:, 2], precision=4)} on every rung, no curvature computed, the '
          f'middle rung {got + 1} of {tab.shape[0]}, lambda {m.group(5)}')


def c4_refused(h):
    '''C4: the ladder's refusals, one line each, before the output.'''
    pk, args = c_case(h)
    p0     = h.write('c4p.rsf', pk)
    lad    = ('nlambda=, lmax=, lmin= and lcurveout= are the ladder of choose=lcurve and '
              'choose=chi; choose=none takes lambda from lam0=, lamfac= and lammin=')
    rng    = 'nlambda= is 3 or more, 0 < lmin= < lmax=, and choose= needs niter= of 1 or more'
    for name, extra, line in (
            ('lam0= with choose=lcurve', ['choose=lcurve', 'lam0=50'],
             "lam0=, lamfac= and lammin= are choose=none's schedule; choose=lcurve and "
             'choose=chi take lambda from their ladder'),
            ('nlambda= with choose=none', ['nlambda=4'], lad),
            ('lcurveout= with choose=none', ['lcurveout=c4l.rsf'], lad),
            ('nlambda=2', ['choose=chi', 'nlambda=2'], rng),
            ('lmin= at lmax=', ['choose=lcurve', 'lmin=100'], rng),
            ('niter=0 with choose=chi', ['choose=chi', 'niter=0'], rng)):
        o   = h.out()
        res = h.run(args + extra + [p0, o])
        err = res.stderr.decode()
        h.check(f'C4 {name}: refused by its line, one line',
                res.returncode == 1 and err == f'fbtomo: {line} {SPEC11}\n', err)
        h.check(f'C4 {name}: before the output exists',
                not h.exists(o) and not h.exists('c4l.rsf'))


def c5_solvers(h):
    '''C5: choose=chi by the paths and by the adjoint.'''
    pk, args = c_case(h)
    for name, extra in (('solver=paths', ['solver=paths']), ('method=adjoint', ['method=adjoint'])):
        r = ladder(h, pk, args + ['choose=chi'] + extra, f'C5 {name}')
        if r is None:
            continue
        tab, m, _, sec = r
        rule = next((i for i in range(tab.shape[0]) if tab[i, 1] <= 1.0), tab.shape[0] - 1)
        h.check(f'C5 {name} its rung the rule\'s from its own table',
                int(m.group(3)) - 1 == rule, f'{m.group(3)} {rule} {tab[:, 1]}')
        print(f'  C5 {name}: chi2 per pick down the ladder '
              f'{np.array2string(tab[:, 1], precision=4)}, rung {m.group(3)}, lambda '
              f'{m.group(5)}; {sec:.2f} s')


SPEC12   = '(docs/specs/first-arrival-tomography-v1.md sect. 12)'
DISAGREE = re.compile(r'fbtomo: maskout= leaves out (\d+) of (\d+) ground nodes: .*, (\d+) '
                      r'disagree with agree= by more than maxdiff=(\S+) ' + re.escape(SPEC8))
JVSLINE  = re.compile(r'fbtomo: jvsout= holds (\d+) of (\d+) rows, (\d+) cells? by (\d+) depths?: '
                      r'.* jvsx=(\S+) m along the line and jvswin=(\S+) m in depth .*; the cells at '
                      r'(.*) ' + re.escape(SPEC12))
JVS_COLS = 'f,value,sigma,type,mode,cell,depth'
G_CELLS  = np.array([[0, 0, 10.0, 0, 0], [1, 0, 20.0, 0, 0], [2, 0, 30.0, 0, 0]], 'f4')


def side_file(h, k):
    '''the file run() named for side output k in its last call.'''
    return f'{k}{h.n}.rsf'


def g_case(h):
    '''G1 and G2's picks and arguments: T1's noisy picks with nens=2.'''
    s, rows, _, _, noisy = t1_case(h, 'gs.rsf')
    pk = rows.copy()
    pk[:, 3] = noisy
    return pk, [f'surface={s}', 'dx=2.5', 'zmax=60', 'nens=2']


def same_grid(h, name, src, arr, dtype=None, **change):
    '''arr written on src's axes and top_elevation, in src's type or
    dtype, with o1, o2 or the key changed by change.'''
    f     = h.read(src)
    ax    = [(a.n, a.d, a.o) for a in f.axes]
    top   = float(f.header['top_elevation']) + change.get('top', 0.0)
    ax[0] = (ax[0][0], ax[0][1], ax[0][2] + change.get('o1', 0.0))
    ax[1] = (ax[1][0], ax[1][1], ax[1][2] + change.get('o2', 0.0))
    return h.write(name, np.asarray(arr, dtype or np.asarray(f.array).dtype), axes=ax,
                   keys={'top_elevation': top})


def g1_g2_agree(h):
    '''G1 and G2: agree= its own run's full=, from a float table and a
    double one, the float full='s values also given as double; and
    twice it.'''
    pk, args = g_case(h)
    keep     = None
    for kind, rows in (('float', pk.astype('f4')), ('double', pk)):
        vp, side, p, _ = run(h, rows, args, outs=('maskout', 'full'))
        h.check(f'G1 {kind} table: the run without agree= runs, full= written', vp is not None,
                p.stderr.decode())
        if vp is None:
            continue
        full = side_file(h, 'full')
        arr  = np.asarray(h.read(full).array)
        h.check(f'G1 {kind} table: full= float', arr.dtype == np.float32, f'{arr.dtype}')
        agrees = [('its full=', full, (None, '1e-9') if kind == 'float' else (None,))]
        if kind == 'float':
            agrees.append(('its full= as double', same_grid(h, 'g1dbl.rsf', full, arr, dtype='f8'),
                           (None, '1e-9')))
        for what, path, mds in agrees:
            for md in mds:
                extra = [f'agree={path}'] + ([f'maxdiff={md}'] if md else [])
                vq, sq, q, _ = run(h, rows, args + extra, outs=('maskout',))
                err  = q.stderr.decode()
                m    = DISAGREE.search(err)
                tag  = f'G1 {kind} table, agree= {what}, maxdiff={md or 0.2}'
                h.check(f'{tag} runs', vq is not None, err)
                if vq is None:
                    continue
                same = sq['maskout'].tobytes() == side['maskout'].tobytes()
                h.check(f'{tag}: maskout= the bytes of the run without agree=', same)
                h.check(f'{tag}: the mask\'s line counts 0 disagreeing',
                        m is not None and m.group(3) == '0', err)
                print(f'  {tag}: maskout= the same bytes {same}, {m.group(3) if m else None} '
                      f'disagreeing, {m.group(1) if m else None} of {m.group(2) if m else None} '
                      'left out')
        if kind == 'float':
            keep = (rows, vp, arr, full)
    if keep is None:
        return
    rows, vp, arr, full = keep
    twice = same_grid(h, 'g2twice.rsf', full, 2.0 * arr)
    vq, sq, q, _ = run(h, rows, args + [f'agree={twice}'], outs=('maskout',))
    err = q.stderr.decode()
    m   = DISAGREE.search(err)
    ng  = int((vp > 0).sum())
    h.check('G2 agree= twice full= runs', vq is not None, err)
    if vq is None:
        return
    h.check('G2 every ground node NaN in maskout=', np.isnan(sq['maskout']).all(),
            f'{(~np.isnan(sq["maskout"])).sum()} kept')
    h.check('G2 the mask\'s line counts every ground node disagreeing and left out',
            m is not None and int(m.group(3)) == ng and int(m.group(1)) == ng
            and int(m.group(2)) == ng, err)
    print(f'  G2: {(~np.isnan(sq["maskout"])).sum()} of {ng} ground nodes kept; the line: '
          f'{m.group(3) if m else None} disagreeing, {m.group(1) if m else None} of '
          f'{m.group(2) if m else None} left out')


def g3_other_grid(h):
    '''G3: agree= of another grid or another top_elevation, refused
    before any inversion.'''
    s    = flat(h, 'g3s.rsf', 60.0)
    base = [f'surface={s}', 'dx=1', 'zmax=16']
    v2, _, p2, _ = run(h, p1_rows(), [f'surface={s}', 'dx=2', 'zmax=16'], outs=('full',))
    f2   = side_file(h, 'full')
    v1, _, p1, _ = run(h, p1_rows(), base, outs=('full',))
    f1   = side_file(h, 'full')
    h.check('G3 the full= of dx=2 and of dx=1 written', v2 is not None and v1 is not None,
            p2.stderr.decode() + p1.stderr.decode())
    if v1 is None or v2 is None:
        return
    g    = h.read(f1)
    ax   = g.axes
    top  = float(g.header['top_elevation'])
    line = (f'fbtomo: agree= is another run\'s Vp on this run\'s grid: n1 = {ax[0].n} and n2 = '
            f'{ax[1].n} nodes, d1 = d2 = {ax[0].d:g} m, o1 = 0, o2 = {ax[1].o:g} m and '
            f'top_elevation {top:g} m, each within 1e-6 of a spacing and the key within 1e-6 m '
            f'{SPEC12}\n')
    arr  = np.asarray(g.array)
    pk   = h.write('g3p.rsf', p1_rows())
    for name, path in (('dx 2 against 1', f2),
                       ('top_elevation 1 m off', same_grid(h, 'g3top.rsf', f1, arr, top=1.0)),
                       ('o1 half a spacing off', same_grid(h, 'g3o1.rsf', f1, arr, o1=0.5)),
                       ('o2 1e-3 of a spacing off', same_grid(h, 'g3o2.rsf', f1, arr, o2=1e-3))):
        o   = h.out()
        res = h.run(base + [f'agree={path}', 'maskout=g3m.rsf', 'full=g3f.rsf', pk, o])
        err = res.stderr.decode()
        h.check(f'G3 {name}: refused by its line, the one line on stderr',
                res.returncode == 1 and err == line, err)
        h.check(f'G3 {name}: before any output exists',
                not h.exists(o) and not h.exists('g3m.rsf') and not h.exists('g3f.rsf'))
    ok = same_grid(h, 'g3ok.rsf', f1, arr, o1=1e-9, o2=-1e-9, top=1e-9)
    vq, _, q, _ = run(h, p1_rows(), base + [f'agree={ok}'], outs=('maskout',))
    h.check('G3 a grid within 1e-6 of a spacing and the key within 1e-6 m is taken',
            vq is not None, q.stderr.decode())
    print(f'  G3: the refusal\'s line {line.strip()}')


def g4_refused(h):
    '''G4: maxdiff= without agree=, and not above zero.'''
    s   = flat(h, 'g4s.rsf', 60.0)
    pk  = h.write('g4p.rsf', p1_rows())
    ag  = h.write('g4a.rsf', np.full((45, 17), 800.0, 'f4'), axes=[(17, 1.0, 0.0), (45, 1.0, -2.0)])
    for name, extra, why in (
            ('maxdiff= without agree=', ['maxdiff=0.1'],
             "maxdiff= is agree='s largest difference, and has no use without it"),
            ('maxdiff=0', [f'agree={ag}', 'maxdiff=0'],
             'maxdiff= is above zero and finite: agree= leaves out a node whose two values differ '
             'by more than maxdiff= times their mean')):
        o   = h.out()
        res = h.run([f'surface={s}', 'dx=1', 'zmax=16'] + extra + [pk, o])
        err = res.stderr.decode()
        h.check(f'G4 {name}: refused by its line, one line',
                res.returncode == 1 and err == f'fbtomo: {why} {SPEC12}\n', err)
        h.check(f'G4 {name}: before the output exists', not h.exists(o))


def u1_full(h):
    '''U1: full=, every air node its column's first ground node.'''
    s, _ = profile(h, 'u1s.rsf', -20.0, 420.0, 20.0,
                   elev=lambda x: 6.0 - 6.0 * np.abs(np.asarray(x) - 200.0) / 220.0)
    _, rows, _, _, noisy = t1_case(h, 'u1t.rsf')
    pk = rows.copy()
    pk[:, 3] = noisy
    vp, side, p, _ = run(h, pk, [f'surface={s}', 'dx=2.5', 'zmax=60', 'niter=2'], outs=('full',))
    h.check('U1 runs', vp is not None, p.stderr.decode())
    if vp is None:
        return
    fl   = side['full']
    gnd  = vp > 0
    top  = np.argmax(gnd, axis=1)
    v32  = vp.astype('f4').astype('f8')
    want = v32.copy()
    for ix in range(vp.shape[0]):
        want[ix, :top[ix]] = v32[ix, top[ix]]
    f, g = h.read(side_file(h, 'full')), h.read(side['path'])
    h.check('U1 full= float, the picks and vp.rsf double',
            np.asarray(f.array).dtype == np.float32 and np.asarray(g.array).dtype == np.float64,
            f'{np.asarray(f.array).dtype} {np.asarray(g.array).dtype}')
    h.check('U1 the grid has air, so the fill is tested', (~gnd).sum() > 0, f'{(~gnd).sum()}')
    h.check('U1 full= every node positive and finite', np.isfinite(fl).all() and (fl > 0).all())
    h.check('U1 full= vp.rsf\'s values rounded to float on the ground nodes',
            fl[gnd].tobytes() == v32[gnd].tobytes())
    h.check('U1 full= each air node its column\'s first ground node',
            fl.tobytes() == want.tobytes())
    h.check('U1 full= on vp.rsf\'s axes and top_elevation, in m/s',
            [(a.n, a.d, a.o) for a in f.axes] == [(a.n, a.d, a.o) for a in g.axes]
            and f.header.get('top_elevation') == g.header.get('top_elevation')
            and f.header.get('fbtomo_unit') == 'm/s' and f.axes[0].o == 0.0)
    print(f'  U1: {(~gnd).sum()} air nodes of {gnd.size} filled from their column\'s first ground '
          f'node; full= {fl.min():.1f} to {fl.max():.1f} m/s')


def jvs_rule(vp, mask, sd, xn, zb, pos, depths, win, wx, dx):
    '''sect. 12's rows by the test: for each cell's position along the
    line and each depth, the ground nodes within wx along the line and
    win in depth below the profile, each a spacing's 1e-9 wider, those
    the mask keeps, and a row where they are one or more and half of the
    window's or more: (the rows, the windows the half rule refuses).'''
    gnd  = vp > 0
    tol  = 1e-9 * dx
    rows, half = [], 0
    for k, s in enumerate(pos):
        for d in depths:
            w    = gnd & (np.abs(xn - s) <= wx + tol)[:, None] & (np.abs(zb - d) <= win + tol)
            kept = w & ~np.isnan(mask)
            nk, nw = int(kept.sum()), int(w.sum())
            if nk == 0 or 2 * nk < nw:
                half += nk > 0
                continue
            sig = 0.1 if sd is None else max(0.05, float(np.mean(sd[kept] / vp[kept])))
            rows.append((0.0, float(np.mean(vp[kept])), sig, 4.0, 0.0, float(k), d))
    return np.array(rows).reshape(-1, 7), half


def p1_nodes(vp, top=0.0, elev=None):
    '''P1's node positions: x (nx) and the depth below the profile (nx,
    nz), dx=1 from x = -2 m and o1 = 0 at top_elevation top.'''
    xn = -2.0 + np.arange(vp.shape[0])
    el = np.zeros_like(xn) if elev is None else elev(xn)
    return xn, np.arange(vp.shape[1])[None, :] - top + el[:, None]


def jvs_run(h, extra, outs=('maskout',), surface=None, cells=G_CELLS, env=None):
    '''P1's run with jvsout=: (vp, outputs, the rows as (n, 7), the
    process, the line's match, the cells' file).'''
    s  = surface or flat(h, 'vs.rsf', 60.0)
    cf = h.write(f'vc{h.n}.rsf', cells)
    vp, side, p, _ = run(h, p1_rows(), [f'surface={s}', 'dx=1', 'zmax=16', f'jvscells={cf}']
                         + extra, env=env, outs=outs + ('jvsout',))
    if vp is None:
        return None, side, None, p, None, cf
    return vp, side, side['jvsout'].reshape(-1, 7), p, JVSLINE.search(p.stderr.decode()), cf


def v1_rows(h):
    '''V1: P1's rows at jvsdepth=2,4, and the half rule.'''
    vp, side, tab, p, m, cf = jvs_run(h, ['covmin=0', 'twoway=n', 'jvsdepth=2,4'])
    err = p.stderr.decode()
    jf  = side_file(h, 'jvsout')
    h.check('V1 runs and states its rows', vp is not None and m is not None, err)
    if vp is None or m is None:
        return None
    xn, zb   = p1_nodes(vp)
    want, _  = jvs_rule(vp, side['maskout'], None, xn, zb, G_CELLS[:, 2], (2.0, 4.0), 2.0, 5.0, 1.0)
    hdr      = h.read(jf).header
    h.check('V1 six rows, three cells by two depths, and the line says so',
            tab.shape == (6, 7) and m.group(1) == '6' and m.group(2) == '6', f'{tab.shape} {err}')
    h.check('V1 each row (0, value, 0.1, 4, 0, cell, depth), cell by cell and depth by depth',
            tab.shape == (6, 7) and (tab[:, 0] == 0).all() and (tab[:, 3] == 4).all()
            and (tab[:, 4] == 0).all() and np.allclose(tab[:, 2], 0.1, rtol=1e-6, atol=0.0)
            and (tab[:, 5] == [0, 0, 1, 1, 2, 2]).all() and (tab[:, 6] == [2, 4, 2, 4, 2, 4]).all(),
            f'{tab}')
    h.check('V1 each value within 2 percent of 800 m/s',
            tab.size > 0 and np.abs(tab[:, 1] / 800.0 - 1.0).max() <= 0.02, f'{tab[:, 1]}')
    h.check('V1 the rows the test computes', tab.shape == want.shape
            and np.allclose(tab, want, rtol=1e-6, atol=0.0), f'{tab}\n{want}')
    h.check('V1 fbtomo_columns names the columns, the cells at their x',
            hdr.get('fbtomo_columns') == JVS_COLS and m.group(7).startswith('their x'), f'{hdr} {err}')
    print(f'  V1: {tab.shape[0]} rows, values {np.array2string(tab[:, 1], precision=3)} m/s, '
          f'sigma {tab[0, 2]:.3g}; the cells at {m.group(7)}')
    ## the half rule on the default mask, which keeps the surface row alone
    for depths, win, n in (('2,4', None, 0), ('0.5,1', '1', 3)):
        extra = [f'jvsdepth={depths}'] + ([f'jvswin={win}'] if win else [])
        vq, sq, tq, q, mq, _ = jvs_run(h, extra)
        h.check(f'V1 the default mask at jvsdepth={depths} runs', vq is not None and mq is not None,
                q.stderr.decode())
        if vq is None or mq is None:
            continue
        d          = tuple(float(x) for x in depths.split(','))
        rule, half = jvs_rule(vq, sq['maskout'], None, xn, zb, G_CELLS[:, 2], d,
                              float(win) if win else 2.0, 5.0, 1.0)
        h.check(f'V1 the default mask at jvsdepth={depths}: {n} rows, the rule\'s, the half rule '
                'refusing a window with a kept node', tq.shape == (n, 7) and rule.shape == (n, 7)
                and np.allclose(tq, rule, rtol=1e-6, atol=0.0) and half > 0
                and mq.group(1) == str(n), f'{tq}\n{rule}\n{half}')
        print(f'  V1 the default mask, {(~np.isnan(sq["maskout"])).sum()} nodes kept, '
              f'jvsdepth={depths}: {tq.shape[0]} rows, {half} windows of a kept node refused by '
              'the half rule')
    return dict(tab=tab, cells=cf, path=jf)


V2_ARGS = ['nens=3', 'pert=0.3', 'covmin=0', 'twoway=n', 'sdmax=10', 'jvsdepth=1,4,8,12']


def v2_sigma(h):
    '''V2: sigma from an ensemble's spread, and the new outputs the same
    bytes at 1 and 4 threads.'''
    vp, side, tab, p, m, _ = jvs_run(h, V2_ARGS, outs=('maskout', 'sdout'))
    h.check('V2 runs and states its rows', vp is not None and m is not None, p.stderr.decode())
    if vp is None or m is None:
        return
    xn, zb  = p1_nodes(vp)
    want, _ = jvs_rule(vp, side['maskout'], side['sdout'], xn, zb, G_CELLS[:, 2], (1, 4, 8, 12),
                       2.0, 5.0, 1.0)
    h.check('V2 the rows the test computes from sdout= and vp.rsf, sigma the larger of 0.05 and '
            'the mean relative spread', tab.shape == want.shape and tab.shape[0] > 0
            and np.allclose(tab, want, rtol=1e-6, atol=0.0), f'{tab}\n{want}')
    at05 = np.isclose(tab[:, 2], 0.05, rtol=1e-6, atol=0.0)
    h.check('V2 rows on both sides of 0.05', tab.size > 0 and at05.any() and
            (tab[~at05, 2] > 0.05).any(), f'{tab[:, 2]}')
    print(f'  V2: {tab.shape[0]} rows, sigma {np.array2string(tab[:, 2], precision=4)}')
    got = {}
    for thr in ('1', '4'):
        vq, sq, tq, q, _, _ = jvs_run(h, V2_ARGS, outs=('maskout', 'sdout', 'full'),
                                      env={'OMP_NUM_THREADS': thr})
        got[thr] = None if vq is None else [vq.tobytes(), tq.tobytes()] + \
            [sq[k].tobytes() for k in ('maskout', 'sdout', 'full')]
    h.check('V2 vp.rsf, jvsout=, maskout=, sdout= and full= the same bytes at 1 and 4 threads',
            got['1'] is not None and got['1'] == got['4'])


def v3_depths(h):
    '''V3: at most 32 depths.'''
    s   = flat(h, 'v3s.rsf', 60.0)
    pk  = h.write('v3p.rsf', p1_rows())
    cf  = h.write('v3c.rsf', G_CELLS)
    for nd in (33, 32):
        o   = h.out()
        jo  = f'v3j{nd}.rsf'
        res = h.run([f'surface={s}', 'dx=1', 'zmax=16', f'jvscells={cf}', f'jvsout={jo}',
                     'jvsdepth=' + ','.join(str(k) for k in range(1, nd + 1)), pk, o])
        err = res.stderr.decode()
        if nd == 33:
            h.check('V3 33 depths refused by their line, one line',
                    res.returncode == 1 and err == 'fbtomo: jvsdepth= is a comma list of 1 to 32 '
                    f'depths below the profile in metres, each above zero and finite {SPEC12}\n', err)
            h.check('V3 33 depths: before the output exists', not h.exists(o) and not h.exists(jo))
        else:
            m = JVSLINE.search(err)
            h.check('V3 32 depths run', res.returncode == 0 and m is not None
                    and m.group(4) == '32', err)


def v4_jointvs(h, v1):
    '''V4: the core's jointvs reads the rows by its smallest call that
    reads a data table, its cells V1's, every row a P refraction.'''
    if not (h.build / 'gbjointvs').exists():
        print('  V4: the build has no gbjointvs, left out')
        return
    st  = h.write('v4st.rsf', np.array([300.0, 400.0, 500.0], 'f4'))
    nr  = v1['tab'].shape[0]
    res = h.run([f'start={st}', f'cells={v1["cells"]}', 'mindisp=0', 'hang=fixed', 'th=2,2',
                 'ndeep=0', 'betas=1', 'niter=1', 'nprobe=0', 'quiet=y', v1['path'], 'v4vs.rsf'],
                tool='jointvs')
    err = res.stderr.decode()
    h.check('V4 jointvs reads the rows and runs', res.returncode == 0, err)
    h.check('V4 every row a P refraction, each cell with a P datum',
            f'data: {nr} rows: p_refraction {nr}; cells with data 3' in err
            and 'with a P datum 3' in err, err)
    print(f'  V4: jointvs returned {res.returncode}: {err.splitlines()[0] if err else ""}')


V5_LINE = (500.0, 1000.0, 0.6, 0.8)   # [m] line_x0, line_y0 and the unit vector


def v5_geometry(h):
    '''V5: a geometry station table with its line, a start rising along
    the line, and cells off the line placed on it.'''
    x0, y0, ux, uy = V5_LINE
    def elev(s):
        return 1.5 * np.sin(2 * np.pi * np.asarray(s) / 80.0)
    sv   = np.arange(-20.0, 60.1, 2.5)
    geo  = np.column_stack([x0 + sv * ux, y0 + sv * uy, elev(sv), sv, np.arange(sv.size),
                            1000 + np.arange(sv.size)])
    sf   = h.write('v5s.rsf', geo, keys={'line_x0': x0, 'line_y0': y0, 'line_ux': ux,
                                         'line_uy': uy})
    pos  = np.array([10.0, 20.0, 30.0])
    off  = 7.0
    cl   = np.column_stack([np.arange(3), np.zeros(3), x0 + pos * ux - off * uy,
                            y0 + pos * uy + off * ux, elev(pos)]).astype('f4')
    nzs  = 25
    st   = h.write('v5st.rsf', np.broadcast_to((700.0 + 5.0 * np.arange(-2.0, 43.0))[:, None],
                                               (45, nzs)).copy(),
                   axes=[(nzs, 1.0, 0.0), (45, 1.0, -2.0)])
    vp, side, tab, p, m, _ = jvs_run(h, ['ncell=1', 'niter=0', f'start={st}', 'frame=ground',
                                         'covmin=0', 'twoway=n', 'jvsdepth=2,4'],
                                     surface=sf, cells=cl)
    err = p.stderr.decode()
    h.check('V5 runs and states its rows', vp is not None and m is not None, err)
    if vp is None or m is None:
        return
    top     = float(h.read(side['path']).header['top_elevation'])
    xn, zb  = p1_nodes(vp, top, lambda x: np.interp(x, sv, elev(sv)))
    cd      = cl.astype('f8')
    at      = (cd[:, 2] - x0) * ux + (cd[:, 3] - y0) * uy
    want, _ = jvs_rule(vp, side['maskout'], None, xn, zb, at, (2.0, 4.0), 2.0, 5.0, 1.0)
    h.check('V5 the cells placed by the line\'s keys, the line says so',
            m.group(7).startswith('(x - line_x0) line_ux + (y - line_y0) line_uy'), err)
    h.check('V5 six rows, those the test computes at the cells\' places along the line',
            tab.shape == (6, 7) and tab.shape == want.shape
            and np.allclose(tab, want, rtol=1e-6, atol=0.0), f'{tab}\n{want}')
    h.check('V5 the values rise along the line with the start, 5 m/s a metre',
            tab.shape == (6, 7) and np.all(np.diff(tab[::2, 1]) > 40.0), f'{tab[:, 1]}')
    print(f'  V5: the cells at {np.array2string(at, precision=6)} m along the line; values '
          f'{np.array2string(tab[:, 1], precision=2)} m/s')


def v6_refused(h):
    '''V6: jvsout='s refusals, one line each, before the output.'''
    s     = flat(h, 'v6s.rsf', 60.0)
    pk    = h.write('v6p.rsf', p1_rows())
    cf    = h.write('v6c.rsf', G_CELLS)
    c4    = h.write('v6c4.rsf', G_CELLS[:, :4].copy())
    alone = "jvscells=, jvsdepth=, jvswin= and jvsx= are jvsout='s rows, and have no use without it"
    need  = "jvsout= needs jvscells=, jointvs' cells, and jvsdepth=, the depths of its rows"
    dep   = ('jvsdepth= is a comma list of 1 to 32 depths below the profile in metres, each above '
             'zero and finite')
    win   = ('jvswin= and jvsx= are above zero and finite, half the window in depth and along the '
             'line, in metres')
    full  = [f'jvscells={cf}', 'jvsout=v6j.rsf']
    for name, extra, why in (
            ('jvscells= without jvsout=', [f'jvscells={cf}'], alone),
            ('jvsdepth= without jvsout=', ['jvsdepth=2'], alone),
            ('jvswin= without jvsout=', ['jvswin=2'], alone),
            ('jvsx= without jvsout=', ['jvsx=5'], alone),
            ('jvsout= without jvscells=', ['jvsout=v6j.rsf', 'jvsdepth=2'], need),
            ('jvsout= without jvsdepth=', [f'jvscells={cf}', 'jvsout=v6j.rsf'], need),
            ('a depth of 0', full + ['jvsdepth=0,2'], dep),
            ('a depth below 0', full + ['jvsdepth=2,-1'], dep),
            ('a depth not a number', full + ['jvsdepth=2,x'], dep),
            ('jvswin=0', full + ['jvsdepth=2', 'jvswin=0'], win),
            ('jvsx= below 0', full + ['jvsdepth=2', 'jvsx=-5'], win),
            ('jvscells= of n1 = 4', [f'jvscells={c4}', 'jvsout=v6j.rsf', 'jvsdepth=2'],
             "jvscells= is jointvs' cells, n1 = 5 (ix, iy, x, y, elevation) by one cell or more")):
        o   = h.out()
        res = h.run([f'surface={s}', 'dx=1', 'zmax=16'] + extra + [pk, o])
        err = res.stderr.decode()
        h.check(f'V6 {name}: refused by its line, one line',
                res.returncode == 1 and err == f'fbtomo: {why} {SPEC12}\n', err)
        h.check(f'V6 {name}: before the output exists', not h.exists(o) and not h.exists('v6j.rsf'))


def main():
    h  = Harness.from_argv('fbtomo')
    t0 = time.perf_counter()
    t1_start(h)
    d_direct(h)
    d6_nested(h)
    d7_gradient_layer(h)
    d8 = d8_joint_first(h)
    if d8 is not None:
        e8_member_start(h, d8)
    c = t2_t7_gradient(h)
    c3 = t3_block(h)
    if c is not None:
        t5_bounds(h, c)
        t8_step_control(h, c)
        t9_six_halvings(h, c)
    t6_reciprocal(h)
    t7_refusals(h)
    b2_flat_row(h)
    b6_vertex_fbtomo(h)
    if c is not None:
        b4_no_move(h, c)
    if c3 is not None:
        w2_fresnel_block(h, c3)
    if c is not None:
        w3_w4_memory(h, c)
        if c3 is not None:
            w5_fresnel_zero(h, c, c3)
        j1_gradient(h, c)
        j2_adjoint(h, c)
    if c3 is not None:
        j3_adjoint_block(h, c3)
    if c is not None:
        e_trust(h, deeper(c, 80.0), 'E1 rays', ['nens=4', 'checker=4', 'eps=1'], TRUST)
        e_trust(h, c, 'E5 adjoint', ['method=adjoint', 'nens=3', 'checker=4'],
                tuple(k for k in TRUST if k not in ('secout', 'wayout')))
        e1_eps0_rays(h, c)
        e5_refusals(h, c)
        d = deeper(c, 80.0)
        sl = small_line(c)
        twoway_mask_recomputes(h, sl)
        twoway_beyond_between(h, sl)
        twoway_off_bytes(h, d)
        twoway_adjoint_refused(h, c)
        mask_notes(h, c)
        chimax_tests(h, d)
    cz = z_axes(h)
    if cz is not None:
        z_start(h, cz)
    d9_offsets(h, z_case(h))
    p1_constant(h)
    p2_paths(h)
    p2b_unfit_start(h)
    p3_threads(h)
    p4_refused(h)
    p5_memory(h)
    p6_reused_table(h)
    n1_three(h)
    n2_refractor(h)
    n3_refused(h)
    c_weights(h)
    c1b_middle(h)
    c4_refused(h)
    c5_solvers(h)
    g1_g2_agree(h)
    g3_other_grid(h)
    g4_refused(h)
    u1_full(h)
    v1 = v1_rows(h)
    v2_sigma(h)
    v3_depths(h)
    if v1 is not None:
        v4_jointvs(h, v1)
    v5_geometry(h)
    v6_refused(h)
    print(f'  the tests took {time.perf_counter() - t0:.1f} s')
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
