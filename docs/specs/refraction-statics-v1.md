# Refraction statics, v1

Updated 2026-12-19 16:57 MST

The steps of a 2-D land line from first breaks to statics applied
(the core's issue #520 and ADR 0080). The core picks the first
breaks (`fbpick`), fills the geometry (`geometry`) and applies a
shift per trace (`timeshift`); this sibling holds the steps between
them. Each section is a tool's specification: its rule, its reference
case and its tolerance, written before its code.

## 1. The pick table

Every tool here that reads first breaks reads one table: a row per
pick, n1 = 4 (the source's position along the line `xs`, the
receiver's `xr`, the distance between them, the time) or n1 = 3 (the
distance taken as |xr - xs|), metres and seconds, float or double.
It is the input `delaytime` has always read, so a table made once
serves the delay-time model, the direct wave's velocity and the
plus-minus check alike. Positions are along the line, not map
coordinates: `geometry` gives each station's `s`, and a flow that
stacks shots before picking gives each stack's mean source position.

## 2. picktable: first breaks joined to the geometry

`fbpick` writes a time per trace (row 1 of n1 = 3; zero where no
pick is kept), with no positions. `picktable` joins those times to
the positions and keeps the picks a later step needs:

- `xs=`, one value per gather (the indices beyond axis 2) or one per
  trace; `xr=`, one per trace or one per trace of a gather (a fixed
  spread, the same in every gather); `dist=`, one per trace, or
  |xr - xs| when it is not given.
- A trace is kept when its time is finite and above zero, its
  positions and distance are finite, and dmin= <= distance <= dmax=
  (dmax= unbounded unless given): the direct wave at near offsets, or
  the head wave beyond the crossover.
- The output is the pick table of sect. 1, n1 = 4, a row per kept
  pick in the input's trace order, `picktable_columns="xs,xr,dist,time"`,
  double when the picks are double and float otherwise. One line on
  stderr counts the traces, the picks kept, those with no pick and
  those outside the distances.
- No pick kept is refused (none=refuse, the default), or written as a
  table of no rows (none=empty), as the core's `stalta` and
  `pickphase` do, so a flow over many gathers does not stop at an
  empty one.
- Refused before anything is written: a size of `xs=`, `xr=` or
  `dist=` that fits no reading above, naming the sizes each could
  take; dmax= below dmin=; a type other than float or double.

**Reference case and tolerance.** Random picks with a share of zero
times, positions given each way (per gather and per trace for xs=,
per trace and per spread for xr=, dist= given and not), against a
numpy statement of the same selection: the same rows in the same
order, exact for double and to float's rounding of the inputs for
float. A table of no rows under none=empty, and each refusal by its
line, before the output exists.

## 3. directvel: the direct wave's velocity

The velocity of the weathered layer, V1, from the direct wave at near
offsets: a pick table (sect. 1) of the picks inside the crossover
distance, which `picktable` makes with dmax=.

- The picks are grouped by source, the picks of one source being
  those of one value of xs, and each source with nmin= picks or more
  is fitted with t = t0 + d / V1, d the distance: by least squares
  niter= times, each pass reweighting the picks by Huber's weights of
  width huber= seconds (1 within it, sqrt(huber / |r|) beyond), as
  `delaytime` reweights, so a stray pick does not pull the line
  (Huber, 1964). t0 takes the source's delay and any bias of the
  picks; V1 is the slope's inverse.
- Along the line, V1 of the sources in the order of xs is the median
  of the nmed= about each (nmed= odd, 1 for none), the window
  shrinking evenly at the ends so it stays centred, so one source of
  few or stray picks does not set V1 under its neighbours.
- A pick with no time or no distance above zero is left out, as
  `delaytime` leaves it out; a source with fewer than nmin= picks,
  all its picks at one distance, or a slope not above zero is left
  out. Each is counted.
- The output is a row per source in the order of xs, n1 = 5 (xs, V1
  after the median [m/s], t0 [s], the picks, their rms residual [s]),
  `directvel_columns="xs,v1,t0,n,rms"`, double for a double table
  and float otherwise; one line on stderr gives the sources, those
  left out and V1's range. The statics (sect. 5) take V1 along the
  line from it.
- Refused: a table of n1 other than 4 or 3, niter= below 1, huber= not
  above zero, nmed= not odd and positive, nmin= below 2, and no source
  fitted.

**Reference case and tolerance.** Sources along a line with V1
varying from 500 to 900 m/s and t0 of a few milliseconds, picks with
1 ms of noise and a tenth of them stray by 30 to 80 ms: the fit
against a numpy statement of the same reweighted least squares to
1e-9 relative; V1 within 3 percent at every source of the unweighted
fit to its picks before any was made stray, where the unweighted fit
of the stray picks misses by ten times more (Huber's weights bound a
stray pick's pull without removing it: what is left is about the
stray share times huber=); the running median against numpy exactly;
and the sources left out and each refusal by its line.

## 4. plusminus: the plus-minus check of the delay times

An estimate of the delay times and the refractor's velocity that owes
nothing to `delaytime`'s least squares, where reciprocal shots exist
(Hagedoorn, 1959), so the model can be checked against it. The input
is a pick table (sect. 1) of head-wave picks only, beyond the
crossover, as `picktable` makes it with dmin=.

- Positions closer than tol= metres are one position: the sources by
  xs, the receivers by xr, and a receiver at a source's position.
- The reciprocal time of sources A and B is A's pick at a receiver at
  B, or B's at a receiver at A, or the mean of the two.
- For every pair A < B with a reciprocal time T_AB, and every receiver
  G between them with a pick from each, the plus time is t_AG + t_BG
  - T_AB, which is twice the delay time at G, and the minus time
  t_AG - t_BG rises along the line at twice the refractor's slowness:
  on picks t = D(xs) + D(xr) plus the integral of the slowness from
  xs to xr, both hold exactly, the integrals cancelling.
- The delay at G is the median over the pairs of half the plus time.
  V2 at G is the median over the pairs of 2 / the slope of the minus
  time by least squares over the nwin= receivers of the pair about G
  (odd, the window shrinking evenly at the pair's ends), zero where
  no pair has three receivers about G.
- The output is a row per receiver position with a pair, in the order
  of x, n1 = 4 (x, the delay [s], V2 [m/s], the pairs),
  `plusminus_columns="x,delay,v2,n"`, double for a double table and
  float otherwise. With model= (`delaytime`'s output), one line on
  stderr gives the rms and the largest difference of the delays, the
  model's taken at each x as `delaytime` interpolates them (linear
  between its nodes, held at its ends), and the rms difference of V2
  in percent.
- Refused: a table of n1 other than 4 or 3, tol= below zero, nwin=
  not odd and 3 or more, a model= that is not n1 = 3, and no pair
  with a reciprocal time, which names how many sources there were.

**Reference case and tolerance.** Picks made by the delay-time
equation over a line of sources at stations, with the delay and the
refractor's velocity varying along it: the delays at every receiver
exactly (to 1e-9 s) and V2 to 1e-9 relative where the slowness is
linear over the window (a quadratic minus time leaves a centred
window's slope at its middle); with noise, stray picks, shuffled rows
and positions jittered within tol=, the tool against a numpy
statement of the same pairing and medians, the positions and counts
exactly, the delays to 1e-12 s and V2 to 1e-12 relative; the model=
line against numpy; each refusal by its line.

## 5. statics: source and receiver statics to a datum

The shift that takes each trace from its source and receiver at the
surface to a datum, through the near-surface model, as one value per
trace in the order of the header table, which `timeshift` reads
(Lawton, 1989; Cox, 1999).

- **The stations.** Each trace's source and receiver are read from a
  header table, the input by position (a row per key named key<k>, a
  column per trace, as `geometry` fills it, and as `headermath` reads
  it): sx, sy, gx, gy under the SEG-Y
  scalar scalco, selev and gelev under scalel (a negative scalar
  divides, a positive multiplies, 0 is none). Their positions along
  the line are s = (x - line_x0) line_ux + (y - line_y0) line_uy,
  the line keys read from line= (`geometry`'s table of stations
  carries them), the frame `delaytime`'s model and the picks are in.
  A source below the surface (a sdepth row not zero) is refused, its
  static not being one of these.
- **The near surface.** At each station, the delay D and the
  refractor's velocity V2 from `delaytime`'s model (model=, linear
  between its nodes and held at its ends, as `delaytime`
  interpolates), and V1 from v1= (a number, m/s) or from direct=,
  `directvel`'s table, interpolated in xs the same way. The weathered
  layer's thickness is h = D V1 V2 / sqrt(V2^2 - V1^2), and 0 where V2
  is not above V1, which is counted on stderr.
- **The static** of a station at elevation E to the datum Ed, with
  the replacement velocity Vr, is T = -(h / V1 + (E - h - Ed) / Vr):
  the time down through the weathered layer and on to the datum taken
  off. vr= is Vr in m/s; not given, it is V2 at the station. The
  datum is flat at datum= metres, or floating: the receivers'
  elevations averaged over fdatum= metres along the line (a running
  mean of the receivers within fdatum=/2 of each), interpolated in s
  for the sources. One of the two is given.
- **The output** is the source's static plus the receiver's for every
  trace, seconds, n1 = the traces, in the header table's order: a
  shift timeshift applies as it stands (a negative static moves the
  trace earlier). partout= writes the two parts, n1 = 2 (source,
  receiver) per trace. Double for a double model and float otherwise.
  One line on stderr gives the traces, the stations' range of
  statics and how many had no thickness.
- **Refused** before anything is written: line= or model= not given,
  a header table that lacks a row it needs (named), line= without the
  line keys, model= not
  n1 = 3, both or neither of v1= and direct=, both or neither of
  datum= and fdatum=, a velocity not above zero, and a source below the
  surface.

**Reference case and tolerance.** A line at an angle to the map's
axes, stations with elevations under scalel=-100 and coordinates
under scalco=-10, a model with the delay and V2 varying along it, V1
by number and by a table: every trace's static, and its two parts,
against the formula in numpy to 1e-9 s for a double model, with the
datum flat and floating and Vr given and not; V2 not above V1 giving
no thickness and counted; each refusal by its line.
