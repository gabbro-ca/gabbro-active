# First-arrival tomography from two starts on a refractor with a hidden zone

Updated 2026-12-30 16:10 MST

This example runs `gbfbtime`, `gbdelaytime` and `gbfbtomo` on a short
synthetic line over a refractor with two low-velocity zones. It shows
two things the first example (`vp_tomography`) does not:
- a layered start, `delaytime`'s refractor from the head waves
  (`refractor=` with `v1=`), with the weight the smoothest that fits
  the picks' known noise (`choose=chi`);
- `agree=`: the nodes of that run that a run from another start, the
  tool's default, agrees with.

It is gabbro-active's fbtomo example (draft PR #17) ported to these
tools, with its model, its line, its noise seed and its claims. The
line is synthetic, so the truth is known, and `check.py` holds the
outputs to it (the spec, sect. 13).

## Run it

From this directory, with `gb`, the core's tools and this repository's
tools on `PATH` (the [index](../README.md) says how):

```sh
gb plan --tree      # what would run, and why
gb run              # make every output, about 5 s
python3 check.py    # hold the outputs to the claims below
gb repro            # rerun apart and compare every output bit for bit
```

Every number is in `config.json`, or in the file `FLOW_CONFIG` names.
`check.py` reads them through `flow.py`.

## The line

- **The stations:** 60 receivers 2 m apart on 0 to 118 m, and 15
  sources 8 m apart on 1 to 113 m, every source into every receiver:
  900 picks.
- **The surface:** $e(x) = 100 + 1.5 \sin(2\pi x / 90) + 0.6 \sin(2\pi
  x / 31 + 1)$ m, 3.4 m of relief.
- **The overburden:** $400 + 40 z$ m/s, z the depth below the surface.
- **The refractor:** 2400 m/s, its top $h(x) = 8 + 2 \sin(2\pi x / 80
  + 0.5)$ m below the surface, 6 to 10 m.
- **The seen zone:** 1500 m/s on 54 to 66 m, the refractor's top 6 m,
  which first arrivals see.
- **The hidden zone:** 1200 m/s on 20 to 44 m, 8 to 14 m below the
  refractor's top, wholly beneath faster rock, which they cannot.
- **The picks** are `gbfbtime`'s times through the truth on nodes
  0.25 m apart, a quarter of the inversion's spacing, by fast marching
  (`solver=march`) under the profile (`surface=`), each station on the
  profile itself; plus normal noise of 1 ms from seed 84, each time at
  least 0.1 ms.

## The flow

1. Python actions write the truth on its 0.25 m nodes (air 0 above the
   profile), the line's profile at the truth's columns, and the table
   of every source into every receiver.
2. `gbfbtime` gives the times through the truth, and a python action
   adds the noise. These are the picks.
3. A python action takes the picks at offsets of 30 m or more as
   (xs, xr, the time), and `gbdelaytime` (`v0=2000 v1=600 ddel=8
   dslo=40`) gives the refractor: the delay, its velocity $v_2$ and its
   depth at nodes 8 m apart (`delay.rsf`).
4. `gbfbtomo` inverts the picks three times, each a single run
   (nens=1), all on one grid (`dx=1 ncell=1 zmax=40 sigma=0.001`):
   - from its default start, the direct waves' gradient through the
     top layer and the joint fit below it (`vp-default.rsf`), with
     `full=` for the third run;
   - from the layered start, `refractor=delay.rsf v1=600
     choose=chi` (`vp-layered.rsf`), with `full-layered.rsf` the
     unmasked model for the wave tools;
   - the layered run again with `agree=full-default.rsf maxdiff=0.2`
     (`vp-agreed.rsf`, `mask-agreed.rsf`).

   Each run's `maskout=` keeps the ground nodes with 1 m of ray or more
   (`covmin=1`) that rays cross both ways (`twoway=y`); with one run
   there is no spread. agree= changes the mask alone, so
   `vp-agreed.rsf` is `vp-layered.rsf`, and its mask is the layered
   run's less the nodes where the two starts differ by more than 20
   percent of their mean.

## What check.py asserts

L1 to L10 are PR #17's E1 to E10, with their values, held over the
nodes each run's mask keeps (not NaN in its `maskout=`). L1 to L7 are
the layered run's, L8 and L9 the default run's, L10 the agreed nodes'.
Measured with seed 84:

| claim | tolerance | measured |
|---|---|---|
| L1 the median error of Vp | at most 10 % | 7.7 % over 1242 nodes |
| L2 the overburden more than 2 m above the refractor | at most 8 % | 3.3 % over 661 |
| L3 the refractor 1 to 4 m below its top, off the seen zone by 4 m | within 10 % of 2400 m/s | 2215 m/s over 165 |
| L4 the seen zone | at least 15 % below L3's | 1399 m/s over 72, 37 % below |
| L5 the hidden zone kept | at most 10 % | 0.0 % of 144 |
| L6 the rms residual | at most 1.5 ms | 1.018 ms |
| L7 the overburden kept between the outermost sources | at least half | 91 % of 729 |
| L8 the default run's overburden | at most 8 % | 5.9 % over 661 |
| L9 the default run's rms residual | at most 1.5 ms | 1.214 ms |
| L10 the agreed nodes: a strict subset of the layered run's, none in the hidden zone | at most 8 % | 1056 of 1242, 6.8 %, none |

`check.py` prints every value and exits 1 when a claim fails. Its note
lines are measured and not claimed: the refractor read from each start,
delaytime's own, and what the two starts agree on.

## The layered run

The tool's tests take `refractor=` at niter=0 only; this run is its
first inversion.
- **delaytime's refractor** from the 506 head picks: 16 nodes 8 m
  apart from 0 to 120 m, its slowness on 4 nodes 40 m apart, rms
  residual 1.10 ms. Its $v_2$ falls steadily from 2639 m/s at 0 m to
  1984 at 120 m (median 2263), where the truth is 2400 off the seen
  zone. Its depth is 6.62 to 10.22 m, for the truth's 6 to 10.
- **The start**, 600 m/s above that depth and $v_2$ at it and below,
  has chi2 per pick 13.66, against 21.82 for the default start.
- **The weight:** `choose=chi` runs a ladder of 8 weights from 100 to
  1, chi2 per pick 8.044 to 0.909, and takes rung 4, $\lambda$ =
  13.895, the smoothest at chi2 1 or less (0.986). Rung 3, at
  $\lambda$ = 26.8, ends at 1.241.
- **The run** goes from chi2 13.66 to 1.037 in 4 updates, the fifth
  raising it still after six halvings, rms 1.018 ms. The default run
  goes from 21.82 to 1.473 in its 10 updates, rms 1.214 ms.
- Its mask keeps 1242 of the 5301 ground nodes (3917 below 1 m of ray,
  4048 not crossed both ways), the default run's 1555.

## What it shows

| quantity | layered start | default start | true |
|---|---|---|---|
| refractor velocity (L3's nodes), m/s | 2215 | 1904 | 2400 |
| the seen zone, m/s | 1399 | 1483 | 1500 |
| the hidden zone kept | 0 % | 0 % | none should be |
| the hidden zone unmasked, m/s | 2114 | 2281 | 1200 |
| rms residual, ms | 1.018 | 1.214 | 1 (the noise) |

- Where the two starts agree (`mask-agreed.rsf`), the median error is
  6.8 percent and the 90th percentile 41 percent.
- They agree on 98 of the 309 nodes of L3's region, 1 to 4 m under
  the refractor's top.
- The velocity just under the refractor depends on the start: 2215
  m/s from the layered start and 1904 from the default. Quote it with
  the refractor method that gave it.

## The limits, remeasured

PR #17's README stated four limits; here they are measured on this
line.
- **The claims hold at seed 84, not at every seed.** The layered run
  depends on `v1=` and on which offsets are called head waves, as PR
  #17's README says (not measured here). Across
  the noise seeds 1 to 4 and 84 it reads the refractor at 1972 to 2244
  m/s, 6 to 18 percent low (PR #17: 4 to 11 percent high). At seeds 1
  to 4:

  | seed | L1 | L3, m/s | L10 | the default start's refractor, m/s | its hidden zone kept |
  |---|---|---|---|---|---|
  | 84 | 7.7 % | 2215 | 6.8 % | 1904 | 0.0 % |
  | 1 | 11.0 %, fails | 2020, fails | 9.9 %, fails | 1890 | 0.0 % |
  | 2 | 10.5 %, fails | 1972, fails | 10.3 %, fails | 1930 | 0.0 % |
  | 3 | 8.2 % | 2244 | 8.0 % | 1784 | 0.0 % |
  | 4 | 8.9 % | 2041, fails | 8.8 %, fails | 1815 | 38.2 % |

  L2 and L4 to L9 hold at every seed: L2 3.3 to 3.4 percent, L4 29 to
  37 percent below L3's, L5 0 percent, L6 0.979 to 1.018 ms, L7 91 to
  93 percent, L8 5.7 to 6.9 percent, L9 1.014 to 1.214 ms. L10 fails
  at seeds 1, 2 and 4 on its median alone: its nodes are a strict
  subset of the layered run's at every seed, none in the hidden zone.
- **The mask passes nodes that are off by 30 percent or more**, mostly
  at the refractor's top, and agree= removes few of them. With one run
  the mask is the coverage and the rule of both ways; no spread. It
  keeps 246 of the layered run's 1242 nodes off by 30 percent or more,
  226 of them within 2 m of the refractor's top, the step from about
  720 to 2400 m/s that a smooth model does not follow. The two starts
  are off alike there, so agree= removes 43 of the 246. (PR #17's
  spread mask passed such cells too, and its agree= removed many.)
- **With an ensemble, rule by rule.** Measured once and not claimed:
  `check.py` does not hold it.
  - The run: seed 84, nens=7 in all three runs, with the tool's
    default members (pert=0.1, eps=0, lx and lz of 4 and 2 coarse
    cells, so 4 m and 2 m at ncell=1), and sdout=, covout= and wayout=
    written.
  - The coverage and both-ways rules are member 0's, the same run as
    with nens=1. The mask without the spread is computed from covout=
    (1 m of ray or more) and wayout= (crossed both ways, each node its
    own coarse node at ncell=1). With sdout= over vp.rsf at most
    sdmax=0.05 added, it gives maskout= node for node.
  - L3's region, the 309 nodes 1 to 4 m under the refractor's top:
    - the coverage and both-ways rules keep 165 of them, as with
      nens=1;
    - the spread rule removes 149 of those 165, their spread over the
      mean 5.25 to 28.9 percent (median 12.6), and the 16 it keeps, at
      1.4 to 4.9 percent, read a median of 1433 m/s;
    - of the 144 nodes the coverage rules leave out, 84 are above
      sdmax too.
  - The layered run's 152 kept nodes within 2 m of the top that are
    off by 30 percent or more are all below sdmax: their spread over
    the mean is 0.9 to 4.9 percent (median 3.4).
  - agree= left out 3 nodes the other rules kept, of its 165
    disagreeing nodes, all 3 among those 152, and none of L3's
    region. So L10 holds with nens=7 (846 of 849 nodes, 6.1 percent),
    where L3 fails (1433 m/s on 16 nodes).

  The other 149 of the 152 nodes are a smooth model's bias at a sharp
  contrast, and they pass the spread rule and agree= alike. That bias
  is a question of resolution, which a checkerboard measures
  (`checker=`) and this example does not run;
  [vp_tomography](../vp_tomography/README.md) runs one.
- **The 1500 m/s zone** reads 1399 m/s from the layered start and 1483
  from the default (PR #17: about 1900). The sign of the anomaly and
  its contrast to L3's refractor are right, 37 percent below for the
  truth's 37.5; its value is 7 percent low.
- **A zone beneath faster rock is not recovered** from first arrivals.
  Unmasked, the layered run holds the hidden zone at 2114 m/s and the
  default run at 2281, for 1200. Neither mask keeps any of it at seed
  84; at seed 4 the default start's keeps 38.2 percent, wrongly.

## Against PR #17's example

The model, the line, the noise seed, `delaytime`'s parameters, `v1=`,
the head waves' offset, `maxdiff=` and the claims are PR #17's. What
differs:
- **The picks:** PR #17's fbtomo predicted the truth's times by
  shortest paths (star=10) on 0.25 m cells under its `topo=`. Here
  they are `gbfbtime`'s march on 0.25 m nodes under `surface=`, so the
  times differ; the noise is the same draws, pick by pick.
- **The grid:** PR #17 inverted on 1 m cells from the first station,
  each cell an unknown. Here `gbfbtomo`'s 1 m nodes run from 2 m before
  the first station, each node an unknown (`ncell=1`), to 40 m below
  the lowest surface.
- **"Supported"** was a cell crossed by 3 rays or more whose spread
  over PR #17's built-in ensemble of seven runs was 10 percent or
  less. Here it is a node the run's `maskout=` keeps.
- **The default start** was a gradient fitted to every pick; here it is
  `gbfbtomo`'s own (`direct=y`).
- **The weight:** the layered and the agreed runs take `choose=chi`,
  as PR #17's did; the default run takes the tool's schedule,
  $\lambda$ from 100 to 3, where PR #17's gradient run took its
  default, the L-curve's corner.
- **agree=** blanked PR #17's primary output; here `vp.rsf` is
  unchanged and the mask leaves the nodes out, and the grid is checked
  before the inversion.
- **The outputs:** PR #17's `pred=` is `resout=` (computed less
  observed), its `lcurve=` is `lcurveout=`; its `cover=` and `spread=`
  are not written here.

**Against PR #17's fbtomo on these picks,** by one scorer over each
run's own grid: errors at the points each mask keeps, the hidden
zone's share kept, the kept points off by 30 percent or more, the
overburden's bias between the outermost sources (in parentheses, over
the kept points), the rms residual, wall time and peak at 4 threads
(PR #17's fbtomo has no threads). The `gbfbtomo` rows are this run's;
PR #17's are as measured earlier on 2026-12-30.

| tool | run | kept of ground | median | p90 | hidden zone | off by 30 % or more, kept | top layer bias, all (kept) | rms, ms | wall, s | peak, MiB |
|---|---|---|---|---|---|---|---|---|---|---|
| march, nens=1 (the config) | default start | 1555 of 5301 (29.3 %) | 13.6 % | 47.7 % | 0.0 % of 144 | 417 | +14.4 % (+13.6) | 1.214 | 0.32 | 11 |
| march, nens=1 (the config) | layered start | 1242 of 5301 (23.4 %) | 7.7 % | 42.1 % | 0.0 % of 144 | 246 | +11.5 % (+10.7) | 1.018 | 1.79 | 19 |
| march, nens=1 (the config) | agreed (layered, agree=) | 1056 of 5301 (19.9 %) | 6.8 % | 41.4 % | 0.0 % of 144 | 203 | as layered (+9.8) | as layered | 1.78 | 14 |
| paths, nens=1 | default start | 1486 of 5301 (28.0 %) | 13.4 % | 44.3 % | 0.0 % of 144 | 349 | +15.8 % (+14.6) | 1.111 | 1.51 | 16 |
| paths, nens=1 | layered start | 1346 of 5301 (25.4 %) | 9.9 % | 42.3 % | 0.0 % of 144 | 300 | +13.8 % (+12.6) | 1.000 | 21.18 | 22 |
| paths, nens=1 | agreed (layered, agree=) | 1272 of 5301 (24.0 %) | 9.7 % | 42.2 % | 0.0 % of 144 | 288 | as layered (+12.3) | as layered | 21.15 | 22 |
| march, nens=7 | default start | 366 of 5301 (6.9 %) | 6.8 % | 31.4 % | 0.0 % of 144 | 39 | +14.9 % (+6.3) | 1.214 | 2.22 | 17 |
| march, nens=7 | layered start | 849 of 5301 (16.0 %) | 6.1 % | 39.9 % | 0.0 % of 144 | 152 | +13.1 % (+10.3) | 1.018 | 3.47 | 22 |
| march, nens=7 | agreed (layered, agree=) | 846 of 5301 (16.0 %) | 6.1 % | 39.5 % | 0.0 % of 144 | 149 | as layered (+10.2) | as layered | 3.47 | 21 |
| PR #17 | gradient start | 1939 of 4968 (39.0 %) | 13.4 % | 46.6 % | 52.1 % of 144 | 481 | +16.7 % (+16.0) | 0.975 | 6.03 | 13 |
| PR #17 | layered start | 993 of 4968 (20.0 %) | 4.8 % | 24.5 % | 0.0 % of 144 | 83 | +2.8 % (+4.3) | 0.973 | 5.20 | 12 |
| PR #17 | agreed (layered, agree=) | 643 of 4968 (12.9 %) | 3.1 % | 16.5 % | 0.0 % of 144 | 12 | as layered (+3.7) | as layered | 5.11 | 12 |

- **"Kept of ground" is over different grids:** `gbfbtomo`'s 123 by 45
  nodes of 1 m from x = -2 m, PR #17's 118 by 43 cells of 1 m from x =
  0 to its default 43 m.
- **The picks were made by the march** (`gbfbtime` on 0.25 m nodes),
  so `solver=march` inverts with the forward that made the data, and
  the paths and PR #17's fbtomo do not.
- **PR #17's rows are not rerun:** its fbtomo and these picks are the
  same as when they were measured.
- PR #17's layered run is the most accurate where it keeps, but reads
  the refractor at 2664 m/s (its L3 fails, 11 percent high), and its
  gradient run keeps 52.1 percent of the hidden zone.

## The choices, and why

| choice | value | why |
|---|---|---|
| dx, ncell | 1 m, 1 | PR #17's 1 m cells, each an unknown |
| zmax | 40 m | PR #17's default depth, the longest offset over 3 and the relief, is 42.4 m below the highest surface, 39 m below the lowest |
| sigma | 1 ms | the picks' noise, as in PR #17 |
| niter, lam0, lamfac, lammin | the tool's defaults | |
| the forward of the picks | `solver=march`, 0.25 m nodes | four times finer than the inversion's, so the test is not an inverse crime of grids |
| `delaytime` | `v0=2000 v1=600 ddel=8 dslo=40`, the rest its defaults | PR #17's |
| the head waves | offsets of 30 m or more | PR #17's, beyond the crossover (13.2 m in the default start's two-line fit of the picks) |
| `refractor=`, `v1=`, `choose=` | `delay.rsf`, 600 m/s, chi | PR #17's |
| `agree=`, `maxdiff=` | the default run's `full=`, 0.2 | PR #17's |
| nens | 1 for every run | agree= between two starts needs no ensemble; `vp_tomography` shows the ensemble |

## Cost

`gb run` takes 4.8 s at a peak of 61 MiB resident (5.3 to 6.0 s at
the seeds 1 to 4, and 10.4 s with nens=7), with
`SLURM_CPUS_ON_NODE=4` and `OMP_NUM_THREADS=4` as the gate runs it. In
the gate, the run takes 4.9 s and `gb repro` 4.9 s,
against the gate's limit of 300 s a step.
