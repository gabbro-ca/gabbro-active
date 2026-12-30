# First-arrival Vp tomography on a synthetic land line

Updated 2026-12-30 16:43 MST

This example runs `gbfbtime` and `gbfbtomo` on a synthetic land line
through a complex near surface. It shows where the tomography is right
and where the tools say it cannot be.
- A single unmasked inversion looks plausible everywhere, also where it
  is wrong.
- The ensemble, the checkerboard, the coverage and the mask they make
  show which parts the picks constrain.
- Three of the method's limits are stated as limits:
  - a slow layer under a fast one, which first arrivals cannot see;
  - a sharp step, which a smooth tomography smears over about a cell
    without the mask flagging it;
  - a thin, sharp, slow top layer, which a smooth model holds too fast
    while the picks fit and the members agree, so that neither the
    spread nor the mask shows it.

The line is synthetic, so the truth is known, and `check.py` holds the
outputs to it. With `config_paths.json`, the ci line and two runs
more, `gbfbtomo` also inverts the picks by shortest paths
(`solver=paths`) beside its fast marching, and the two solvers are
compared below.

## Run it

From this directory, with `gb`, the core's tools and this repository's
tools on `PATH` (the [index](../README.md) says how):

```sh
gb plan --tree                                      # what would run, and why
gb run --jobs 2                                     # the ci line, about 45 s
python3 check.py                                    # hold the outputs to the claims below
gb repro                                            # rerun apart and compare every output bit for bit
FLOW_CONFIG=config_paths.json gb run --jobs 2       # the ci line and the paths' runs, about 170 s
FLOW_CONFIG=config_paths.json python3 check.py
FLOW_CONFIG=config_full.json gb run --jobs 1        # the full line, about 98 minutes
FLOW_CONFIG=config_full.json python3 check.py
```

- Every number is in `config.json` (the ci line, which the gate runs)
  or in the file `FLOW_CONFIG` names (`config_paths.json`, the ci line
  and the shortest paths' runs, and `config_full.json`, the full line,
  both run by hand). `check.py` reads them through `flow.py`.
- The configs write the same file names, so a run of one replaces
  another's outputs.
- `config_full.json` lists the claims it reports without asserting
  (`check.report_only`), each with its reason. `config.json` lists none,
  so the gate asserts every claim of the march's runs.
- `config_paths.json` is `config.json` with the shortest paths' runs
  (`invert.paths`): at ci their ensemble and single run take 100.4 and
  24.6 s against the march's 18.5 and 3.1 s (Cost, below), which the
  gate's run, under ci's limit of 300 s a step, leaves out; the full
  line is not run by them. With it `check.py` prints their claims
  beside the march's, always reported and never asserted.

## The line

| | ci (`config.json`) | full (`config_full.json`) |
|---|---|---|
| receivers | 61, every 10 m on 0 to 600 m | 401, every 5 m on 0 to 2000 m |
| shots | 25, every 20 m on 60 to 540 m | 161, every 10 m on 200 to 1800 m |
| picks | 1500 | 64400 |
| relief | a hill and a valley of 10 m | a hill and a valley of 25 m |
| inversion grid | 245 by 109 nodes at 2.5 m, to 250 m below the lowest surface | 805 by 141 nodes at 2.5 m, to 300 m below |
| inversion cells | 4 nodes, 10 m | 4 nodes, 10 m |
| picks' grid | 4 times finer, 0.625 m | 4 times finer, 0.625 m |

- **The weathered layer:** 500 m/s at the surface to 900 m/s at its
  base, 5 to 20 m thick.
  - On the footwall it thins from 20 m at the line's start to 5 m at the
    fault.
  - On the hanging wall it is 20 m at the fault and thins to 12.5 m at
    the end.
- **The refractor:** 2000 m/s at the weathered base, with a gradient
  below (4 1/s at ci, 2 1/s at full size). A fault through the surface
  (x = 320 m at ci, 1080 m at full size) dips 70 degrees toward the end
  of the line and offsets it by 15 m.
- **A buried fast block** of 3000 m/s on the hanging wall.
- **The hidden layer:** 10 m of 1200 m/s under a layer of 2500 m/s. That
  layer is 60 m below elevation zero at ci and 130 m at full size, 15 m
  deeper on the hanging wall. Under the hidden layer is a deep unit of
  3200 m/s, the refractor the rays dive to through it.
- **The stations:**
  - There are no shots beyond the receivers' ends: the shots stop a
    tenth of the line short of each end.
  - Each station lies on the profile at its own elevation, in the truth
    as in the inversion. `gbfbtime surface=` and `gbfbtomo` read its
    time there: where the profile lies above its column's first ground
    node, by up to a node, the band between them is ground (the spec,
    sect. 9).
  - So the picks carry no static the grid cannot place. On the ci line
    the truth's own times on the 2.5 m inversion grid are +0.160 ms a
    pick against those on the 0.625 m grid the picks came through (rms
    1.013 ms; -0.66 to +1.41 ms by receiver), the 2.5 m march's own
    error. The same stations moved down to the 2.5 m grid's staircase,
    up to dx below the profile, as `gbfbtomo` placed such stations
    before, came out 3.17 ms early a pick (1.46 to 5.17 ms by receiver;
    the spec, sect. 9).
  - **The band's near offsets are early, a limitation measured and not
    fixed** (the spec, sect. 9). Where a station lies more than half a
    node above its column's first ground node, the 2.5 m grid's times
    at offsets of 5 to 15 m are about a sigma early against the 0.625
    m grid's. At offsets up to 10 m such picks are 430 of the full
    line's 64400 (0.67 percent), at a median of -0.82 ms and 0.8
    percent of the summed squared error, and 39 of the ci line's 1500
    (-1.13 ms, 4.8 percent). From 20 m on the median is -0.27 to +0.74
    ms where either station is that far into the band and -0.08 to
    +0.79 ms where neither is.
- **The picks** are `gbfbtime`'s times through the truth on a grid four
  times finer than the inversion's, plus normal noise of 1 ms from a
  fixed seed. The finer grid keeps the test from being an inverse crime
  of grids.

## The flow

1. Python actions write the truth on the fine grid and on the inversion
   grid, the line's profile, and the table of every shot into every
   receiver, each station at the profile's elevation.
2. `gbfbtime surface=` gives the times through the fine truth, and a
   python action adds the noise. These are the picks.
3. `gbfbtime surface= covout=` traces the picks' rays through the truth
   on the inversion grid. They define "below the deepest ray" for
   `check.py`, apart from the mask the inversion makes of its own model.
4. `gbfbtomo` inverts the picks three ways:
   - `method=rays` with the ensemble (`nens=`), the checkerboard
     (`checker=`) and, at ci, Fresnel volumes (`fresnel=120`);
   - `method=adjoint` with its own ensemble;
   - `method=rays` once, with member 0's options and no trust measures:
     the single unmasked run, as a tomogram is usually shown.

   On the ci line it inverts them twice more by shortest paths
   (`solver=paths`, `star=5`), with thin rays, since `solver=paths`
   refuses `fresnel=`: the rays' ensemble, with its members and mask
   rules but no checkerboard, which stays the march's, and the single
   run.

   Each takes the tool's defaults for the start, the direct waves'
   gradient through the top layer and the joint fit below it
   (`direct=y`), and for the members kept in the mean and the spread
   (`chimax=5`). The rays' mask also leaves out the nodes their
   rays do not cross both ways (`twoway=y`).
5. Python actions draw the figures, one at a time (see the choices).

## The figures

- `fig-truth.png`: the truth. The 10 m layer of 1200 m/s under the
  2500 m/s layer is the hidden layer. **First arrivals cannot see a slow
  layer under a fast one.** It needs other data, such as Vs from
  surface waves or full-waveform inversion.
- `fig-single.png`: the single unmasked inversion by rays, with the
  truth's interfaces in black. It looks plausible everywhere.
- `fig-means.png`: each method's ensemble mean with its mask, the masked
  nodes grey. **A smooth tomography smears a sharp step (here 900 to
  2000 m/s at the weathered base) over about one coarse cell (10 m), and
  the mask does not flag that. The mask's claims hold at the
  checkerboard's scale (20 m squares), not below it.** With few members
  (4 at ci) the spread rule flags single nodes at random, the speckle
  in the grey.
- `fig-spread.png`: each method's members' standard deviation over its
  mean, in percent.
- `fig-checker.png`: the rays' checkerboard recovery.
- `fig-coverage.png`: each method's coverage through its own final model
  (metres of ray for the rays, the summed sensitivity for the adjoint),
  and the rays' coverage through the truth.
- `fig-residuals.png`: three panels for the rays' member 0 and the other
  runs:
  - member 0's residuals by shot and receiver;
  - every run's residuals over sigma;
  - every run's chi2 per pick by update.

  On the full line, the map's diagonal (the near offsets) is early: the
  near-surface finding below. The row and the column at 1080 m are the
  station on the fault's trace.

## What check.py asserts

Each tolerance is a named constant at the top of `check.py`, set from
the ci run's measured value with a margin. "Off the bands" leaves out
the nodes within one coarse cell of the hidden layer and of the
weathered layer's base. Those two limits are asserted on their own.

- The fault's zone is its plane above the deepest ray through the
  truth; below that ray the plane is the zone below's. `check.py`
  prints the whole plane's fraction beside it.
- The `kept` claims read each ensemble's line on `gbfbtomo`'s stderr:
  at least half the members are used, those at or below `chimax=5`.
  `check.py` prints each member left out with its chi2.
- Claims reported and not asserted print as such, with their reason
  from `config_full.json`; they hold at ci, where the gate asserts
  every claim.

| claim (key) | tolerance | ci, measured | full, measured |
|---|---|---|---|
| the rays' masked mean against the truth where unmasked, off the bands (`mean`) | 12 % rms | 6.59 % over 303 nodes | 4.46 % over 4776 nodes |
| the fault's plane below the weathered layer and above the deepest ray masked (`zone-fault`) | at least 80 % | 95.8 % of 285 (the whole plane 98.5 % of 792) | 86.4 % of 537 (the whole plane 92.7 % of 995) |
| the line beyond the outermost shots masked (`zone-ends`) | at least 80 % | 100.0 % of 5434 | 100.0 % of 21402 |
| the ground below the deepest ray through the truth masked (`zone-below`) | at least 80 % | 100.0 % of 17167 | 99.4 % of 51345 |
| the hidden layer faster than the truth in the rays' mean, masked or not (`hidden-rays`) | every node | 971 nodes, 2 unmasked, 1.77 times at the slowest | 3211 nodes, 85 unmasked, 1.99 times |
| the same in the adjoint's mean (`hidden-adjoint`) | every node | 54 unmasked, 1.86 times | 889 unmasked, 1.95 times |
| the weathered base's smear against the coarse cells' floor (`smear`) | at most 1.25 times | 23.09 % against 23.82 %, 0.97 times | 21.70 % against 21.93 %, 0.99 times |
| the checkerboard's median recovery over the shallow covered zone (`checker`) | above 0.6 | 0.634 over 1736 nodes | 0.620 over 5767 nodes |
| the rays' and the adjoint's means where both are unmasked (`pair`) | 8 % rms | 4.63 % over 1430 nodes | 4.92 % over 7091 nodes |
| the single run's error where masked over `mean`'s (`single`) | at least 2 times | 32.31 %, 4.91 times | 8.03 %, 1.80 times, **reported, not asserted**: below 50 m, where 77415 of the 84033 masked nodes lie, the single unmasked run is 7.11 percent off (1.59 times `mean`'s 4.46): the nodes the mask leaves out there are unconstrained but, from this start, not far wrong, so the ratio cannot show what the mask is for; in the top 50 m it is 15.08 percent, 3.38 times |
| the rays ensemble's members kept (`kept-rays`) | at least half, each at chi2 per pick 5 or less | 4 of 4, 1.382 to 2.838 | 19 of 20, 1.389 to at most chimax=5; member 10 left out at 12.48 |
| the adjoint ensemble's members kept (`kept-adjoint`) | the same | 4 of 4, 1.884 to 2.868 | 8 of 8, 1.533 to 2.564 |

The shortest paths' runs, on the ci line with `config_paths.json`,
printed beside the march's and never asserted. Their mask has no
checkerboard's rule, as the checkerboard is the march's, and their
runs take thin rays:

| claim (key) | tolerance | ci, measured |
|---|---|---|
| the paths' masked mean against the truth where unmasked, off the bands (`paths-mean`) | 12 % rms | 7.27 % over 1926 nodes |
| the fault's zone masked by the paths (`paths-zone-fault`) | at least 80 % | 76.8 % of 285 (the whole plane 91.7 % of 792), **does not hold** |
| the line beyond the outermost shots (`paths-zone-ends`) | at least 80 % | 99.8 % of 5434 |
| the ground below the deepest ray (`paths-zone-below`) | at least 80 % | 97.1 % of 17167 |
| the hidden layer faster than the truth (`paths-hidden`) | every node | 971 nodes, 195 unmasked, 1.90 times at the slowest |
| the weathered base's smear (`paths-smear`) | at most 1.25 times | 22.71 % against 24.51 %, 0.93 times |
| the paths' and the march's rays' means where both are unmasked (`paths-pair`) | 8 % rms | 2.18 % over 1287 nodes |
| the paths' single run where their mask leaves nodes out (`paths-single`) | at least 2 times | 33.53 %, 4.61 times |
| the paths ensemble's members kept (`paths-kept`) | at least half | 4 of 4, 1.405 to 2.355 |

## The two solvers side by side

On the ci line, the run of `config_paths.json`. The march's runs are
the config's (Fresnel volumes at 120 Hz, and the checkerboard's rule
in the mask); the paths' take thin rays and have no checkerboard. Each
error is |Vp / truth - 1| at the nodes the run's own mask keeps.

| | march (`solver=march`) | paths (`solver=paths`, `star=5`) |
|---|---|---|
| the ensemble's mask keeps | 1527 of 25606 ground nodes | 3820 |
| its median error, 90th percentile | 11.2 %, 35.0 % | 6.9 %, 33.3 % |
| over the 1287 nodes both masks keep | 11.58 %, 35.4 % | 11.20 %, 35.8 % |
| the same, the 245 of them off the bands: median, rms | 2.06 %, 5.55 % | 2.33 %, 4.81 % |
| the weathered layer between the shots: the mean, the single run | +13.9 %, +14.1 % | +14.2 %, +14.2 % |
| the hidden layer's nodes kept | 2 of 971 | 195, 1.90 times the truth or more |
| the fault's zone masked | 95.8 % of 285 | 76.8 % |
| member 0's chi2, start to end | 387.3 to 1.382 after 30 | 396.1 to 1.405 after 30 |
| the ensemble, the single run: wall time | 18.5 s, 3.1 s | 100.4 s, 24.6 s |
| their peak | 61 MiB, 40 MiB | 29 MiB, 23 MiB |

- Over the nodes both masks keep the two means differ by 2.18 percent
  rms, and the paths are closer to the truth at 45 percent of them.
- The masks differ more than the models do: the march's checkerboard
  rule leaves out 887 of the hidden layer's 971 nodes and 246 of the
  fault zone's 285, and the paths' mask, which has no such rule, keeps
  195 and 66 of them (What each trust measure catches, below).
- The paths cost 5.4 times the march's ensemble and 7.9 times its
  single run here, with the march doing more (Fresnel volumes and a
  checkerboard).

**Against PR #17's fbtomo,** by one scorer over each run's own grid:
errors at the points each mask keeps, each zone's share of its ground
points kept (lower is better), the top layer's bias the mean of Vp /
truth - 1 over the weathered layer between the outermost shots (in
parentheses, over the kept points), member 0's rms residual (PR #17's
chosen run's), wall time and peak at 4 threads (PR #17's fbtomo has no
threads). PR #17's "kept" is a cell crossed by 3 rays or more whose
spread over its seven-run ensemble is 10 percent or less. The first
three rows are this run's picks and tools; PR #17's row is as measured
earlier on 2026-12-30 (below).

| run | grid | kept of ground | median | p90 | beyond the shots | under the fault | below the deepest ray | hidden layer | top layer bias, all (kept) | rms, ms | wall, s | peak, MiB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| march (the config, `fresnel=120`) | 245 x 109 nodes, 2.5 m; 10 m cells | 1527 of 25606 (6.0 %) | 11.2 % | 35.0 % | 0.0 % of 5434 | 4.2 % of 285 | 0.0 % of 17167 | 0.2 % of 971 | +13.9 % (+14.6) | 1.176 | 18.1 | 58 |
| march, thin rays | the same | 1595 of 25606 (6.2 %) | 9.6 % | 34.2 % | 0.0 % | 10.5 % | 0.3 % | 0.4 % | +14.1 % (+13.7) | 1.178 | 11.8 | 22 |
| paths (`star=5`) | the same | 1656 of 25606 (6.5 %) | 8.6 % | 34.3 % | 0.0 % | 4.9 % | 0.2 % | 2.1 % | +14.2 % (+13.8) | 1.185 | 122.7 | 32 |
| PR #17's fbtomo, its defaults | 120 x 40 cells, 5 m | 1659 of 4568 (36.3 %) | 6.1 % | 28.9 % | 18.6 % of 912 | 70.8 % of 72 | 8.2 % of 2439 | 37.0 % of 238 | +12.6 % (+11.9) | 1.034 | 7.6 | 14 |

- **"Kept of ground" is over different depths on the two tools'
  grids:** `gbfbtomo`'s reaches 250 m below the lowest surface, PR
  #17's its default 200 m below the highest station, so the shares are
  of different ground.
- **The picks were made by the march** (`gbfbtime` through the fine
  truth), so `solver=march` inverts with the forward that made the
  data, and the paths and PR #17's fbtomo do not.
- **PR #17's row was measured before the stations moved to the
  profile**, on the picks of the stations on the 2.5 m grid's nodes, 0
  to 2.35 m below the profile (1.19 m on average), its `topo=` those
  stations. It is not rerun.
- The three `gbfbtomo` rows each run the checkerboard, the paths'
  included, unlike the flow's paths ensemble. Over the nodes both of
  the thin-ray masks keep (1262), the paths' median error is 9.8
  percent against the march's 10.2, at 10 times its wall time.
- PR #17's fbtomo errs less where it keeps, but keeps much of the zones
  `gbfbtomo`'s mask leaves out: 37.0 percent of the hidden layer and
  70.8 percent under the fault.

## What each trust measure catches here, rule by rule

Measured on this run's outputs, and not claimed: `check.py` holds each
zone's masked share, not each rule's. The rays' mask leaves a node out
when any of four rules does: its coverage below `covmin=1` times dx
(`covout=`), the members' spread above `sdmax=0.05` of the mean
(`sdout=`), the checkerboard's recovery below `chkmin=0.5`
(`chkout=`), or no rays crossing it both ways (`twoway=y`). The first
three are read from their outputs; the flow writes no `wayout=`, so
the rule of both ways is counted where it leaves a node out that the
other three keep. A node may fall to several rules.

On the ci line, each zone's nodes, those each rule leaves out, and
those the mask keeps, with the rays' mean's median error there
(|Vp / truth - 1|):

| zone | nodes | below covmin | above sdmax | below chkmin | both ways, beyond the other three | kept | kept: median error |
|---|---|---|---|---|---|---|---|
| the fault's zone (`zone-fault`) | 285 | 0 | 227 | 246 | 0 | 12 | 27.8 % |
| beyond the outermost shots (`zone-ends`) | 5434 | 4678 | 3193 | 4790 | 62 | 0 | |
| the same, within 20 m of the surface | 416 | 54 | 33 | 368 | 30 | 0 | |
| below the deepest ray through the truth (`zone-below`) | 17167 | 13479 | 13478 | 15562 | 1 | 0 | |
| the hidden layer | 971 | 240 | 744 | 887 | 0 | 2 | 139 % |
| the weathered layer between the shots | 1045 | 1 | 3 | 186 | 0 | 857 | 9.0 % |
| the weathered base's band (`smear`) | 2053 | 56 | 183 | 670 | 45 | 1219 | 16.3 % |
| the rest between the shots, off the bands | 16192 | 8991 | 13461 | 14341 | 14 | 303 | 2.5 % |

At full size:

| zone | nodes | below covmin | above sdmax | below chkmin | both ways, beyond the other three | kept | kept: median error |
|---|---|---|---|---|---|---|---|
| the fault's zone (`zone-fault`) | 537 | 31 | 88 | 448 | 5 | 73 | 4.1 % |
| beyond the outermost shots (`zone-ends`) | 21402 | 14898 | 289 | 18887 | 1070 | 0 | |
| the same, within 20 m of the surface | 1312 | 47 | 0 | 974 | 337 | 0 | |
| below the deepest ray through the truth (`zone-below`) | 51345 | 43204 | 1553 | 47132 | 115 | 312 | 5.7 % |
| the hidden layer | 3211 | 1360 | 40 | 2973 | 29 | 85 | 117 % |
| the weathered layer between the shots | 3496 | 2 | 0 | 582 | 0 | 2914 | 8.2 % |
| the weathered base's band (`smear`) | 6548 | 68 | 4 | 2321 | 186 | 4041 | 13.5 % |
| the rest between the shots, off the bands | 70705 | 33581 | 3230 | 62445 | 418 | 4776 | 2.2 % |

- **The coverage** catches the ground no ray reaches: below the
  deepest ray through the truth it leaves out 13479 of 17167 nodes at
  ci and 43204 of 51345 at full size. It cannot catch ground the rays
  cross but do not resolve: they cross 731 of the hidden layer's 971
  nodes at ci and 1851 of its 3211 at full size, and all but 1 and 2
  of the weathered nodes between the shots.
- **The spread** catches where the members disagree: 227 of the fault
  zone's 285 nodes and 744 of the hidden layer's 971 at ci, with 4
  members from starts 10 percent rough. At full size, 20 members from
  starts 5 percent rough, it leaves out 88 and 40 of them. It does not
  catch a bias the members share: in the weathered layer between the
  shots the mean is 13.9 percent too fast at ci and 14.5 at full size,
  with a spread of 1.4 and 0.66 percent, and it leaves out 3 of those
  1045 nodes at ci and none of the 3496 at full size.
- **The checkerboard** catches where the picks do not resolve its 20 m
  squares: 246 of the fault zone's 285 nodes and 887 of the hidden
  layer's 971 at ci, 448 of 537 and 2973 of 3211 at full size. It holds
  at its squares' scale, not below it: the weathered base's band, a
  step of 900 to 2000 m/s inside one 10 m cell, keeps 1219 of its 2053
  nodes at ci and 4041 of 6548 at full size, 16.3 and 13.5 percent off
  at the median (the smear, below).
- **The rule of both ways** catches ground the rays cross from one side
  only, where the members can agree on a wrong value: beyond the
  outermost shots it leaves out 62 nodes at ci and 1070 at full size
  that the other three rules keep, 30 and 337 of them within 20 m of
  the surface. There the members hold the weathered layer at 807 m/s
  at ci and 992 at full size, against the truth's 698 and 700, with a
  spread of 2.4 and 2.6 percent.
- **chimax=** leaves out members that do not fit: at full size the
  rays' member 10, whose final chi2 per pick is 12.48. At ci every
  member fits, and so does every adjoint member at both sizes.
- **What none of them catches:** the weathered layer between the
  shots, which the mask keeps at 857 of its 1045 nodes at ci, 14.6
  percent too fast on average, and at 2914 of 3496 at full size, 13.9
  percent too fast (A thin, sharp, slow top layer, below); the
  weathered base's band (above); the hidden layer's 85 kept nodes at
  full size, 2.2 times the truth at the median; and at ci 12 nodes of
  the fault's zone, 27.8 percent off at the median.
- **Without the checkerboard,** as the paths' mask runs at ci, the
  coverage, the spread and the rule of both ways keep 195 of the hidden
  layer's 971 nodes, 2.2 times the truth at the median, 66 of the fault
  zone's 285 and 505 below the deepest ray through the truth, and 1926
  nodes off the bands, 7.27 percent rms off, against the march's 303 at
  6.59 (`paths-mean` and `mean`). These are the shortest paths' own
  coverage and spread (The two solvers side by side, above).

## What the defaults do on this line

The tools' defaults that matter here are the rule of both ways in the
rays' mask, the members left out when they do not fit, and the start
from the direct waves.

**The rule of both ways (`twoway=y`) masks the line's ends.**
- Beyond the outermost shots no direct wave crosses the weathered
  layer, and the rays that reach it come from one side. The members
  share that geometry, so their spread cannot show what one direction
  of rays leaves free.
- The rays' mask leaves out all 1063 weathered nodes there at full
  size, and all 1312 nodes within 20 m of the surface beyond the
  outermost shots; its stderr counts 58067 of the 105054 ground nodes
  "not crossed by rays both ways". The members hold the ends too fast
  (992 m/s, against the truth's 700, with a spread of 2.6 percent),
  and the mask says so: `zone-ends` is 100.0 percent.
- At ci the mask leaves out all 416 nodes within 20 m beyond the
  outermost shots, and `zone-ends` is 100.0 percent.
- The rule is the rays' only. The adjoint state's mask keeps 900 of
  the full line's 1063 weathered nodes at the ends, at 942 m/s, and
  227 of the ci line's 338, at 859 m/s; `gbfbtomo` says on stderr,
  whenever method=adjoint writes maskout=, that its mask has no rule of
  direction.

**Members that do not fit are left out (`chimax=5`).**
- At full size the rays' ensemble used 19 of its 20 members: member 10
  ended at a chi2 per pick of 12.48 and is left out of the mean and the
  spread; the other 19 ended at 1.389 to at most 5, every member after
  its 25 updates.
  The adjoint state used 8 of 8 (1.533 to 2.564), and at ci each used
  4 of 4 (1.382 to 2.838 and 1.884 to 2.868).
- The checkerboard's inversion goes from chi2 994 to 2.965 after 25
  updates at full size, and its median recovery over the shallow
  covered zone is 0.620; at ci from 398.5 to 1.344 after 14 of its 30,
  where an update still raised chi2 after six halvings and the run
  stopped (the spec, sect. 5, "Why six"), and 0.634.

**The start from the direct waves (`direct=y`).**
- One gradient fitted to every pick (what `direct=n` gives) is v =
  1111 + 17.3 z' m/s at ci and 1620 + 5.4 z' at full size, 2.2 and 3.2
  times the weathered layer's 500 m/s at the surface.
- On the full line one two-line fit breaks at 350.73 m, a deeper
  refractor's, so the fit is repeated within its break while the picks
  show a layer, and the innermost break is the top layer's. The start
  is the direct waves' gradient, fitted to that segment's picks, down
  to the layer's thickness h from the intercept time (the slower of it
  and the joint fit there), and the joint fit below h. From this run's
  stderr, the full line and the ci line:

> fbtomo: the start v = 494.582 + 47.4464 z' m/s, z' the depth below the surface, the direct waves' gradient fitted to the 1934 picks to 35.0001 m (t = d / 580.199 m/s there, then t = 39.144 ms + d / 2072.3 m/s; n ln(SSR_joint / SSR_two) = 1.135e+04, above 2 ln n = 20), a top layer 11.83 m thick, the innermost of the 2 breaks the picks show, the other at 350.727 m, to z' = 11.83 m, the top layer's thickness from the intercept time, and below it v = 1619.56 + 5.44278 z' m/s, the joint fit to all 64400 picks, 0 active nodes held to vmin= or vmax=

> fbtomo: the start v = 502.628 + 43.2049 z' m/s, z' the depth below the surface, the direct waves' gradient fitted to the 152 picks to 40 m (t = d / 585.915 m/s there, then t = 41.7526 ms + d / 2226.98 m/s; n ln(SSR_joint / SSR_two) = 1409, above 2 ln n = 14.63), a top layer 12.68 m thick, the only break the picks show, to z' = 12.68 m, the top layer's thickness from the intercept time, and below it v = 1110.9 + 17.2525 z' m/s, the joint fit to all 1500 picks, 0 active nodes held to vmin= or vmax=

- The single run, chi2 at the start and at the end, then its weathered
  layer between the shots, against the joint start (`direct=n`):
  - at ci 387.3 to 1.382 after 30 updates (187.0 to 1.517), +14.1
    percent, 809 m/s (+14.1, 808);
  - at full size 593.6 to 1.389 after 25 (247.3 to 1.417), +14.6
    percent, 814 m/s (+14.9, 814).
- The direct waves' gradient reaches only to h because their data end
  there. On a top layer of constant speed its g is 0, and carried
  below h it would keep that speed all the way down.

**The cell note.** `gbfbtomo` reads the top layer's thickness from the
innermost two-line fit and says when the cells are too coarse for it.
At full size, on this run's picks:

> fbtomo: the direct waves show a top layer 11.8 m thick, h = t_i v1 v2 / 2 sqrt(v2^2 - v1^2) with v1 = 580.199 and v2 = 2072.3 m/s, and the cells are 10 m deep, more than h / 2: a smooth model on cells this coarse holds a layer that thin too fast, and an ncell= of at most 2 keeps the cells within h / 2 at dx=2.5, which lessens that bias but does not remove it (docs/specs/first-arrival-tomography-v1.md sect. 5)

- The ci run prints the same note with h 12.7 m (v1 585.915 and v2
  2226.98 m/s).
- The 5 m cells it asks for take 3.1 points off at ci, from the start
  used here (+11.0 against +14.1 percent; the table below).
- The radius note shows on neither line: 6 dx is 15 m, below the
  crossover (40.0 m at ci, 35.0 m at full size).

## The method's limits, as this line shows them

**The hidden layer.**
- First arrivals cannot see a slow layer under a fast one.
- The rays dive through it to the deep unit, so it is covered and its
  spread is small, and the masks keep some of it: at ci 2 of its 971
  nodes in the rays' mean and 54 in the adjoint's; at full size 85 of
  its 3211 in the rays' and 889 in the adjoint's.
- Both means are too fast there, by a factor of 1.77 or more at ci and
  1.95 or more at full size, masked or not. `check.py` asserts that
  outcome.
- It is the method's blind spot, not a defect of the mask.

**The smear of a sharp step.**
- At the weathered base the velocity steps from 900 to 2000 m/s inside
  one 10 m cell, and no model on the inversion's cells can follow that.
- `check.py` computes the least-squares floor of any model bilinear on
  the coarse nodes, over the nodes within a cell of the base that the
  mask keeps: 23.8 percent rms at ci.
- The masked mean is 23.1 percent there, 0.97 times the floor. The mask
  keeps these nodes, rightly: the picks constrain them, at the cells'
  scale.
- The mask's claims hold at the checkerboard's scale (20 m squares; a
  median recovery of 0.634 over the shallow covered zone at ci), not
  below it.

**A thin, sharp, slow top layer is held too fast.**
- **A smooth model of a thin, sharp, slow top layer comes out too fast
  where the picks fit within their noise and the members agree, and the
  mask does not flag it.**
- In this run's 10 m cells the weathered layer between the shots is
  +14.1 percent at ci (809 m/s, the truth 697) and +14.6 at full size
  (814, the truth 699) in the single run, and +13.9 and +14.5 in the
  rays' mean. The members' spread there is 1.4 and 0.66 percent, and
  the mask keeps 857 of its 1045 nodes at ci and 2914 of 3496 at full
  size. With 5 m cells on a 1.25 m march, where the near picks fit
  within their noise, it is still +11.2 and +11.9 percent at ci (the
  last two rows below).
- **The start used here against the joint fit,** single rays runs at
  ci (the second row is this run's single run):

  | setup | `direct=` | the weathered layer between the shots, mean | 10-25 m chi2 | final chi2, updates |
  |---|---|---|---|---|
  | 10 m cells, as the ci config | n | +14.1 % (808 m/s, the truth 697) | 6.68 | 1.517, 30 |
  | 10 m cells | y | +14.1 % (809) | 5.67 | 1.382, 30 |
  | 5 m cells (ncell=2) | n | +10.8 % (786) | 1.61 | 1.461, 30 |
  | 5 m cells | y | +11.0 % (788) | 1.19 | 1.250, 30 |
  | 5 m cells on a 1.25 m march (dx=1.25, ncell=4) | n | +11.9 % (796, the truth 699 on its grid) | 1.12 | 1.189, 30 |
  | 5 m cells on a 1.25 m march | y | +11.2 % (791) | 0.73 | 1.552, 30 |

  The start used here moves it by 0.0, +0.2 and -0.7 points: most of
  the bias is not the start's.
- The full line's residuals (in ms, computed less picked, the mean
  over each bin of offset):

  | offset (m) | 0-10 | 10-25 | 25-50 | 50-100 | 100-250 | 250-500 | >500 |
  |---|---|---|---|---|---|---|---|
  | picks | 322 | 966 | 1610 | 3220 | 9610 | 14350 | 34322 |
  | the truth marched on the 2.5 m grid, against noise-free picks | -0.33 | -0.25 | +0.80 | +0.77 | +0.38 | +0.15 | -0.21 |
  | the truth marched on a 1.25 m grid | -0.24 | -0.01 | +0.15 | +0.16 | +0.01 | -0.04 | -0.10 |
  | the coarse floor model (10 m cells) on the 2.5 m grid | -0.36 | -0.61 | -0.64 | -1.97 | -5.41 | -11.04 | -22.65 |
  | the single run (10 m cells), against the picks | -0.96 | -1.92 | -0.30 | +0.29 | +0.06 | -0.11 | -0.51 |
  | the rays' mean of 19 members | -0.96 | -1.91 | -0.29 | +0.30 | +0.11 | +0.16 | +2.51 |
  | its chi2 per pick, the single run | 3.40 | 7.61 | 1.92 | 1.26 | 1.12 | 1.09 | 1.38 |
  | the same, 5 m cells (ncell=2), joint start | 2.18 | 3.28 | 1.16 | 1.02 | 1.01 | 1.68 | 2.75 |
  | the same, 10 m cells marched at 1.25 m, joint start | 4.06 | 9.72 | 2.58 | 1.22 | 1.07 | 1.04 | 1.60 |

  The floor model loses the hidden layer's delay, so it is early at long
  offsets. A mean of models is not a model that fits, so the mean is
  late at the longest offsets.
- **Taken with the joint start.** The experiments of the next three
  items ("What moves it", "At 5 m cells on the 1.25 m march" and
  "Measured beside them") were run from the joint fit, the start
  `direct=n` gives, and their numbers stand as measured; where this
  run's, from the start used here, differ, they are given beside them.
- **What moves it, and what does not.** The single run at ci and six
  single runs beside it, each with one or two changes:

  | run | its start | the weathered layer between the shots, mean | top 20 m between the shots, rms | 10-25 m residual |
  |---|---|---|---|---|
  | the single run | v = 1111 + 17.3 z' | +14.1 % (808 m/s, the truth 697) | 22.0 % | -1.68 ms, chi2 6.68 |
  | eps=0 | the same | +13.7 % (807), after 23 updates, stopped on a rise | 22.0 % | -1.43 ms, chi2 5.87 |
  | eps=1 from a start through the truth's lateral mean | v = 542 + 25.9 z' | +13.8 % (808), after 29, stopped on a rise | 22.6 % | -1.36 ms, chi2 5.62 |
  | only the 488 picks within 100 m | v = 448 + 62.8 z' | +13.2 % (803), after 18, stopped on a rise | 21.7 % | -0.93 ms, chi2 4.06 |
  | lammin=0.3 (ten times lower) | the same | +13.7 % (808), after 25 updates at chi2 4.1, stopped on a rise | 25.1 % | -1.09 ms, chi2 4.70 |
  | 5 m cells (ncell=2) | the same | +10.8 % (786) | 18.7 % | -0.55 ms, chi2 1.61 |
  | 5 m cells on a 1.25 m march (dx=1.25, ncell=4) | the same | +11.9 % (796, the truth 699 on its grid) | 18.8 % | -0.46 ms, chi2 1.12 |

  - None of the first four changes moves the weathered layer by more
    than a point: not the tie to a fast start, not the far picks'
    share, not the regularization's floor.
  - From the joint start, 5 m cells move it by 3.3 points at ci and by
    2.5 at full size (+12.4 percent, 798 m/s, against +14.9), the ci
    near offsets then fitting nearly within the noise (chi2 1.61 at 10
    to 25 m). Marched on a 1.25 m grid, within 0.25 ms of the truth, the
    5 m cells come out 1.1 points faster than on the 2.5 m march (+11.9
    against +10.8), the near offsets within the noise (chi2 1.12, 0.72
    at 25 to 50 m).
- **At 5 m cells on the 1.25 m march,** four more single runs at ci,
  each with one change. The 5 m cells' floor on that grid is +6.8
  percent (757 m/s).

  | run | the weathered layer between the shots, mean | above the floor (points) | 10-25 m chi2 |
  |---|---|---|---|
  | dx=1.25, ncell=4, as above | +11.9 % (796 m/s) | 5.1 | 1.12 |
  | eps=0 | +11.1 % (790) | 4.3 | 0.82 |
  | lammin=0.3 (ten times lower) | +13.4 % (808), chi2 3.05 after 30 updates | 6.6 | 0.80 |
  | hv=0.25 (halved) | +10.8 % (788) | 4.0 | 0.91 |
  | eps=1 from the start through the truth's lateral mean | +9.4 % (776) | 2.6 | 1.04 |

  - None comes within 2 points of the floor. The slow start comes
    closest, 2.6 points above.
  - The floor model itself, marched on that grid, does not fit the picks
    within their noise. Its chi2 is 1.46, 2.27 and 5.36 in the 10 to
    25, 25 to 50 and 50 to 100 m bins (16.1 over all picks), where the
    truth fits at 1.29, 1.22 and 1.21. All the runs above fit the 10
    to 25 m picks better than the floor does.
  - At full size, with only the 6440 picks within 100 m (of 64400),
    the weathered layer is +12.8 percent (802 m/s) against +14.9 (814),
    and the 10 to 25 m residual is -1.02 ms (chi2 3.54) against -2.55
    ms (chi2 11.16). Keeping only the near picks, the most weight they
    could be given, recovers 2.1 of the 14.9 points.
- **Measured beside them.**
  - The least-squares floor of the 10 m cells, fitted to the truth with
    no picks, no start and no regularization, is about as fast in the
    weathered layer between the shots: 815 m/s at ci (+14.6 percent)
    and 801 at full size (+12.2). The 5 m cells' floor is +6.3 percent
    at ci and +5.8 at full size. From the joint start the single run is
    808 m/s at ci and 814 at full size, 0.5 points below its floor and
    2.7 above it with 10 m cells, and 4.5 and 6.6 points above it with
    5 m cells; from the start used here it is 809 and 814 m/s, 0.5
    points below the floor at ci and 2.4 above it at full size, with
    10 m cells.
  - The dx=1.25 control marches the same 10 m cells on a 1.25 m grid:
    +14.8 percent (814 m/s) against +14.9, with the same near-offset
    misfit (chi2 9.72 at 10 to 25 m against 11.16), so the 2.5 m
    march's lateness (the second row of the residuals' table above)
    does not account for the bias.
  - The near picks are 13.3 percent of the ci line's (200 within 50 m)
    and 4.5 percent of the full line's (2898), and the bias is nearly
    the same at both sizes. These experiments did not isolate a
    mechanism, and none is named here.
- **Where the claims see it.**
  - At ci the bias lies mostly within a cell of the weathered base:
    985 of the 1383 weathered nodes are in the smear's band, which
    `mean` and `single` leave out. The 205 weathered nodes left in
    `mean`'s set are 2.6 percent rms off.
  - At full size the 853 weathered nodes in `mean`'s set, all between
    the shots, are 2.2 percent rms off (on average 0.3 percent too
    fast, a spread of 0.55 percent). Of the layer's other 3706 nodes,
    3144 are in the smear's band and the other 562 are masked.
  - The adjoint state holds the layer faster still, +14.8 percent at ci
    and +16.6 at full size.

**Below the rays a single run keeps its start.**
- With eps=1 the single run (member 0) holds its start where no ray
  goes.
- At ci the start below the top layer is the joint fit, 1110.9 + 17.3
  z' m/s, about 5400 m/s at 250 m, so the single run is about 5300 m/s
  at the grid's base, 250 to 270 m down, where the truth is 3200 m/s.
  It is smooth and looks plausible, and it is wrong; the mask leaves
  those nodes out, and `single` is 4.91 times. The ci grid is 250 m deep
  because at 120 m the joint start happened to stay close to the truth.
- At full size the start below the top layer is the joint fit,
  1619.56 + 5.44 z', about 3250 m/s at 300 m where the deep unit is
  3200, and the single run is 3264 m/s at the grid's base. `single` is
  8.03 percent against `mean`'s 4.46, 1.80 times, and is reported, not
  asserted: below 50 m, where 77415 of the 84033 masked nodes lie, the
  single unmasked run is 7.11 percent off (1.59 times `mean`'s 4.46):
  the nodes the mask leaves out there are unconstrained but, from this
  start, not far wrong, so the ratio cannot show what the mask is for;
  in the top 50 m it is 15.08 percent, 3.38 times. Where masked the
  single run is 8.23 percent off above the deepest ray and 7.88 below
  it.

**The station on the fault's trace.**
- The full line's station at 1080 m lies on the fault's trace, over its
  15 m step in the weathered base. The weathered layer is 5.0 m under
  the station, 13.5 m at 5 m east and 20.0 m at 10 m east.
- The 10 m cells smear that step into a static: the single run's
  residuals at that shot and that receiver are 0.8 and 1.2 ms later
  than the rest (1.0 and 1.2 from the joint start).
- With 5 m cells (from the joint start) the static is gone (-0.03 and
  -0.11 ms). The truth's own march shows 0.6 and -0.1 ms of it on the
  2.5 m grid and 0.3 and 0.0 ms on a 1.25 m grid: the march's start
  averaging across the step, which converges as dx falls.

**The mask at ci is speckled.**
- With nens=4 the spread over the mean is estimated from 4 members, so
  the rule sdmax=0.05 flags single nodes at random through the covered
  zone.
- The checkerboard rule (chkmin=0.5) leaves out most nodes below 20 m.
- So "where unmasked" at ci is mostly the top 25 m between the shots.
  The full line's 20 members estimate the spread better.

## Choosing dx and the cells

- **dx.** `gbfbtomo` starts each source's march from straight rays
  within 6 node spacings (sect. 2 of the spec).
  - At dx=5 m that is 30 m: more than the 5 to 20 m weathered layer, and
    beyond its crossover distance, where the refractor's head wave
    already arrives first. So even the truth, sampled on a 5 m grid,
    misfits the full line's picks, made on a 0.625 m grid, at a chi2
    per pick of 7.47 (0.95 ms late on average, up to 22.5 ms).
  - At dx=2.5 m the same misfit is chi2 1.99, the truth up to 0.8 ms
    late at offsets of 25 to 100 m. At dx=1.25 m it is chi2 1.13,
    within 0.25 ms.
  - **Choose dx so that 6 node spacings are less than the crossover
    distance of the thinnest weathered layer you expect** (about 2.9
    times its thickness for these velocities). Halve it again if you
    want the march within the picks' noise.
  - Both configs here use dx=2.5 m. Its 6 spacings, 15 m, are just past
    the crossover of the thinnest layer here, about 14.5 m for the 5 m
    at the fault, so the line is just outside the rule, and the march is
    up to 0.8 ms late on the full line (above). `gbfbtomo`'s radius
    note checks 6 dx against the picks' own crossover from the innermost
    two-line fit, 40.0 m at ci and 35.0 m at full size, and shows on
    neither line.
- **Cells.** 10 m cells (ncell=4 at dx=2.5) smear the weathered base and
  a fault's step in it, and fit the nearest offsets poorly.
  - The cell note says so on both lines (What the defaults do on this
    line, above).
    The 5 m cells it asks for fit the near offsets better (at full
    size, from the joint start, chi2 3.28 at 10 to 25 m against 11.16)
    and remove the station static at the fault.
  - They improve the near surface's velocity only a little: at ci from
    +14.1 to +11.0 percent in the weathered layer between the shots, and
    +11.2 on a 1.25 m march (the table above); at full size, from the
    joint start, 18.2 against 21.7 percent rms over the top 20 m between
    the shots.
  - One full-size inversion at 5 m cells took 182 s at a peak of
    1389 MiB, against 140 s and 729 MiB at 10 m (both from the joint
    start). Both lines keep 10 m cells, at that cost, and state what
    they leave.

## The choices, and why

| choice | ci | full | why |
|---|---|---|---|
| dx | 2.5 m | 2.5 m | the march's start radius, above |
| ncell | 4 | 4 | 10 m cells; 5 m cells, above |
| zmax | 250 m | 300 m | room below the rays, where a single run keeps its start |
| sigma | 1 ms | 1 ms | the picks' noise |
| niter | 30 | 25 rays, 40 adjoint | at niter=10 member 0 ended at chi2 7.5 (ci, joint start); at 20 to 30 the members fit at ci |
| lamfac | 2 (the default) | 1.5 (rays) | at full size, from the joint start, with lamfac=2 a member stopped on a rise at chi2 365 |
| eps | 1 | 1 | ties each member to its own start, so the spread shows what the picks leave free; at eps=0 the spread below the rays is the picks' noise alone |
| nens | 4 rays, 4 adjoint | 20 rays, 8 adjoint | the full line's cost: about 98 minutes in all |
| pert, lx, lz | 0.1, 80 m, 40 m | 0.05, 160 m, 60 m | at full size, from the joint start, two rays members stopped early at pert=0.1 |
| checker | 2 (20 m squares) | 2 (20 m squares) | 40 m squares at ci gave a median recovery of 0.51 to 0.55 over the shallow covered zone; 20 m, 0.63 (both from the joint start) |
| fresnel | 120 Hz | none (thin rays) | the cost at full size, below; at ci 60 Hz slowed the early updates (chi2 25 after 7, against 2.3 with thin rays) |
| nsub (adjoint) | 5 | 10 | at full size nsub=5 left member 0 at chi2 15.9 after 20 updates; nsub=10 reached 3.1 after 30 (joint start) |
| covmin, sdmax, chkmin | 1, 0.05, 0.5 | 1, 0.05, 0.5 | the tools' defaults, unchanged |
| direct, chimax, twoway | y, 5, y | y, 5, y | the tools' defaults, unchanged |
| figures | one at a time | one at a time | each figure task takes `Resources(cpus=ALL_CPUS)` and so runs alone: the engine runs python actions in its threads, and matplotlib's mathtext parser is not thread-safe (two figures at once failed in it) |
| solver | march, and with `config_paths.json` the paths beside it | march | the paths' claims are reported beside the march's at ci (The two solvers side by side); `config.json` leaves their runs out for the gate's time; at full size they are not run |

The numbers in the last column were measured when each choice was
made, on the build and the picks of then (the stations on the grid's
nodes), and most from the joint start; they were not rerun here, but
for the nens row's cost of the full line, which is this run's (Cost,
below).

At full size pert=0.05 equals sdmax=0.05. A node the picks leave wholly
free keeps about its starts' 5 percent spread, at the rule's edge, and
a node they hold even partly has less. So the spread rule cannot flag a
bias every member shares: the line's ends have a spread of 2.6
percent, and the rule of both ways, not the spread, masks them.

## Cost

The ci line with `config_paths.json`: `gb run` takes 171 s, with
`SLURM_CPUS_ON_NODE=4` as the gate runs it, and its largest process
holds 264 MiB at most:

| step | time | peak |
|---|---|---|
| the python tasks and the two `gbfbtime` runs | under 5 s in all | |
| `gbfbtomo` rays, 4 members, the checkerboard and Fresnel volumes | 18.5 s | 61 MiB |
| `gbfbtomo` adjoint state, 4 members | 19.5 s | 17 MiB |
| `gbfbtomo` rays, the single run | 3.1 s | 40 MiB |
| `gbfbtomo` shortest paths, 4 members | 100.4 s | 29 MiB |
| `gbfbtomo` shortest paths, the single run | 24.6 s | 23 MiB |

`config.json` leaves out the two shortest paths' runs: `gb run` takes
42.9 s at 4 threads. In the gate, which runs `config.json`, the run
takes 42.7 s and `gb repro` 42.6 s, against the gate's limit of 300 s
a step; with the paths' runs they took 168.2 and 166.2 s.

The full line, on 4 threads, one task at a time:

| step | time | peak |
|---|---|---|
| the python tasks (the truth, the profile, the table, the noise, the figures) | under 5 s in all | |
| `gbfbtime` through the fine truth, 3217 by 561 nodes | 6.2 s | 202 MiB |
| `gbfbtime` through the truth on the inversion grid | 2.1 s | 60 MiB |
| `gbfbtomo` rays, 20 members and the checkerboard | 3373 s | 616 MiB |
| `gbfbtomo` adjoint state, 8 members | 2297 s | 89 MiB |
| `gbfbtomo` rays, the single run | 175 s | 381 MiB |
| **the whole run, its steps summed** | **5853 s, 97.6 min** | **682 MiB, its largest process** |

- The run took 5857 s end to end. Every rays member ran its 25
  updates. The peaks by step were sampled every 2 s; the whole run's
  is its largest process's, from `/usr/bin/time`.
- Memory pressure stayed normal and no swap was used.

**Why thin rays at full size.** With Fresnel volumes at 120 Hz, one
full-size member took 312 s at a peak of 2.1 GB, against 142 s and
728 MiB with thin rays (both from the joint start, with the stations
on the grid's nodes, and not rerun here). Twenty members would have
taken about 110 minutes for the rays alone.
