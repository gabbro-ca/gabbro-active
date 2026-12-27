# First-arrival traveltime tomography

Updated 2026-12-27 15:27 MST

A P velocity section from first breaks with `fbtomo`
(`docs/specs/first-arrival-tomography-v1.md`), over a model that is
known, and `check.py` holds the sections to it where they report a
velocity.

## Run it

From this directory, with `gb`, the core's tools and this repository's
tools on `PATH` (the [index](../README.md) says how):

```sh
gb plan --tree
gb run              # under a minute on two cores
python3 check.py
```

Every number is in `CFG` at the top of `flow.py`.

## The line

Sixty receivers 2 m apart and fifteen sources 8 m apart on a surface
with a few metres of relief. An overburden of 400 m/s rising 40 m/s per
metre lies on a 2400 m/s refractor whose top is 6 to 10 m down. A
1500 m/s zone is cut into the refractor, where first arrivals see it,
and a 1200 m/s zone lies wholly beneath the refractor's top, where they
cannot. The picks are exact times on 0.25 m cells plus 1 ms of noise.

## The flow

1. `delaytime` takes delay times and the refractor's velocity from the
   picks at 30 m and beyond.
2. `fbtomo` inverts from a gradient fitted to the picks
   (`gradient.rsf`).
3. `fbtomo` inverts from delaytime's two layers (`vp.rsf`), with
   `full.rsf` the unmasked start model for FWI.
4. The same again with `agree=` the gradient run's full section
   (`agreed.rsf`): the cells the two starts agree on.

## What it shows

With the noise seed in `CFG`:

| quantity | layered start | gradient start | true |
|---|---|---|---|
| refractor velocity, m/s | 2609 | 1825 | 2400 |
| hidden-zone cells reported | 0% | 18% | none should be |

Where the two starts agree the median error is 3.2% and the 90th
percentile 17%. They agree on no cell just under the refractor, so the
velocity there depends on the start model and should be quoted with the
refractor method that gave it.

## Caveats

- The layered run depends on `v1=` and on which offsets are called head
  waves. Across noise seeds 1 to 4 and 84 its refractor velocity is 4 to
  11% high.
- The spread mask varies one start model. It passes cells that are off
  by 30% or more, mostly near the refractor; `agree=` removes many of
  them.
- The 1500 m/s zone reads about 1900 m/s from the layered start. The
  sign of the anomaly is right and its value is not.
- A zone beneath faster material is not recovered from first arrivals.
