# Reproducible examples

Updated 2026-12-30 16:10 MST

Each directory here is a flow that makes its own synthetic data and
carries a `check.py` that holds its outputs to a known answer. The
core's gate runs every one of them (`make exampleflows`) and requires
each to pass its own check and to reproduce bit for bit under
`gb repro`, as it does the core's examples.

| example | what it shows | tools |
|---|---|---|
| [refraction_statics](refraction_statics/README.md) | a 2-D land line's refraction statics from first breaks to the statics applied, held to the statics the line was made with (the core's issue #520) | geometry, headermath, window, fbpick, picktable, directvel, delaytime, plusminus, statics, timeshift |
| [vp_tomography](vp_tomography/README.md) | first-arrival tomography of a synthetic land line through a complex near surface, by rays and by the adjoint state, with the ensemble, the checkerboard and the mask: where the tomography is right, and where the tools say it cannot be; with config_paths.json the rays by shortest paths (solver=paths) beside fast marching | fbtime, fbtomo |
| [first_arrival_tomography](first_arrival_tomography/README.md) | first-arrival tomography of a short line over a refractor with a seen and a hidden low-velocity zone, from the tool's default start and from delaytime's layered start, and the nodes the two agree on (agree=): gabbro-active's fbtomo example, PR #17, ported | fbtime, delaytime, fbtomo |

## Running one

From a source checkout of this repository, after `make CORE=<core>`
and the core's own `make`:

```sh
export PATH=<core>/build-make:$PWD/build:$PATH   # gb and every tool
export PYTHONPATH=<core>/python                   # the core's package
cd examples/refraction_statics
gb plan --tree
gb run
python3 check.py
gb repro
gb clean --all
```

`gb clean --all` leaves the files tools write through a parameter
that no later task reads: `parts.rsf` here. Remove it by hand.
