# gabbro-active

Updated 2026-12-30 15:41 MST

Active-source processing for gabbro, as a 1.x sibling of the core,
[gabbro](https://github.com/gabbro-ca/gabbro): the steps of a 2-D land
reflection line that only active surveys need, from the near surface
and its statics to the stack, migration and imaging excepted (the
core's ADR 0080, widened by ADR 0082). The family's focus is passive,
and the passive products drive this sibling where they can: the
near-surface model and the measured dispersion of the surface waves
are inputs to its statics and its ground-roll attenuation. 1.0's
promise, a passive and continuous processing framework, is unchanged.

**Status, 2026-12-19: the chain of the core's issue #520 is here.**
`picktable` joins the first breaks of the core's `fbpick` to the
positions along the line; `directvel` takes the direct wave's velocity,
`delaytime` (moved from the core) the delay times and the refractor's
velocity, and `plusminus` checks those where reciprocal shots exist;
`statics` gives each trace its statics to a datum, which the core's
`timeshift` applies. [`examples/refraction_statics`](examples/refraction_statics/README.md)
runs it end to end under the flow engine on a synthetic line and
recovers the statics it was made with
([`docs/tools/`](docs/tools/index.md),
[`docs/specs/refraction-statics-v1.md`](docs/specs/refraction-statics-v1.md)).

## What lives here, and what stays in the core

From the core's ADR 0080 and ADR 0082:

- here, built: the refraction statics of the core's issue #520, from
  the first breaks joined to the geometry (`picktable`) and the
  direct wave's velocity (`directvel`), through the delay-time model
  of a refractor (`delaytime`, moved from the core) and the
  plus-minus check (`plusminus`), to source and receiver statics to a
  datum (`statics`);
- here, built: first-arrival tomography of the near surface, the
  times through a 2-D Vp grid with topography by fast marching or
  shortest paths (`fbtime`, solver=) and the grid from a pick table by
  rays or by the adjoint state (`fbtomo`), with how far it can be
  trusted: an ensemble's spread, a checkerboard's recovery, the
  coverage, agreement with a run from another start (agree=), and a
  mask of the nodes the picks do not constrain;
- here, as a line needs them: surface-consistent residual statics
  (issue #7), ground-roll attenuation, surface-consistent
  deconvolution and amplitude correction, CMP binning of a crooked
  line's traces, dip moveout, and the other steps of a land
  reflection line that only active surveys need (a midpoint tool for
  station-pair data would be a different tool, with its own name and
  parameters, placed by the core's ADR 0080 rule);
- in the core: first-break picking (`fbpick`), a per-trace time shift
  from a table or a header (`timeshift`), `geometry`, the SEG-Y and
  SEG-D readers, and the tools a stack is made with (`sort`,
  `mutter`, `nmo`, `velan`, `stack`, `deco`, `agc`), since they serve
  passive records too;
- in [gabbro-image](https://github.com/gabbro-ca/gabbro-image): every
  migration and imaging tool, post-stack time migration included.

## Building

The build needs make, a C99 compiler, git, and a checkout of the core
at the pin `meta/CORE_PIN` names, one line, the tag and the full sha
it resolves to. It compiles the core's libgb and cli layer from that
checkout, with the registry the core's codegen writes for this tree
(gabbro-passive's pattern; the core's ADR 0014):

```sh
read -r tag sha < meta/CORE_PIN             # the pin's tag and its sha
git clone https://github.com/gabbro-ca/gabbro.git build-core
git -C build-core checkout "$sha"           # the core at the pin
make core-pin                               # the checkout is at the pin
make                                        # build/gbactive, a link per tool
make test                                   # every tool against its spec
make examples                               # every tool.toml example
make exampleflows                           # every flow under examples/
```

`make CORE=<path>` takes another core checkout; `make test` says so
when it is not at the pin. `make test` and `make examples` also build
the core's own tools in that checkout and link them into `build/`,
since the tests and the examples make their inputs with them. On a
Mac with Anaconda's base first on PATH, put `/usr/bin` first for the
build, as the core's README says.

The build uses OpenMP when the compiler has it (the core's probe, with
homebrew's libomp on a Mac) and says so in one line, `openmp: on ...`;
without it the tools run on one thread. `make OPENMP=n` turns it off,
`LIBOMP=<dir>` names where to look for libomp, and a change needs
`make clean` first.

The python package (`pip install -e .`, python 3.11 or newer) holds
the modules of the python-backed tools (`delaytime`). It depends on
numpy and on the core at the pinned sha, over git, until the core
publishes a wheel. A python-backed tool run from `build/` finds this
tree's package above the binary; the core's comes from that install,
or from `PYTHONPATH=<core>/python`, which `make test` and
`make examples` set to the checkout at the pin.

## How this repo relates to the core

- **The core is pinned**, at the tag named in `meta/CORE_PIN`, both
  as the python dependency in `pyproject.toml` (at the pinned sha)
  and as the checkout this repo's ci runs gates from. The pin is
  bumped deliberately, never floated (ADR 0014).
- **The core is the tooling's single home.** No script in this tree
  is a copy of a core script; ci checks out the core at the pin into
  `build-core/` and runs the core's gates against this tree with
  their `--root` argument.

## Clean room

The core's `CLEANROOM.md` binds this repository identically, and
`CLEANROOM.md` here adds this sibling's rules: the methods from the
literature, the formats from their published standards, and survey
data never committed.

## License

Apache-2.0 for code (`LICENSE`), CC-BY-4.0 for documentation
(`LICENSE-docs`), the same split as the core. The copyright holders
are named in `AUTHORS`.
