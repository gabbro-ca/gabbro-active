# gabbro-active

Updated 2026-12-19 17:13 MST

Active-source processing for gabbro: the near surface and refraction
statics, as a 1.x sibling of the core,
[gabbro](https://github.com/gabbro-ca/gabbro) (the core's ADR 0080).
The family's focus is passive; this sibling holds the few steps only
active surveys need, and 1.0's promise, a passive and continuous
processing framework, is unchanged.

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

From the core's ADR 0080 and issue #520 (refraction statics):

- here: the first breaks joined to the geometry (`picktable`), the
  direct wave's velocity (`directvel`), the delay-time model of a
  refractor (`delaytime`, moved from the core), the plus-minus check
  (`plusminus`), and source and receiver statics to a datum
  (`statics`);
- in the core: first-break picking (`fbpick`), a per-trace time shift
  from a table or a header, `geometry`, and the SEG-Y and SEG-D
  readers, since they serve passive records too.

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
