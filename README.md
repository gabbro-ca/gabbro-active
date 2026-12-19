# gabbro-active

Updated 2026-12-19 08:40 MST

Active-source processing for gabbro: the near surface and refraction
statics, as a 1.x sibling of the core,
[gabbro](https://github.com/gabbro-ca/gabbro) (the core's ADR 0080).
The family's focus is passive; this sibling holds the few steps only
active surveys need, and 1.0's promise, a passive and continuous
processing framework, is unchanged.

**Status: scaffolded 2026-12-19, nothing built.** The repository
holds the core pin, the ci that runs the core's gates against this
tree, and a stub python package. No tool exists yet.

## What lives here, and what stays in the core

From the core's ADR 0080 and issue #520 (refraction statics):

- here: the delay-time model of a refractor (`delaytime`, moved from
  the core as the first tool), the direct wave's velocity, the
  plus-minus check, and source and receiver statics to a datum;
- in the core: first-break picking (`fbpick`), a per-trace time shift
  from a table or a header, `geometry`, and the SEG-Y and SEG-D
  readers, since they serve passive records too.

## Building

Nothing builds yet. The checks need make, git, and a checkout of the
core at the pin `meta/CORE_PIN` names, one line, the tag and the full
sha it resolves to:

```sh
read -r tag sha < meta/CORE_PIN                 # the pin's tag and its sha
git clone https://github.com/gabbro-ca/gabbro.git ../gabbro
git -C ../gabbro checkout "$tag"                # the core at the pin
make core-pin CORE=../gabbro                    # the checkout is at the pin's sha
```

The python package (`pip install -e .`, python 3.11 or newer) is a
stub: it carries the version and nothing else. Its one dependency is
the core at the pinned sha, over git, until the core publishes a
wheel.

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
