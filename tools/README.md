# Tools

Updated 2026-12-19 17:18 MST

One directory per tool, each with a `tool.toml`, the same registry
pattern as the core: the toml is the single source of truth and the
core's `scripts/codegen.py` generates the rest (`make gen` writes it,
`make check` holds the committed files to it). Each tool has a
generated manual under [`docs/tools/`](../docs/tools/index.md) and a
section of [`docs/specs/refraction-statics-v1.md`](../docs/specs/refraction-statics-v1.md).

| tool | what it does | spec | what the tests hold it to |
|---|---|---|---|
| `delaytime` | a refractor's delay times and velocity along a line from head-wave picks, by regularised least squares; python-backed, moved from the core | the core's ADR 0080 | T1 to T3 and the function test, moved with it |
| `picktable` | the first breaks of `fbpick` joined to the sources' and receivers' positions along the line, as the table of picks the refraction tools read | sect. 2 | K1 to K3: the selection against numpy, a table of no rows, the refusals |
| `directvel` | the direct wave's velocity V1 per source and along the line, from near-offset picks, robust to stray picks | sect. 3 | V1 to V6: the fit against numpy, the robustness, the running median, what is left out, the types, the refusals |
| `plusminus` | delay times and the refractor's velocity by the plus-minus method where reciprocal shots exist, an estimate independent of the delay-time inversion, with how far a model is from it | sect. 4 | M1 to M5: the method exactly, the pairing and medians against numpy, model=, the types, the refusals |
| `statics` | source and receiver statics to a flat or floating datum from the near-surface model, the header table and a replacement velocity, one shift per trace for timeshift | sect. 5 | S1 to S4: the formula in numpy, no weathered layer, the types, the refusals |

Building them needs a core checkout at the pin (`README.md`,
Building). Every `tool.toml` example runs in ci and prints what it
says it prints (`make examples`).
