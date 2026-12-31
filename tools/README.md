# Tools

Updated 2026-12-30 15:28 MST

One directory per tool, each with a `tool.toml`, the same registry
pattern as the core: the toml is the single source of truth and the
core's `scripts/codegen.py` generates the rest (`make gen` writes it,
`make check` holds the committed files to it). Each tool has a
generated manual under [`docs/tools/`](../docs/tools/index.md) and a
section of its spec: [`docs/specs/refraction-statics-v1.md`](../docs/specs/refraction-statics-v1.md)
for the refraction tools, [`docs/specs/first-arrival-tomography-v1.md`](../docs/specs/first-arrival-tomography-v1.md)
for the tomography tools.

| tool | what it does | spec | what the tests hold it to |
|---|---|---|---|
| `delaytime` | a refractor's delay times and velocity along a line from head-wave picks, by regularised least squares; python-backed, moved from the core | the core's ADR 0080 | T1 to T3 and the function test, moved with it |
| `picktable` | the first breaks of `fbpick` joined to the sources' and receivers' positions along the line, as the table of picks the refraction tools read | sect. 2 | K1 to K3: the selection against numpy, a table of no rows, the refusals |
| `directvel` | the direct wave's velocity V1 per source and along the line, from near-offset picks, robust to stray picks | sect. 3 | V1 to V6: the fit against numpy, the robustness, the running median, what is left out, the types, the refusals |
| `plusminus` | delay times and the refractor's velocity by the plus-minus method where reciprocal shots exist, an estimate independent of the delay-time inversion, with how far a model is from it | sect. 4 | M1 to M5: the method exactly, the pairing and medians against numpy, model=, the types, the refusals |
| `statics` | source and receiver statics to a flat or floating datum from the near-surface model, the header table and a replacement velocity, one shift per trace for timeshift | sect. 5 | S1 to S4: the formula in numpy, no weathered layer, the types, the refusals |
| `fbtime` | first-arrival times at the picks of a pick table through a 2-D Vp grid with topography, by fast marching through the ground alone or by shortest paths (solver=), the time field of each source, each pick's ray with its Fréchet row and the coverage per node, and the gradient of a weighted sum of the times by the march's discrete adjoint; its `fa_core.{h,c}` and `fa_paths.{h,c}` are the solvers the tomography tools share | tomography sect. 2 to 4, 9 and 10 | F1 to F8: constant velocity, a gradient and a head wave against their formulas, the order of the march, steep topography with no path through the air, reciprocity, the refusals, the fields and the same bytes at any thread count; R1 to R4: a row's length, the rows against finite differences, the turning depth of a gradient ray, and rays that cannot reach the source; A1 to A3: the adjoint's gradient against finite differences, its homogeneity in slowness, and its contract; Z3: a model hung from top_elevation or from o1 alone, the same times; B1 to B3 and B5 to B8: stations on the surface profile (surface=), the band above the first ground nodes against the analytic static, the grid's own surface the same bytes, a steep flank with no path through the air and no failed ray, the refusals, a station at a vertex of the profile between columns kept, no ray failed from a source deep in the band, and a profile more than a node above the ground and a station above the grid refused; S1 to S10 and S4b: shortest paths, never early and within the bound of their star in a constant medium, a gradient, two layers and a valley against their formulas beside the march, a steep flank with no path through the air and a receiver no path reaches, the same bytes at any thread count, the rows the exact derivative of the times, the refusals, mem='s estimate refused before the edge table is made, a pocket of air gone around by both solvers, and each solver's air the march's fill |

Building them needs a core checkout at the pin (`README.md`,
Building). Every `tool.toml` example runs in ci and prints what it
says it prints (`make examples`).
