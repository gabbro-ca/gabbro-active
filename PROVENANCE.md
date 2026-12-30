# Provenance log, gabbro-active

Updated 2026-12-29 21:37 MST

Running record of every external source consulted, per module, for
this repository. Updated in the same PR as the code that consulted
it. See `CLEANROOM.md` here and the core's `CLEANROOM.md` sect. 2
for the permitted sources.

Format per entry, the core's:

```
### <module or file path>
- source:      <paper / spec / standard / repo (with license)>
- consulted:   <YYYY-MM-DD>
- by:          <contributor>
- what:        <what fact or method was extracted>
- copied?:     <no; or "yes, verbatim, under <license>, at path X">
```

The log starts 2026-12-19, the day the repository was scaffolded
(the core's ADR 0080).

---

### tools/fbtime/, docs/specs/first-arrival-tomography-v1.md sect. 1 and 2
- source:      Sethian, J. A., 1996, A fast marching level set method
               for monotonically advancing fronts: Proceedings of the
               National Academy of Sciences, 93, no. 4, 1591-1595;
               Sethian, J. A., 1999, Level Set Methods and Fast Marching
               Methods, second edition: Cambridge University Press (the
               second-order upwind stencil); the core's
               tools/ttfield/ttfield_core.h (the project's own,
               Apache-2.0)
- consulted:   2026-12-27
- by:          Aaron Girard
- what:        fast marching: nodes accepted in the order of their
               times from a heap, the narrow band updated from each,
               the upwind quadratic of the eikonal on the accepted
               neighbours, second order along an axis where the two
               nodes behind are accepted; from the core's ttfield, its
               march (heap, flags, the update of the nodes two steps
               on), its straight-ray start of 24 midpoints and its
               fill of the air from the ground below, on two axes
- copied?:     no; ttfield's march rewritten for two axes, with a start
               of accepted nodes in place of its level set

### tools/fbtime/fa_surf.c, docs/specs/first-arrival-tomography-v1.md sect. 9
- source:      gabbro-active's fbtomo, draft PR #17 (its branch
               fb-tomography, tools/fbtomo/main.c, read_surface; the
               project's own, Apache-2.0)
- consulted:   2026-12-29
- by:          Aaron Girard (read for the forms of its topo=)
- what:        the geometry station table as a surface: n1 = 6, s in
               column 3 and z in column 2, the points of finite s and
               z sorted by s with repeats of s dropped, and the line
               from the four keys line_x0, line_y0, line_ux and line_uy
               when all are present
- copied?:     no; the reader written for this repository's surface=,
               the first row of each s kept and two points or more,
               the n1 = 2 form's rules unchanged. The surface as a
               depth per column, the band above the first ground nodes
               and the fill that rises at the column's own upwind
               difference (sect. 9) are the project's own

### tools/fbtime/fa_paths.c, docs/specs/first-arrival-tomography-v1.md sect. 10
- source:      Moser, T. J., 1991, Shortest path calculation of seismic
               rays: Geophysics, 56, no. 1, 59-67,
               doi:10.1190/1.1442958 (checked on Crossref 2026-12-29, by
               title and by DOI); gabbro-active's fbtomo, draft PR #17
               (its branch fb-tomography, tools/fbtomo/rays.c; the
               project's own, Apache-2.0)
- consulted:   2026-12-29
- by:          Aaron Girard
- what:        from the paper, the method: first-arrival times as the
               shortest paths of a graph of nodes joined by straight
               edges, by Dijkstra's algorithm, and a ray as its path;
               from rays.c, the primitive offsets of a star one way
               (dj from 0 to star, di from -star to star, gcd 1, dj = 0
               only for di = 1), each used both ways with its time
               kept at the node it starts from, the joins of a point
               off the nodes to those within star spacings, the
               receiver read at its best join or the direct segment,
               and the walk of a path back through the predecessors
- copied?:     no; rewritten onto the march's node grid: an edge's time
               is its length times the mean slowness of 24 midpoints
               read as the march's start reads them, taken only when
               they are all at or below the surface and none is in a
               pocket of air by the rays' nearest-node rule, where
               rays.c's edges ran on cells of constant slowness and took
               the faster cell on a boundary; the heap holds each node
               once and orders ties by node; each path's row is the
               exact derivative of its time

### tools/fbtime/fa_core.c fa_adjoint, docs/specs/first-arrival-tomography-v1.md sect. 4
- source:      Leung, S., and Qian, J., 2006, An adjoint state method
               for three-dimensional transmission traveltime tomography
               using first-arrivals: Communications in Mathematical
               Sciences, 4, no. 1, 249-266,
               doi:10.4310/CMS.2006.v4.n1.a10
- consulted:   2026-12-27
- by:          Aaron Girard
- what:        the adjoint-state idea: the gradient of a misfit over
               all of a source's first arrivals by one solve backwards
               per source, in place of a Frechet row per pick. the
               solve here is not the paper's: it is the discrete march
               of sect. 2 (this repository's own) differentiated update
               by update and walked back in its order of acceptance,
               through its fill of the air and its straight-ray start
- copied?:     no; nothing taken from the paper but the idea

### tools/statics/, docs/specs/refraction-statics-v1.md sect. 5
- source:      Lawton, D. C., 1989, Computation of refraction static
               corrections using first-break traveltime differences:
               Geophysics, 54, 1289-1296; Cox, M., 1999, Static
               Corrections for Seismic Reflection Surveys, SEG
- consulted:   2026-12-19
- by:          Aaron Girard
- what:        the weathered layer's thickness from its delay time,
               D V1 V2 / sqrt(V2^2 - V1^2), and a station's static to a
               datum through it, -(h / V1 + (E - h - Ed) / Vr), with a
               flat or a floating datum; the SEG-Y scalars of the
               coordinates and elevations from the core's
               docs/specs/segy-v1.md
- copied?:     no

### tools/plusminus/, docs/specs/refraction-statics-v1.md sect. 4
- source:      Hagedoorn, J. G., 1959, The plus-minus method of
               interpreting seismic refraction sections: Geophysical
               Prospecting, 7, 158-182
- consulted:   2026-12-19
- by:          Aaron Girard
- what:        the plus time of two reciprocal shots at a receiver
               between them, twice its delay time, and the minus time,
               whose slope along the line is twice the refractor's
               slowness
- copied?:     no

### tools/directvel/, docs/specs/refraction-statics-v1.md sect. 3
- source:      Huber, P. J., 1964, Robust estimation of a location
               parameter: Annals of Mathematical Statistics, 35, 73-101
- consulted:   2026-12-19
- by:          Aaron Girard
- what:        the weights of the reweighted least squares, 1 within
               the width and the width over the residual beyond, which
               the core's delaytime applies as their square roots to
               the rows
- copied?:     no

### python/gabbro_active/delaytime.py, tools/delaytime/ (moved from the core, 2026-12-19)
- source:      Hagedoorn, J. G., 1959, The plus-minus method of
               interpreting seismic refraction sections: Geophysical
               Prospecting, 7, 158-182; Palmer, D., 1986, Refraction
               Seismics, Geophysical Press; Lawton, D. C., 1989,
               Computation of refraction static corrections using
               first-break traveltime differences: Geophysics, 54,
               1289-1296; Huber, P. J., 1964, Annals of Mathematical
               Statistics, 35, 73-101
- consulted:   2026-12-18, for the core's delaytime (the core's #568)
- by:          Aaron Girard
- what:        each pick as two delay times and the integral of the
               refractor's slowness between source and receiver, the
               least-squares form of the plus-minus method; the depth
               D V1 V2 / sqrt(V2^2 - V1^2); Huber's weights
- copied?:     no; the module, tool.toml and tests moved from the core
               unchanged but for the package they import from

## The tools, by their headers

Added 2026-12-19 16:36 MST, after the core's list of the same name (the core's
`PROVENANCE.md`). Each line quotes the tool's own header, its
`Provenance:` claim and any `Algorithm:` line word for word, and names
the references its tool.toml cites by first author and year. The
core's `scripts/check_citations.py --root .` holds header, tool.toml
and this list to each other in ci.

- `tools/picktable/`: its header reads `Provenance: original work`; its tool.toml cites no reference: it implements no published method.
- `tools/delaytime/`: its header reads `Provenance: original work`; its tool.toml cites Hagedoorn (1959); Palmer (1986); Lawton (1989); Huber (1964).
- `tools/directvel/`: its header reads `Provenance: original work` and `Algorithm: Huber (1964), Annals of Mathematical Statistics 35:73-101, the weights of the reweighted least squares.`; its tool.toml cites Huber (1964).
- `tools/plusminus/`: its header reads `Provenance: original work` and `Algorithm: Hagedoorn (1959), Geophysical Prospecting 7:158-182, the plus and minus times of reciprocal shots.`; its tool.toml cites Hagedoorn (1959).
- `tools/statics/`: its header reads `Provenance: original work` and `Algorithm: Lawton (1989), Geophysics 54:1289-1296, and Cox (1999), Static Corrections for Seismic Reflection Surveys, SEG: the weathered layer's thickness from its delay time and the static to a datum through it.`; its tool.toml cites Lawton (1989); Cox (1999).
- `tools/fbtime/`: its header reads `Provenance: original work` and `Algorithm: after the core's ttfield, its march in two dimensions; fast marching after Sethian (1996), Proceedings of the National Academy of Sciences 93(4):1591-1595, doi:10.1073/pnas.93.4.1591, with the second-order upwind stencil of Sethian (1999), Level Set Methods and Fast Marching Methods, Cambridge University Press; the discrete adjoint of the march after the adjoint-state method of Leung and Qian (2006), Communications in Mathematical Sciences 4(1):249-266, doi:10.4310/CMS.2006.v4.n1.a10.` and `Algorithm: shortest paths after Moser (1991), Geophysics 56(1):59-67, doi:10.1190/1.1442958, on the nodes of the march's grid; the offsets, the joins of a point off the nodes and the walk of a path ported from this repository's earlier fbtomo, PR #17.`; its tool.toml cites Sethian (1996); Sethian (1999); Leung and Qian (2006); Moser (1991).
