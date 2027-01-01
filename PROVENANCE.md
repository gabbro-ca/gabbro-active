# Provenance log, gabbro-active

Updated 2026-12-30 15:41 MST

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
- by:          Aaron Girard (the references' metadata checked against
               Crossref, 2026-12-27; the method written from its
               standard description; the core's ttfield read for its
               march, its start and its fill)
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
- by:          Aaron Girard (the paper's metadata checked against
               Crossref, 2026-12-27; the idea written from its standard
               description, the discrete adjoint the project's own)
- what:        the adjoint-state idea: the gradient of a misfit over
               all of a source's first arrivals by one solve backwards
               per source, in place of a Frechet row per pick. the
               solve here is not the paper's: it is the discrete march
               of sect. 2 (this repository's own) differentiated update
               by update and walked back in its order of acceptance,
               through its fill of the air and its straight-ray start
- copied?:     no; nothing taken from the paper but the idea

### tools/fbtomo/, docs/specs/first-arrival-tomography-v1.md sect. 5
- source:      Zelt, C. A., and Barton, P. J., 1998, Three-dimensional
               seismic refraction tomography: A comparison of two
               methods applied to data from the Faeroe Basin: Journal
               of Geophysical Research, 103, no. B4, 7187-7210,
               doi:10.1029/97JB03536; Paige, C. C., and Saunders, M.
               A., 1982, LSQR: An algorithm for sparse linear
               equations and sparse least squares: ACM Transactions on
               Mathematical Software, 8, no. 1, 43-71,
               doi:10.1145/355984.355989; Huber, P. J., 1964, Robust
               estimation of a location parameter: Annals of
               Mathematical Statistics, 35, 73-101; the core's
               python/gabbro/passive/raytomo.py (the project's own,
               Apache-2.0)
- consulted:   2026-12-27 (the references' metadata), 2026-12-28 (raytomo)
- by:          Aaron Girard (the references' metadata checked against
               Crossref, 2026-12-27; the methods written from their
               standard description; the core's raytomo read for its
               CGLS, 2026-12-28)
- what:        regularized first-arrival tomography with the smoothing
               relaxed from strong to weak over the iterations and the
               run stopped where the misfit reaches the picks'
               uncertainty; CGLS, conjugate gradients on the normal
               equations of a least-squares problem; Huber's weights;
               from the core's raytomo, its CGLS on the augmented
               system and its stopping rule
- copied?:     no; raytomo's CGLS rewritten in C, the rest the
               project's own

### tools/fbtime/fa_core.c fa_fresnel_row, tools/fbtomo/, docs/specs/first-arrival-tomography-v1.md sect. 6
- source:      Schuster, G. T., and Quintus-Bosz, A., 1993, Wavepath
               eikonal traveltime inversion: Theory: Geophysics, 58, no.
               9, 1314-1323, doi:10.1190/1.1443514; Watanabe, T.,
               Matsuoka, T., and Ashida, Y., 1999, Seismic traveltime
               tomography using Fresnel volume approach: SEG Technical
               Program Expanded Abstracts 1999, 1402-1405,
               doi:10.1190/1.1820777
- consulted:   2026-12-27 (the references' metadata)
- by:          Aaron Girard (the references' metadata checked against
               Crossref, 2026-12-27; the method written from its
               standard description)
- what:        the Fresnel volume of a first arrival at a frequency f,
               the points whose path from the source through them to the
               receiver is later than the arrival by at most half a
               period, t_s + t_r - t_sr <= 1 / (2 f), from the fields of
               the source and of the receiver (by reciprocity, a march
               from each); a weight 1 - 2 f (t_s + t_r - t_sr) inside it,
               the row scaled to the ray's length
- copied?:     no; the bounding box, its growth, the receivers' fields
               held in chunks and the memory estimate are the project's
               own

### tools/fbtomo/inv.c method=adjoint, docs/specs/first-arrival-tomography-v1.md sect. 7
- source:      Leung, S., and Qian, J., 2006, An adjoint state method
               for three-dimensional transmission traveltime tomography
               using first-arrivals: Communications in Mathematical
               Sciences, 4, no. 1, 249-266,
               doi:10.4310/CMS.2006.v4.n1.a10; Taillandier, C., Noble,
               M., Chauris, H., and Calandra, H., 2009, First-arrival
               traveltime tomography based on the adjoint-state method:
               Geophysics, 74, no. 6, WCB1-WCB10, doi:10.1190/1.3250266;
               Nocedal, J., 1980, Updating quasi-Newton matrices with
               limited storage: Mathematics of Computation, 35, no. 151,
               773-782, doi:10.1090/S0025-5718-1980-0572855-7; Liu, D.
               C., and Nocedal, J., 1989, On the limited memory BFGS
               method for large scale optimization: Mathematical
               Programming, 45, no. 1-3, 503-528,
               doi:10.1007/BF01589116; Armijo, L., 1966, Minimization of
               functions having Lipschitz continuous first partial
               derivatives: Pacific Journal of Mathematics, 16, no. 1,
               1-3, doi:10.2140/pjm.1966.16.1
- consulted:   2026-12-27 (the references' metadata), 2026-12-28
               (Nocedal's, Liu and Nocedal's and Armijo's)
- by:          Aaron Girard (the references' metadata checked against
               Crossref, 2026-12-27 and 2026-12-28; the methods written
               from their standard description)
- what:        first-arrival tomography by the adjoint state: the
               gradient of the misfit over all of a source's picks by
               one solve backwards per source, with no rays, and the
               model stepped down that gradient by a line search; here
               the solve is sect. 4's discrete adjoint of the march
               (this repository's own), and the steps those of a
               quasi-Newton method of limited memory, L-BFGS, the
               two-loop recursion of Nocedal and of Liu and Nocedal
               over the last five steps and changes of gradient, with
               a backtracking line search of sufficient decrease,
               Armijo's test
- copied?:     no; the objective is sect. 5's, the per-source gradients
               summed in source order, the bounds, the reset at each
               lambda and the stopping rule are the project's own

### tools/fbtomo/inv.c fi_direct_lines, docs/specs/first-arrival-tomography-v1.md sect. 5 (the start)
- source:      Schwarz, G., 1978, Estimating the dimension of a model:
               The Annals of Statistics, 6, no. 2, 461-464,
               doi:10.1214/aos/1176344136
- consulted:   2026-12-28 (the reference's metadata)
- by:          Aaron Girard (the reference's metadata checked against
               Crossref, 2026-12-28; the criterion written from its
               standard description)
- what:        Schwarz's criterion for choosing between two models,
               for Gaussian errors of a variance not known: the model
               of k more parameters is taken when n times the log of
               the ratio of the residual sums of squares is above k ln
               n; here the two-line fit (two more parameters, the
               intercept and the break) against the joint gradient fit
- copied?:     no; the two-line fit of the direct waves and the
               intercept time are textbook, and the fits, the margin on
               the intercept and the use of the criterion for the start
               are the project's own

### tools/fbtomo/trust.c, tools/fbtime/fa_core.c fa_grad, docs/specs/first-arrival-tomography-v1.md sect. 8
- source:      Blackman, D., and Vigna, S., 2021, Scrambled linear
               pseudorandom number generators: ACM Transactions on
               Mathematical Software, 47, no. 4, 1-32,
               doi:10.1145/3460772; Steele, G. L., Lea, D., and Flood,
               C. H., 2014, Fast splittable pseudorandom number
               generators: Proceedings of the 2014 ACM International
               Conference on Object Oriented Programming Systems
               Languages & Applications, 453-472,
               doi:10.1145/2660193.2660195; Box, G. E. P., and Muller,
               M. E., 1958, A note on the generation of random normal
               deviates: Annals of Mathematical Statistics, 29, no. 2,
               610-611, doi:10.1214/aoms/1177706645
- consulted:   2026-12-28 (the references' metadata, through Crossref)
- by:          Aaron Girard (the references' metadata checked against
               Crossref, 2026-12-28; the algorithms written from their
               published definitions as known, with no code consulted,
               and the generator checked against a second writing in
               Python)
- what:        xoshiro256**, a generator of four 64-bit words with a
               scrambled output, from Blackman and Vigna; its state
               filled by the fixed-increment form of SplitMix, a 64-bit
               counter moved on by the golden-ratio constant and mixed,
               after Steele, Lea and Flood (the mixing constants written
               out in sect. 8); two uniforms to two normals by Box and
               Muller's transform
- copied?:     no; the ensemble of perturbed starts and picks, the
               perturbation, the checkerboard and its recovery's window,
               the direction sectors, the mask's rules and their
               defaults are the project's own

### tools/fbtomo/ solver=paths, docs/specs/first-arrival-tomography-v1.md sect. 10
- source:      Moser, T. J., 1991, Shortest path calculation of seismic
               rays: Geophysics, 56, no. 1, 59-67,
               doi:10.1190/1.1442958 (checked on Crossref 2026-12-29, by
               title and by DOI, for fbtime's paths), by way of
               tools/fbtime/fa_paths.{h,c}, this repository's own
- consulted:   2026-12-29
- by:          Aaron Girard
- what:        no new method: every forward of the inversion, its
               members', the checkerboard's and the coverage's, by
               fbtime's shortest paths in place of the march, each ray
               its path, the edges made once for each model and their
               table's arrays kept for the next
- copied?:     no

### tools/fbtomo/ refractor= and choose=, docs/specs/first-arrival-tomography-v1.md sect. 11
- source:      Hansen, P. C., 1992, Analysis of discrete ill-posed
               problems by means of the L-curve: SIAM Review, 34, no. 4,
               561-580, doi:10.1137/1034115 (checked on Crossref
               2026-12-30 00:44 MST, by title and by DOI);
               gabbro-active's fbtomo, draft PR #17 (its branch
               fb-tomography, tools/fbtomo/main.c: usable_nodes, the
               refractor start and corner_of; the project's own,
               Apache-2.0)
- consulted:   2026-12-30
- by:          Aaron Girard
- what:        from the paper, the L-curve: the misfit's norm against
               the roughness's norm on log axes over the weight, its
               corner the weight that balances them; from fbtomo's
               main.c, the fill of a refractor node with no depth or no
               v2 above v1 by a linear blend of its usable neighbours,
               held at the ends, the two-layer start (v1 above the
               depth below the surface, v2 below, linear in x between
               the nodes and held beyond), the ladder of weights from
               the smoothest down, each from the model before it, and
               the corner as the interior point of greatest signed
               curvature through its two neighbours, -2 (a x b) / (|a|
               |b| |c|), the middle point when none is computed
- copied?:     no; ported: the refractor's fill (inv.c
               fi_refractor_fill) follows usable_nodes closely, the
               project's own Apache-2.0 code, and the start, the ladder
               and the corner are rewritten for this tool's coarse
               nodes of slowness and its weight lambda: the misfit is
               sqrt(N chi2) without Huber's weights and the roughness
               the norm lambda multiplies (sect. 5), the points taken
               at their logs with no offset (fbtomo added 1e-12 and
               1e-3), a point not finite left out; each rung keeps the
               inversion's step control and runs to niter= with no stop
               at chi2 1; the smoothest rung of chi2 at most 1
               (choose=chi) is fbtomo's rule too. The pick table of
               n1 = 3 is delaytime's form, read by
               tools/fbtime/fa_picks.c

### tools/fbtomo/ agree=, full= and jvsout=, docs/specs/first-arrival-tomography-v1.md sect. 12
- source:      gabbro-active's fbtomo, draft PR #17 (its branch
               fb-tomography, tools/fbtomo/main.c: the agree= check,
               the fill of full= and the rows of jvsout=; the
               project's own, Apache-2.0); the core's
               docs/specs/joint-vs-v1.md sect. 4 (jointvs' data and
               cells tables) and gabbro-wave's acoustic2d and elastic2d
               manuals and model reader (their model's layout), both
               the project's own
- consulted:   2026-12-30
- by:          Aaron Girard
- what:        no published method. From fbtomo's main.c: agree='s
               rule, a cell left out where the other run's value is not
               above 0 or the two differ by more than maxdiff times
               their mean; the fill of full=, each air cell the ground
               value below it, scanned up each column; and jvsout='s
               rows, the ground cells within jvsx along the line and
               jvswin in depth below the surface of a cell's place
               (x - line_x0) line_ux + (y - line_y0) line_uy, a row
               where one or more and half or more are kept, its value
               their mean and its sigma the larger of 0.05 and their
               mean spread, or 0.1 without an ensemble, written (0,
               value, sigma, 4, 0, cell, depth). From the core's spec,
               jointvs' table and cells forms; from gabbro-wave's, a
               model of depth down axis 1, positive and finite, float
- copied?:     no; ported to this tool's nodes, mask and axes:
               agree= is a rule of the mask of sect. 8, counted on its
               line, its grid checked before any inversion and with o1
               and top_elevation, where fbtomo checked it after the run
               and not o1; full= is the ensemble's mean on the grid's
               nodes, written as float for the wave tools whatever the
               table's type; jvsout='s window is of nodes, their depth
               below the profile at each column, each bound a spacing's
               1e-9 wider, at most 32 depths with more refused, and each
               option refused without the one it serves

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
- `tools/fbtime/`: its header reads `Provenance: original work` and `Algorithm: after the core's ttfield, its march in two dimensions; fast marching after Sethian (1996), Proceedings of the National Academy of Sciences 93(4):1591-1595, doi:10.1073/pnas.93.4.1591, with the second-order upwind stencil of Sethian (1999), Level Set Methods and Fast Marching Methods, Cambridge University Press; the discrete adjoint of the march after the adjoint-state method of Leung and Qian (2006), Communications in Mathematical Sciences 4(1):249-266, doi:10.4310/CMS.2006.v4.n1.a10; rays widened to their Fresnel volumes after Schuster and Quintus-Bosz (1993), Geophysics 58(9):1314-1323, doi:10.1190/1.1443514, and Watanabe, Matsuoka and Ashida (1999), SEG Technical Program Expanded Abstracts 1999, 1402-1405, doi:10.1190/1.1820777.` and `Algorithm: shortest paths after Moser (1991), Geophysics 56(1):59-67, doi:10.1190/1.1442958, on the nodes of the march's grid; the offsets, the joins of a point off the nodes and the walk of a path ported from this repository's earlier fbtomo, PR #17.`; its tool.toml cites Sethian (1996); Sethian (1999); Leung and Qian (2006); Schuster and Quintus-Bosz (1993); Watanabe, Matsuoka and Ashida (1999); Moser (1991).
- `tools/fbtomo/`: its header reads `Provenance: original work` and `Algorithm: regularized first-arrival tomography after Zelt and Barton (1998), Journal of Geophysical Research 103(B4):7187-7210, doi:10.1029/97JB03536, the smoothing relaxed from strong to weak; CGLS on the augmented system after the core's raytomo, the solver after Paige and Saunders (1982), ACM Transactions on Mathematical Software 8(1):43-71, doi:10.1145/355984.355989; the weights of outlying picks after Huber (1964), Annals of Mathematical Statistics 35:73-101; rays widened to their Fresnel volumes after Schuster and Quintus-Bosz (1993), Geophysics 58(9):1314-1323, doi:10.1190/1.1443514, and Watanabe, Matsuoka and Ashida (1999), SEG Technical Program Expanded Abstracts 1999, 1402-1405, doi:10.1190/1.1820777; the gradient by the adjoint state of the march after Leung and Qian (2006), Communications in Mathematical Sciences 4(1):249-266, doi:10.4310/CMS.2006.v4.n1.a10, and Taillandier, Noble, Chauris and Calandra (2009), Geophysics 74(6):WCB1-WCB10, doi:10.1190/1.3250266, minimized by a quasi-Newton method of limited memory, the two-loop recursion of Nocedal (1980), Mathematics of Computation 35(151):773-782, doi:10.1090/S0025-5718-1980-0572855-7, and Liu and Nocedal (1989), Mathematical Programming 45(1-3):503-528, doi:10.1007/BF01589116, with the line search of sufficient decrease of Armijo (1966), Pacific Journal of Mathematics 16(1):1-3, doi:10.2140/pjm.1966.16.1; the start's top layer taken as shown by the criterion of Schwarz (1978), The Annals of Statistics 6(2):461-464, doi:10.1214/aos/1176344136; the weight at the L-curve's corner after Hansen (1992), SIAM Review 34(4):561-580, doi:10.1137/1034115, its rule and the fill of the refractor's nodes ported from this repository's earlier fbtomo, PR #17.`, and trust.c and trust.h's `Algorithm: random numbers by the xoshiro256** generator of Blackman and Vigna (2021), ACM Transactions on Mathematical Software 47(4):1-32, doi:10.1145/3460772, its state filled by the fixed-increment generator after Steele, Lea and Flood (2014), OOPSLA 2014, 453-472, doi:10.1145/2660193.2660195, and its normals by the transform of Box and Muller (1958), Annals of Mathematical Statistics 29(2):610-611, doi:10.1214/aoms/1177706645.`; its tool.toml cites Zelt and Barton (1998); Paige and Saunders (1982); Huber (1964); Schuster and Quintus-Bosz (1993); Watanabe, Matsuoka and Ashida (1999); Leung and Qian (2006); Taillandier, Noble, Chauris and Calandra (2009); Blackman and Vigna (2021); Steele, Lea and Flood (2014); Box and Muller (1958); Schwarz (1978); Nocedal (1980); Liu and Nocedal (1989); Armijo (1966); Moser (1991); Hansen (1992).
