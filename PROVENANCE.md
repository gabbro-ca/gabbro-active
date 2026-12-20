# Provenance log, gabbro-active

Updated 2026-12-19 17:18 MST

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
