# Provenance log, gabbro-active

Updated 2026-12-19 16:36 MST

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

No entries: no external source has been consulted for the code here.

## The tools, by their headers

Added 2026-12-19 16:36 MST, after the core's list of the same name (the core's
`PROVENANCE.md`). Each line quotes the tool's own header, its
`Provenance:` claim and any `Algorithm:` line word for word, and names
the references its tool.toml cites by first author and year. The
core's `scripts/check_citations.py --root .` holds header, tool.toml
and this list to each other in ci.

- `tools/picktable/`: its header reads `Provenance: original work`; its tool.toml cites no reference: it implements no published method.
