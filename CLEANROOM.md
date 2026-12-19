# Clean-room contribution policy, gabbro-active

Updated 2026-12-19 08:40 MST

This repository is a sibling of the core, `gabbro-ca/gabbro` (ADR
0014), and **the core's `CLEANROOM.md` binds here in full**, at the
tag `meta/CORE_PIN` names. It is not copied here, so the two
cannot drift: where this file and the core's differ, the core's
governs, and a gate message that cites "CLEANROOM.md sect. N" (the
provenance gate prints one) means the core's section. Read it
before contributing. These rules bind every contributor and any
agentic tool operating in this repository.

## 1. The core's rules, in brief

- Never fetch, open, or read Madagascar source, its wiki, selfdoc
  HTML, or reference manual. Running an installed binary as a black
  box on data you own is fact-finding, not copying, and so is
  reading its `--help` output to learn a parameter's name, type and
  default; none of its text is copied, and a meaning is written in
  our own words. Both hold as long as the GPL-licensed code itself
  is never touched (the core's `CLEANROOM.md` sect. 2).
- No code from a GPL, LGPL, AGPL, or other copyleft project in any
  source file here.
- Permitted sources: published papers, textbooks, and standards
  (cite them); Seismic Un*x source through the core's vendoring
  gate; the permissive licenses the core lists; CC-BY-4.0 with the
  core's ADR 0017 qualifications.
- Every source file carries the SPDX licence and copyright lines
  and one of the three `Provenance:` forms. ci runs the core's own
  gate against this tree (`check_provenance.py --root .`).
- DCO sign-off (`git commit -s`) on every commit.
- If you have read Madagascar source code in the last 12 months,
  do not contribute kernel code here, and say so in your PR.
- When in doubt, stop and ask a maintainer.

## 2. What the sibling adds

From the core's ADR 0080, where this sibling is set out:

- **The literature first.** The refraction methods come from their
  papers (the plus-minus method of Hagedoorn 1959, the generalized
  reciprocal method of Palmer 1980, the delay-time methods after
  Lawton 1989), cited in each tool's manual and in `PROVENANCE.md`.
- **The formats from their published standards** (SEG-Y rev 1 and
  2.0, SEG-D), read by the core's readers; never from another
  package's code.
- **Survey data are never committed.** Fixtures in this repository
  are synthetic, with closed-form or independently computed answers;
  nothing from a client's survey (its data, names, places or
  numbers) goes into a commit, test, example, doc, issue or pull
  request.

## 3. The records kept here

- **`PROVENANCE.md`** in this repository records every external
  source consulted for its code and documents, per module, in the
  same PR as the work that consulted it. The core's log covers the
  core; this one covers what lives here.
- **Vendored code** would be under this repository's own
  `third_party/`, through the core's vendoring gate and `NOTICE`.
  None exists. Code the core vendors (its PocketFFT) is compiled
  from the core checkout at the pin, never copied into this tree.
