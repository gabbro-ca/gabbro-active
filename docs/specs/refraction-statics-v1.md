# Refraction statics, v1

Updated 2026-12-19 16:31 MST

The steps of a 2-D land line from first breaks to statics applied
(the core's issue #520 and ADR 0080). The core picks the first
breaks (`fbpick`), fills the geometry (`geometry`) and applies a
shift per trace (`timeshift`); this sibling holds the steps between
them. Each section is a tool's specification: its rule, its reference
case and its tolerance, written before its code.

## 1. The pick table

Every tool here that reads first breaks reads one table: a row per
pick, n1 = 4 (the source's position along the line `xs`, the
receiver's `xr`, the distance between them, the time) or n1 = 3 (the
distance taken as |xr - xs|), metres and seconds, float or double.
It is the input `delaytime` has always read, so a table made once
serves the delay-time model, the direct wave's velocity and the
plus-minus check alike. Positions are along the line, not map
coordinates: `geometry` gives each station's `s`, and a flow that
stacks shots before picking gives each stack's mean source position.

## 2. picktable: first breaks joined to the geometry

`fbpick` writes a time per trace (row 1 of n1 = 3; zero where no
pick is kept), with no positions. `picktable` joins those times to
the positions and keeps the picks a later step needs:

- `xs=`, one value per gather (the indices beyond axis 2) or one per
  trace; `xr=`, one per trace or one per trace of a gather (a fixed
  spread, the same in every gather); `dist=`, one per trace, or
  |xr - xs| when it is not given.
- A trace is kept when its time is finite and above zero, its
  positions and distance are finite, and dmin= <= distance <= dmax=
  (dmax= unbounded unless given): the direct wave at near offsets, or
  the head wave beyond the crossover.
- The output is the pick table of sect. 1, n1 = 4, a row per kept
  pick in the input's trace order, `picktable_columns="xs,xr,dist,time"`,
  double when the picks are double and float otherwise. One line on
  stderr counts the traces, the picks kept, those with no pick and
  those outside the distances.
- No pick kept is refused (none=refuse, the default), or written as a
  table of no rows (none=empty), as the core's `stalta` and
  `pickphase` do, so a flow over many gathers does not stop at an
  empty one.
- Refused before anything is written: a size of `xs=`, `xr=` or
  `dist=` that fits no reading above, naming the sizes each could
  take; dmax= below dmin=; a type other than float or double.

**Reference case and tolerance.** Random picks with a share of zero
times, positions given each way (per gather and per trace for xs=,
per trace and per spread for xr=, dist= given and not), against a
numpy statement of the same selection: the same rows in the same
order, exact for double and to float's rounding of the inputs for
float. A table of no rows under none=empty, and each refusal by its
line, before the output exists.
