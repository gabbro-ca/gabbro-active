# Refraction statics on a 2-D land line

Updated 2026-12-19 17:11 MST

The chain of the core's issue #520, end to end under the flow engine:
first breaks, the near-surface model, source and receiver statics to a
flat datum, and the statics applied. The line is synthetic, so the
true statics are known, and `check.py` holds the chain to them.

## Run it

From this directory, with `gb`, the core's tools and this repository's
tools on `PATH` (the [index](../README.md) says how):

```sh
gb plan --tree      # what would run, and why
gb run              # make every output, about a second
python3 check.py    # hold the outputs to the claims below
gb repro            # rerun apart and compare every output bit for bit
```

Every number is in `CFG` at the top of `flow.py`; `check.py` reads its
answers from there too.

## The line

- 240 stations 5 m apart on a line at 20 degrees from east; 15 shots,
  one at every eighth station of the middle half, each into a split
  spread of 60 receivers a side that rolls along with it, so every
  gather has the same offsets.
- The surface elevation, the weathered layer's thickness (15 to 25 m)
  and its velocity V1 (700 to 800 m/s) vary along the line, over a
  refractor at 2400 m/s.
- Each trace holds the first arrival, the direct wave inside the
  crossover and the head wave beyond it, by the delay-time equation,
  and a reflection from a flat reflector 150 m below the datum through
  vertical paths in the weathered layer, the surface-consistent model
  statics correct; a causal 30 Hz wavelet, records starting 50 ms
  before the shot, and seeded noise.

## The flow

1. Python actions write the stations' and shots' tables, a header
   table as a SEG-Y read would give it, and the gathers.
2. `geometry` fits the line, gives each station its position along it
   and fills the header table; `headermath` and `window` give each
   gather's offsets, each shot's position and each trace's receiver's.
3. `fbpick` picks the direct wave from 5 to 36 m and the head wave
   beyond 80 m; `picktable` joins each set to the positions.
4. `directvel` takes V1 per shot from the direct wave, `delaytime` the
   delay times and V2 from the head wave, and `plusminus` checks those
   delays where reciprocal shots exist.
5. `statics` computes each trace's statics to the datum at 150 m with
   Vr = 2400 m/s, and the core's `timeshift` applies them.

`gb plan --tree` on a fresh copy:

```
flow.py: no binary found for tool 'picktable': looked for gbpicktable in $GB_BIN and on PATH. picktable is not a tool of the core: gb list names those and gb find <word> searches them. a tool of another package is found once that package is built and its tools are on PATH
```

## What check.py asserts

| claim | tolerance | on this line |
|---|---|---|
| V1 of each shot | 3 percent | 1.3 percent at most |
| the sources' statics | 1.5 ms rms, 3.5 ms at most | 0.64 and 1.18 ms |
| the receivers' statics between the outermost shots | 1.5 ms rms, 3.5 ms at most | 0.69 and 1.20 ms |
| the plus-minus delays against delaytime's | 2 ms rms | 1.03 ms |
| the reflection on its hyperbola from the datum after the statics | 1.5 ms rms, 3.5 ms at most | 0.95 and 2.55 ms (69 ms off at the least without them) |
| the reflection's time off its hyperbola is the statics' error | 0.5 ms rms | 0.11 ms |

The tolerances follow from the picks: the head wave's are within about
2 ms rms of the true arrivals, a delay time is an average of many of
them, and a static changes by about 0.7 of its delay's error at these
velocities. Receivers beyond the outermost shots are seen from one
side only, where the delay-time method cannot part a station's delay
from the refractor's slowness, and their statics are off by up to
5.5 ms; the claim leaves them out and says so.
