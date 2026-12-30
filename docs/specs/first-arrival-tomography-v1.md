# First-arrival tomography, v1

Updated 2026-12-30 16:42 MST

A Vp grid under a 2-D land line from its first breaks, with how far
it can be trusted. The core picks the first breaks (`fbpick`) and
fills the geometry (`geometry`), and `picktable` joins them into a
pick table; the tools here turn that table into first-arrival times
through a grid and into the grid itself. Each section is a tool's
specification: its rule, its reference case and its tolerance,
written before its code. Sections 1 to 4 are the grid, the pick
table, `fbtime`, its rays and the adjoint of its march; section 5 is
the inversion, `fbtomo`, by rays, section 6 widens those rays to
their Fresnel volumes, section 7 is the inversion by the adjoint
state, section 8 the measures of how far its model can be trusted,
section 9 the stations at their elevation on the line's surface
profile, section 10 the shortest paths beside the march, in `fbtime`
and in every forward of `fbtomo`, section 11 the pick table of three
columns, `fbtomo`'s layered start from `delaytime`'s refractor and its
weight chosen on a ladder, section 12 another run's agreement as a
rule of the mask, the full model for the wave tools and the rows of
refraction for `jointvs`, and section 13 the claims of the second
example, a layered start and agree= on a refractor with a hidden zone.

## 1. The grid and the pick table

**The grid.** Vp in m/s on the nodes of a regular grid: n1 = nz rows
of depth, n2 = nx columns of distance along the line, both in metres,
each spacing above zero, two nodes or more on each axis. Node (iz,
ix) is element ix nz + iz, axis 1 fastest, as an rsf grid lies.
Depth is below the grid's top, the elevation $T$ of the header key
top_elevation (a float, in metres, taken as 0 when the file has no
key): row $k$ is at elevation $T - (o_1 + k\,d_1)$, and a point of
elevation e is at depth $T - e$. A file with no key, whose o1 is minus
the elevation of its top row, therefore reads as it always did. The
tools hang the grids they write from the highest surface of their
columns: o1 = 0 there, and top_elevation is that elevation. `fbtime`
writes the grids it makes (fieldout=, covout=, gradout=) on its
model's own axes and with its top_elevation key when it has one.
o2 is the distance of the first column in the frame of the picks
(`geometry`'s `s`). Any element type is read as double.

**The air rule.** A node is air when its velocity is not finite or at
most air= (0 by default), and the rest is ground. A column's surface
is its first ground node, at depth $o_1 + k\,d_1$ below $T$ for row $k$;
between two columns the surface is linear in x, so a station between
columns whose surface nodes differ by several rows lies on the line
between them. With a profile of the line the surface is the profile
itself, at or above each column's first ground node by at most d1
(sect. 9).
A column with no ground has no surface, nor has an x between it and
its neighbour. Air is never marched, and no slowness of an air node
is read.

**The pick table.** A row per pick, float or double, in one of four
forms:

- n1 = 3: (xs, xr, the time), `delaytime`'s head-pick form, the
  distance |xr - xs| (sect. 11). Both stations are on the surface at
  their x.
- n1 = 4: (xs, xr, the distance, the time), `picktable`'s table. Both
  stations are on the surface at their x.
- n1 = 6: (xs, es, xr, er, the distance, the time), e an elevation in
  metres, up. A NaN elevation puts its station on the surface at its
  x.
- n1 = 7: the n1 = 6 form and the time's uncertainty in seconds,
  which the inversion reads and `fbtime` carries through.

A station is refused when its x is outside the grid's x range, when a
column it lies over has no ground, when its elevation is above the
surface there by more than a billionth of d1 (it is in the air), and
when it lies above the grid's first row (sect. 9) or below its last.
The distance column is carried as it is; the times are computed from
the positions.

## 2. fbtime: first-arrival times through the grid

The forward step: the first-arrival time at every pick of a pick
table (sect. 1), through a grid (sect. 1).

- solver=march, the default, is this section's march; solver=paths
  solves the same picks by the shortest paths of sect. 10.
- The sources are the distinct (xs, depth) of the rows, numbered in
  the order they first appear.
- For each source the times are solved by fast marching (Sethian,
  1996) through the ground alone. Nodes are accepted in the order of
  their times from a heap; each accepted node's neighbours join the
  band or are updated, and at order=2 so are the nodes two steps on,
  which may now take the second-order stencil across it (the march of
  the core's `ttfield`, on two axes). Along each axis $k$ of spacing
  $h_k$ the update takes the earlier accepted neighbour, $\tau_k =
  t_1$ with weight $w_k = 1/h_k^2$, or at order=2, where the node
  beyond it is accepted and no later ($t_2 \le t_1$), $\tau_k =
  \tfrac{1}{3}(4t_1 - t_2)$ with $w_k = \tfrac{9}{4h_k^2}$. It then
  solves $\sum_k w_k (T - \tau_k)^2 = s^2$ upwind: the earlier axis
  alone, $T = \tau_1 + s/\sqrt{w_1}$, when that comes no later than
  the other axis's $\tau_2$, both axes otherwise. A node's time is so
  always its update from every node of its stencil accepted before
  it, and the order of acceptance is kept for the adjoint of the
  march. The second-order stencil is Sethian's (1999).
- The start: each ground node within r0= node spacings of the source
  (r0 times the larger of d1 and d2; 6 by default, at least 1) whose
  segment to the source stays in the ground (each of 24 midpoints at
  or below the surface) takes the segment's length times the mean
  slowness of the 24 midpoints, read bilinearly, an air corner read as
  the first ground node below it and a corner with none dropped. These
  are accepted first, in index order, and flagged as the start for
  the adjoint. A node within r0 whose segment crosses the air is
  skipped and left to the march, so no start time crosses the air:
  this is fbtime's own rule, where the core's `ttfield` gives a node
  behind air the time across it. A source whose start finds no such
  node is refused, naming its row.
- The start is the march's limit near a source, as `ttfield`'s manual
  says of its own: within r0 node spacings a time is the straight
  ray's, whatever lies between, so a sharp change of velocity that
  close to a source is averaged along the line. Beyond it the
  second-order stencil's truncation error, $-\tfrac{h^2}{3}\,t'''$
  with $t''' \sim s/r^2$ near a point source, leaves the times early
  by about $0.35\,h^2 s/r_0$ for $r_0$ in metres, so a start radius
  counted in node spacings makes the march first order in $h$,
  however good the stencil. Measured at r0=3 on the reference cases
  below: 1.45 percent early on the diagonals at 5 to 12 nodes in a
  constant velocity (F1), 0.87 percent in the gradient (F2), 0.42
  percent on swapping source and receiver (F6), and an error ratio of
  0.51 from a 2 m to a 1 m grid (F4), first order. At r0=6 they are
  0.40, 0.30 and 0.17 percent, within their tolerances, and with the
  radius held in metres the ratio is 0.24, second order. The default
  is 6 for that: a start of 15 m on a 2.5 m grid, beyond which the
  error near a source stays under half a percent on flat ground. Give
  less where a sharp change of velocity lies that close to a source.
- **On steep ground** the march is less accurate: its surface is the
  staircase of sect. 1, and the air beside a slope is never marched.
  Measured on F5's hill of 30 degree flanks (2.5 by 0.5 m nodes):
  within -0.03 to +0.04 percent of the shortest path in the ground on
  the far flank; 1.2 to 2.5 percent late on the near flank; and 10.5
  to 12.1 percent above the path in the ground at stations 7 to 14 m
  up the flank from a source at its foot, inside the start's radius
  but behind the air, which the start leaves to the march (F5). With
  the hill's profile as the surface (sect. 9) they are -0.04 to +0.04,
  1.3 to 2.7 and 11.7 to 13.9 percent against the path under the
  profile. On a plane of 45 degrees (1 m nodes, 1000 m/s, the source
  and the stations on it between columns) the times run up to 4.5
  percent above the distance in the ground over v beyond 10 node
  spacings, partly where a station's sample reads the filled air
  between columns. The rays (sect. 3) on a plane rising two nodes a
  column (2.5 by 0.5 m nodes, five sources and ten receivers on it
  between columns): none of 50 failed, and their rows' lengths were
  within 0.19 percent of t v at the median and 1.05 percent at worst.
  So the figures above hold on flat and gently sloping ground, not on
  slopes of 30 degrees and more.
- **The dx rule.** A start that reaches past the crossover $x_c$ of the
  top layer's direct waves gives the times beyond it as straight rays
  through the layer's base, averaged along the line, where the head
  wave arrives first. So r0 dx is to be at most $x_c$, dx at most
  $x_c/6$ at the default r0, and half that for a march within the
  picks' noise. Over a layer of thickness h and
  speed $v_1$ on $v_2$, $x_c = 2h\sqrt{(v_2 + v_1)/(v_2 - v_1)}$, about
  2.9 h for 700 m/s on 2000 m/s. Measured on the example's line
  (examples/vp_tomography, a weathered layer of 5 to 20 m): the truth
  sampled on a 5 m grid misfits picks made on a 1.25 m grid at a chi2
  per pick of 18.7 (3.3 ms late on average), 2.3 on a 2.5 m grid and
  1.15 on a 1.25 m grid. fbtomo takes $x_c$ from its two-line fit of
  the picks and says on stderr when $6\,dx > x_c$, with the dx at most
  $x_c/6$ (sect. 5, "The sizing notes").
- After the march each air node $k$ rows above the first ground node
  $b$ below it takes $t_b + k\,(t_b - t_{b+1})$, the march's own upwind
  difference up the column, when the node under $b$ is ground,
  accepted and earlier than $b$, and $t_b$ otherwise (sect. 9): the
  wave coming up to the air at its own angle, and one along the
  surface no later than $b$, so that the field interpolates up to the
  surface, and to a station above $b$, at the angle of the arrival. A
  node with no time otherwise (no ground below it, ground the march
  cannot reach) takes the field's largest time.
- A station's time is read bilinearly from its source's field, the
  four nodes about it, the point held to the grid.
- The output is the table as it came, with the time column (the
  third for n1 = 3, the fourth for n1 = 4, the sixth for 6 and 7)
  replaced by the computed time: the same n1, type, keys and rows in
  order. fieldout= writes the fields, (n1, n2, the sources) in the
  order the sources first appear, double for a double grid and float
  otherwise, `fbtime_unit="s"`.
- The sources run in parallel, one to a thread at a time; the fields
  are written in source order, so the bytes are the same at any thread
  count. One line on stderr gives the picks, the sources and the
  grid's nodes.
- Refused before anything is written: a station by the rules of sect.
  1; a table of n1 other than 3, 4, 6 or 7; a grid that is not one (an
  axis 3, fewer than two nodes on an axis, a spacing not above zero);
  a grid with no ground; order= other than 1 or 2, r0= below 1, and
  air= below 0 or not finite.

**Reference case and tolerance.**

- F1, constant velocity: 1500 m/s on 241 by 81 nodes at 2.5 m under a
  flat surface at elevation 0, a source on the surface at x = 100 m
  and a receiver at every node: within 0.5 percent of $r/v$ beyond 5
  node spacings.
- F2, a linear gradient v = 1000 + 1.0 z, z depth below a flat
  surface, on a 2 m grid: sources and receivers on the surface, at
  depth and between nodes, within 0.5 percent of $t =
  \tfrac{1}{g}\,\mathrm{arccosh}\!\left(1 + \tfrac{g^2 r^2}{2 v_s
  v_r}\right)$ beyond 5 node spacings.
- F3, a head wave: 800 m/s over 2000 m/s at 20 m depth on a 1 m grid,
  each node's slowness the mean of its cell's: beyond 1.5 times the
  crossover, within 1 ms of $x/v_2 + 2h\cos i_c/v_1$.
- F4, the order: F2's largest error beyond 10 m on a 1 m grid below
  half of that on a 2 m grid, with order=2 and the start's radius held
  at 12 m (r0=6 at 2 m, r0=12 at 1 m), since a radius in node spacings
  shows the start's first order and not the march's.
- F5, steep topography: a hill of 30 degree flanks over a plain, 1500
  m/s, on a grid of 2.5 by 0.5 m, so that the surface rows of
  neighbouring columns differ by about three nodes; a source on the
  plain and stations on both flanks between columns. A station given
  no elevation has the time of the same station given the elevation
  of the surface interpolated between its columns; every time is at
  least the straight line over v less 0.5 percent; on the far flank
  every time is within 1 percent of the shortest path in the ground
  (the lower convex hull of the surface polyline from source to
  station, over v) and at most 0.1 percent shorter, so no path runs
  through the air.
- F6, reciprocity: F2's model with a block of 2500 m/s; swapping
  source and receiver changes the time by under 0.3 percent.
- F7, each refusal by its line, before the output exists.
- F8, fieldout= equal to the table at the nodes, sources in the order
  they first appear; the same bytes at 1 and 4 threads; a float table
  of n1 = 7 back as float with only the time column changed.
- Z3, a model of o1 = 0 and top_elevation 100 gives the same time
  bytes as the same values at o1 = -100 with no key, for a gradient
  and stations at the surface and at depth; covout= and gradout=
  carry the key of the model that has it and none from the model that
  has not, and the same data. Measured: the same bytes.

## 3. Rays, their Fréchet rows and the coverage

The rows of the linearised problem: for each pick, the length of its
ray given to each node, so that a change $\delta s$ of the nodes'
slowness changes the pick's time by $\delta t = \sum_i w_i\,\delta s_i$.
`fa_ray` in `tools/fbtime/fa_core.{h,c}` traces one ray down one
source's field (sect. 2) into a sparse row; `fbtime` writes them with
covout= and frechetout=, and the inversion builds its matrix from the
same call. Steepest descent on the time field is standard; the
method here is the project's own.

- The ray starts at the receiver and steps down $-\nabla t$, each step
  half the smaller of d1 and d2. The gradient at a point is the
  bilinear mean of the node gradients of the four nodes about it. An
  air node about the point is read as the first ground node below
  it, the march's rule (sect. 2).
- Along each axis a node's gradient is the march's own upwind
  difference, the one its update solved (sect. 2). It is taken toward
  the earlier of the node's ground neighbours along the axis, when one
  is earlier than the node. It is second order,
  $\pm(3t_0 - 4t_1 + t_2)/2h$, where the node beyond that neighbour is
  ground and no later ($t_2 \le t_1$, the march's order-2 rule), and
  first order, $\pm(t_0 - t_1)/h$, otherwise. It is 0 when neither
  neighbour is earlier. So the rays follow the discrete forward
  problem that the inversion linearises: at a node marched at order=2
  (the inversion's order) whose update took both axes, the gradient's
  length is the node's slowness. The differences are those of order=2
  whatever order= the march ran, so at order=1, and at a node whose
  update took one axis, the length is the slowness only nearly.
- **Why upwind, not centred.** On a sharp interface the march carries
  a head wave along the top row of the fast nodes. A centred
  difference at that row reads the slow row above and the fast row
  below, so its descent still points down. The ray then rides the
  row below, where the times feel almost nothing.
  - **Measured** on F6's model (R2 below), down the column at
    x = 200 m. Raising the slowness of the block's top node (z = 30 m)
    changes the times summed over the 200 picks as 153.5 m of ray
    would. The centred rays give that node 13.4 m and the node below
    it 135.2 m, which the times feel as -4.5 m. The upwind rays give
    the top node 148.0 m and the node below 0.2 m.
  - **Over the block's whole top row of 41 nodes,** the summed change
    of the times is 7.5 times that of the centred rows (+650 percent),
    and 4.4 percent above that of the upwind rows.
  - **In a smooth medium** the two agree: R2(a) passes either way, and
    R1 is 0.0095 percent centred against 0.0375 percent upwind.
- **Beside the air** the difference is one-sided into the ground, since
  an air neighbour is never read. The air's filled times rise with
  height (sect. 2), so a difference that read them across the surface
  would bend a ray along the surface down into the ground.
- A step that ends above the surface (sect. 1), nearer a ground node
  than an air one or above it by at most d1, is put on the surface at
  its x, so a ray along the surface follows it (sect. 9). Without this,
  the march's small errors would let a ray along a flat surface drift
  into the air and fail.
- Within r0= node spacings of the source (r0 times the larger of d1
  and d2, the radius of the march's straight-ray start), when the
  straight segment to the source stays in the ground by the start's
  own test (each of 24 midpoints at or below the surface), the ray
  goes straight to it; within one step of it, always.
- Each segment, in pieces no longer than a step, gives each piece's
  length to the four nodes about its midpoint with bilinear weights.
  An air node's share goes to the first ground node below it, and a
  piece with none (over a column with no ground) is left out. So a
  row holds no air node, and its weights sum to the ray's length
  `len`. The row lists each node once, the nodes ascending, each
  node's shares summed in the order the ray gave them.
- A ray fails when its steps pass $20\,(n_x d_x + n_z d_z)/\text{step}$,
  a path of 20 times the grid's extent, which scales with the grid
  whatever its spacings; when it stalls ($|\nabla t|$ below
  $10^{-12}$ s/m) farther than r0= node spacings from the source, or
  when a step ends in an air node. Within them a stall steps toward
  the source, the descent of the start's straight rays (sect. 2): a
  first ground node whose one earlier neighbour is air, beside a
  source in the band (sect. 9), has a gradient of 0. A point is in
  an air node when the node nearest it is air and lies below its
  column's surface (a pocket of air), when that node is above its
  column's surface and the point is above the surface too, or when
  the point is over a column with no ground. A failed ray is replaced
  by the straight segment from receiver to source, spread the same
  way, and its row is flagged `failed`. No ray is looped on: every
  ray ends. (Review Focus 2.)
- covout= writes the coverage: each node's sum of the rows' weights
  over every pick, in metres of ray. It is on the grid's axes, double
  for a double grid and float otherwise, with `fbtime_unit="m"`.
- frechetout= writes the rows, for tests. It is a table of triplets
  (the pick's row in the table counted from 0, the node $i_x n_1 +
  i_z$, the weight in metres), n1 = 3, double, the picks in row order
  and each row's nodes ascending, with `fbtime_columns`. Its key
  `fbtime_failed` names the rows whose ray failed, counted from 0 and
  comma-separated, empty when none did. It holds every row in memory
  until the end.
- Rays are traced in the same parallel loop as the march, each by
  the thread that marched its source. The rows of a chunk of sources
  are summed into the coverage after the chunk, in source order and
  within a source in row order, so the coverage and the rows are the
  same bytes at any thread count.
- One line on stderr counts the rays that failed. A ray refused for
  want of memory refuses the run, naming its source's row.

**Reference case and tolerance.**

- R1, constant velocity: F1's medium on 161 by 41 nodes at 2.5 m, a
  source on the surface and one at depth, receivers on the surface,
  at depth and between nodes. Every row's weights sum to the
  source-receiver distance within 0.1 percent, and no ray fails.
  Measured: 0.0375 percent at most.
- R2, the rows against finite differences: five sources and 40
  receivers on the surface. The slowness of a set of nodes is raised
  by $10^{-4}$ of itself. The change of `fbtime`'s times summed over
  the picks must agree with the rows times the change within 5
  percent. Node-level rays are approximate, so the tolerance is on the
  sum over the set.
  - **Why it is in two parts:** a head wave's sensitivity on a sharp
    interface lies on one row of nodes, and a ray must ride that row.
    With a block in the model, a draw of 20 nodes is decided by
    whether it takes a node of that row. Over 30 such draws the
    centred rays were within 5 percent in 23 percent of them, and the
    upwind rays in 17 to 23 percent.
  - (a) F2's grid alone: 20 nodes drawn with a fixed seed (20261227)
    from those the rows cross. A node no ray crosses moves no time, so
    a draw from all the ground tests little: of 20 such nodes, two
    were crossed. Measured: +0.21 percent.
  - (b) F6's model (F2's gradient with a block of 2500 m/s): the
    block's top row, its 41 nodes, where the head waves run.
    Measured: +4.42 percent; +650 percent with centred differences.
- R3, the turning ray of a gradient, v = 1000 + 4 z on a 1 m grid: a
  source and three receivers on the surface, 200 to 400 m apart. Each
  ray's deepest node is within 10 percent of the turning depth of the
  analytic ray, $z_{max} = \tfrac{v_0}{g}\left(\sqrt{1 + (g x/2v_0)^2}
  - 1\right)$. Measured: 3.9, 1.1 and 1.2 percent.
- R4, rays that cannot reach the source: a pocket of 300 m/s, 10 m
  across, between a source and its receivers, and receivers beside a
  cliff of 20 m, with a source on the plateau and one on the plain
  below. Every ray ends, and the run takes under 10 s. The stderr
  count is the number of rows `fbtime_failed` names, and each of those
  rows is the straight segment. The same bytes come out at 1 and 4
  threads. Then a receiver on ground the march cannot reach, beyond a
  column of air: its field is the largest time all about it, so its
  ray stalls and must fail. The stderr count is 1, the header names
  its row, and the row is the straight segment.
  - **Measured:** every ray of the pocket and the cliff reaches its
    source (none fails), in 0.01 to 0.03 s as the machine's load varies.
    The unreachable receiver's ray fails, counted once, and its row is
    35.4 m long, the straight distance.
  - **With centred differences,** the five receivers on the plateau
    within 7 m of the cliff's edge failed, with the source on the
    plain, because their rays cut the foot of the cliff through the
    air.

## 4. The adjoint of the march

The exact gradient of a weighted sum of one source's sampled times,
$J = \sum_k w_k\,t(x_k, z_k)$, with respect to the slowness of every
ground node. `fa_adjoint` in `tools/fbtime/fa_core.{h,c}` computes it
from a march's arrays (sect. 2); `fbtime` writes it with gradout= for
tests, and the inversion's adjoint-state method calls it once per
source. The adjoint-state idea is Leung and Qian's (2006): one solve
backwards per source gives the gradient of a misfit over all its
picks, where rays give a row per pick. Here that solve is not a
discretised adjoint equation but the march's own updates,
differentiated and walked back, so the gradient is that of the
discrete forward problem, exact to round-off wherever no upwind
choice is tied.

- The march maps slowness to times by a chain of explicit steps: the
  start's straight rays, each marched node's update from nodes
  accepted before it, the fill of the air, and the bilinear sample at
  each receiver. The adjoint runs the chain backwards with a share
  $\lambda_i = \partial J/\partial t_i$ per node.
  - **The receivers:** each weight $w_k$ is spread over the four nodes
    of its sample by their bilinear weights, the point held to the
    grid as `fa_sample` holds it.
  - **The fill:** an air node's time is $t_b + k\,(t_b - t_{b+1})$
    where the fill rises (sect. 2), $t_b$ the time of the first ground
    node below it and $k$ its rows above that node, and $t_b$
    otherwise. Its share passes $(1 + k)$ times to $\lambda_b$ and $-k$
    times to $\lambda_{b+1}$ where the fill rose, all to $\lambda_b$
    otherwise; no slowness takes a part. A node that took the
    field's largest time (no ground below it, or ground the march
    could not reach) passes its share to the first node in the order
    of acceptance that has that time. So a receiver between columns,
    whose sample reads air nodes above a sloping surface, gets its
    exact gradient too.
  - **The march:** the nodes the march froze, in reverse order of
    acceptance. Node $i$'s update solved $F = \sum_k w_k (T -
    \tau_k)^2 - s_i^2 = 0$ on the axes it took (sect. 2), so
    $\partial T/\partial q = -(\partial F/\partial q)/(\partial
    F/\partial T)$:
    - one axis: $T = \tau_1 + s_i/\sqrt{w_1}$, so $\partial
      T/\partial\tau_1 = 1$ and $\partial T/\partial s_i =
      1/\sqrt{w_1}$;
    - two axes, with $d = \tau_2 - \tau_1$ and $q = \sqrt{(w_1 +
      w_2)\,s_i^2 - w_1 w_2 d^2} = \sum_k w_k (T - \tau_k)$:
      $\partial T/\partial\tau_1 = w_1 (q + w_2 d)/((w_1 + w_2)\,q)$,
      $\partial T/\partial\tau_2 = w_2 (q - w_1 d)/((w_1 + w_2)\,q)$
      and $\partial T/\partial s_i = s_i/q$;
    - the discriminant held at 0 (round-off only, since on the
      two-axis branch $q^2 > w_1 s_i^2$): $T$ is the weighted mean of
      the $\tau_k$, and $s_i$ takes no part;
    - along an axis at first order, $\tau = t_1$, with $\partial
      \tau/\partial t_1 = 1$; at second order, $\tau = (4t_1 -
      t_2)/3$, with $4/3$ on $t_1$ and $-1/3$ on $t_2$.

    Node $i$ adds $\lambda_i\,\partial T/\partial s_i$ to its own
    gradient and $\lambda_i\,\partial T/\partial t_m$ to the share of
    each node $m$ its update read. Those nodes were accepted before it,
    so each share is complete when its node's turn comes.
  - **The start:** a start node's time is its segment's length $L$
    times the mean slowness of 24 midpoints (sect. 2), so its share
    passes to the slowness of each midpoint's corners, by the corner's
    bilinear weight times $L/24$, an air corner read as the first
    ground node below it, as the start read it. The nodes within r0
    that the start skipped, their segment crossing the air, were
    marched, and take the march's derivative.
- **The branch of each update.** The adjoint must differentiate the
  branch the forward took: the axes, the neighbour and the order on
  each, the clamp. It recomputes that branch instead of storing it in
  every march. A node's time is its update from exactly the nodes
  accepted before it (sect. 2), so with the order of acceptance kept,
  and the node and every node after it in the order marked not
  accepted, the march's own update function gives the same branch and
  the same time. The adjoint checks that time bit for bit at every
  node, the start's included, and refuses times that are not the
  march's. The check costs an update per node and catches a field or
  a slowness changed since the march.
- **Where it is exact.** The march is smooth in slowness piece by
  piece: each comparison it makes (the earlier neighbour, whether the
  node beyond it is no later, one axis or two, the heap's order) is
  constant near a slowness where it is not tied. There the gradient
  is the derivative of the discrete times to round-off; at a tie it is
  the one-sided derivative of the branch taken.
- **Homogeneity.** Every step above is of degree 1 in slowness, and
  scaling the slowness changes no comparison, so $t(\alpha s) = \alpha
  t(s)$ and the gradient obeys $\sum_i s_i\,\partial J/\partial s_i =
  J$. A term left out (the fill, the start, a corner of a sample, the
  largest time) breaks it, which A2 tests.
- Air nodes take no gradient, and ground nodes that no sampled time
  depends on take 0.
- **In fbtime.** gradout= writes $\partial J/\partial s$ on the grid's
  axes, in metres (the weights are numbers), double for a double grid
  and float otherwise, with `fbtime_unit="m"`; it is for tests. wts=
  gives the weights, one per pick in row order, any shape holding that
  many values, float or double; without it each pick weighs 1. Each
  source's adjoint runs in the march's parallel loop, by the thread
  that marched it, into an array of its own, and a chunk's arrays are
  summed in source order after it, so the bytes are the same at any
  thread count. Refused before anything is written: wts= without
  gradout=, wts= of another count than the picks, and a weight not
  finite.
- **Cost.** One pass over the nodes per source, with no heap: an
  update per marched node and 24 midpoints per start node, with a
  share and a flag per node (9 bytes) allocated per call.

**Reference case and tolerance.** F2's gradient and F6's block of
2500 m/s under hills of elevation $10 + 9\sin(2\pi x/100)$ m, on 201
by 61 nodes at 2 m from elevation 20 m down, the air above the
surface. Five sources on the surface at x = 20, 110, 200, 290 and
380 m; 40 receivers on the surface between columns, at x = 5.7 + 10k
m, and four more within 9 m of their source, inside its start.

- A1, against finite differences: weights drawn from 0.5 to 1.5 and
  30 ground nodes drawn, with a fixed seed. Each node's slowness is
  moved by $10^{-6}$ of itself either way, and the central difference
  of $J$ taken from `fbtime`'s times. Where the gradient exceeds
  $10^{-3}$ of its largest, it is within $10^{-4}$ of the difference;
  elsewhere within $10^{-4}$ of that bound ($10^{-7}$ of the largest),
  absolutely.
  - **Measured:** the largest gradient is 132.5 m. 9 of the 30 nodes
    are above the bound, and there the largest relative error is
    $7.8\times10^{-6}$, the median $1.2\times10^{-6}$. Of the other
    21, the largest difference is $2.5\times10^{-6}$ m, against a
    bound of $1.3\times10^{-5}$ m.
  - **Those are the difference's own resolution:** $J$ is about 50 s,
    so its round-off over a step of $10^{-9}$ s/m is about $10^{-5}$
    m. About 3 in 10 ground nodes (3245 of 11160) carry a gradient
    above the bound; the rest lie below the first arrivals' paths.
- A2, homogeneity: with a unit weight on one pick and zero on the
  rest, $\sum_i s_i\,\partial t/\partial s_i = t$ within $10^{-6}$ of
  t, for a pick inside its source's start (5.7 m from it), one beyond
  the block (226 m) and one at 34 m; and so for A1's weighted sum.
  Measured: $2.2\times10^{-16}$, $7.4\times10^{-15}$,
  $1.2\times10^{-15}$ and $6.6\times10^{-15}$.
- A3, the contract: the same bytes at 1 and 4 threads; no air node
  takes a gradient; gradout= on the grid's axes, with
  `fbtime_unit="m"`; wts= of another count than the picks, a weight
  not finite, and wts= without gradout=, refused by their lines before
  the output exists.
- **Measured outside the tests,** on the same model: order=1, r0=3,
  and order=1 with r0=2 hold homogeneity within $7\times10^{-15}$ and
  the finite differences within $1.6\times10^{-5}$ at 12 nodes near
  the surface. On R4's second grid, cut by a column of air, a receiver on
  ground the march cannot reach (its time the field's largest) holds
  homogeneity within $2\times10^{-15}$. The forward's bytes (times,
  fields, coverage and rows) are those of the march before the
  adjoint was added, on this model, F5's hill and R4's cliff and
  pocket, at both orders.

## 5. fbtomo: first-arrival tomography by rays

The inversion: a Vp grid under the line from the times of a pick
table (sect. 1), through the solver of sect. 2 and 3.
`tools/fbtomo/inv.h` and `tools/fbtomo/inv.c` hold the inversion
grid, the start, the objective and its minimization, the interface
the later methods build on; `tools/fbtomo/main.c` reads the files,
builds the grid, places the stations and writes the outputs.

**The grid.**

- surface= is the line's profile: rows of (distance, elevation) in
  metres, n1 = 2, two rows or more, each finite, the distances
  rising, or a geometry station table (sect. 9). The surface is linear
  between its points and held at its end elevations beyond them.
- The grid is the tool's own, spacing dx= on both axes. Along the
  line it runs from 2 dx before the first station to at least 2 dx
  after the last; in depth from the highest surface of its columns
  (o1 = 0 and top_elevation that elevation, sect. 1) to at least zmax=
  below the lowest.
  Each axis is then lengthened so that $n - 1$ is a multiple of
  ncell=, so the coarse nodes end on its last node.
- A node is ground when its depth is at or below the profile's
  surface at its column, less a billionth of dx, and air otherwise.
  The first ground nodes are then the staircase of sect. 1, which lies
  below the profile by less than dx at each column; the surface the
  solver tests is the profile itself (sect. 9), the band between the
  two ground at its first node's slowness.

**The stations** lie on the profile (sect. 9):

- a station outside surface='s x range is refused;
- a station given no elevation (n1 = 4, or a NaN elevation) is on
  the profile at its x;
- a station above it by at most dx= is moved down to it, and the
  moves are counted on one stderr line;
- a station above it by more is refused, in the air, and one below
  the grid's last row is refused;
- a station below the surface stays where it is, buried.

The placement and the numbering of the sources are fbtime's, shared
in `tools/fbtime/fa_picks.h` and `tools/fbtime/fa_picks.c`, and the
reading of surface= in `tools/fbtime/fa_surf.h` and
`tools/fbtime/fa_surf.c`; fbtime moves no station (its slack is a
billionth of d1).

**The picks.** A pick is left out, and counted on one line, when xs
== xr or its distance column is 0, or when its time is not finite or
not above zero (Review Focus 4). Each kept pick has its uncertainty
$\sigma_k$: the seventh column for n1 = 7, refused when not finite and
above zero, else sigma=. The sources are the distinct placed (xs,
depth) of the kept picks, in the order they first appear.

**Reciprocal pairs.** A kept pick from a to b, a before b by x and
then depth, with a kept pick from b to a (the first in row order) is
a pair. One line on stderr gives the pairs, the rms of their
differences in ms, and how many differ by more than
$3\sqrt{\sigma_{ab}^2 + \sigma_{ba}^2}$. Pairs are reported and never
refused (Review Focus 4).

**The inversion grid.** The unknowns are slowness on coarse nodes
every ncell= nodes from node (0, 0), coarse node $(j_z, j_x)$ element
$j_x n_{cz} + j_z$. Slowness on the grid is bilinear in them, $s_f =
P\,s_c$; a ray's row on them is $G_c = G_f P$, and a gradient on the
grid goes to them by $P^T$. A coarse node is active when a ground
node takes a share of it; the others keep the start and touch only
air. $P$ takes convex combinations, so coarse slowness within bounds
keeps every fine slowness within them.

**The start.**

- By default a 1-D gradient, $v_0 + g\,z'$ at each coarse node, z'
  the depth below the profile's surface, 0 above it. $t =
  \tfrac{2}{g}\,\mathrm{asinh}\!\left(\tfrac{g d}{2 v_0}\right)$ is
  the first arrival at distance d over $v = v_0 + g z$ under a flat
  surface; d is the straight distance between the placed stations,
  and the topography is otherwise ignored.
- **The joint fit (direct=n).** t(d) is fitted to the kept picks by
  least squares, $v_0$ held to [vmin, vmax] and $g \ge 0$. The fit
  scans 24 values of g ($g\,d_{max}/2v_0$ from 0.01 to 10, each with
  its best $v_0$ by Gauss-Newton), then takes Levenberg-Marquardt
  steps in $v_0$ and $q = g^2$ until no step lowers the misfit;
  $\partial t/\partial q$, unlike $\partial t/\partial g$, is not 0 at
  $g = 0$.
- **From the direct waves (direct=y, the default).** The joint fit's
  $v_0$ is pulled up by the far picks: on the example's line it is
  1111 m/s over a weathered layer of 500 to 900 m/s (below). So:
  1. **The two-line fit.** The kept picks are sorted by d, then by
     row. At every break between two distinct distances with 3
     distinct distances or more on each side, those at or below it
     spanning a tenth of their largest or more ($d_{max} - d_{min} \ge
     0.1\,d_{max}$, so the picks of one offset, their distances apart
     by the stations' elevations alone, are no segment for the direct
     waves' gradient; D9), $t = d/v_1$ (a line
     through the origin) is fitted to the picks at or below the break
     and $t = t_i + d/v_2$ to those above, both by least squares. The
     break kept is the one of least total squared residual among those
     with $v_2 > v_1 > 0$ and $t_i > 10^{-9}\,t_{max}$, $t_{max}$ the
     largest kept time, the smallest break on a tie of equal doubles;
     $x_c$ is the largest distance at or below it. The margin on $t_i$
     is rounding's: on picks on one line through the origin the two
     lines agree to rounding, and an intercept of $10^{-15}$ s would
     otherwise be a segment (D2). The sums below a break run forward,
     those above it as centered sums from the last pick back.
  2. **A distinct top layer.** With
     $\mathrm{SSR}_{two}$ and $\mathrm{SSR}_{joint}$ each fit's own
     residual sum of squares over the n kept picks, unweighted as the
     fits are, the picks show a top layer when
     $$n \ln\frac{\mathrm{SSR}_{joint}}{\mathrm{SSR}_{two}} > 2 \ln n,$$
     Schwarz's (1978, The Annals of Statistics 6(2):461-464) criterion
     for Gaussian errors of a variance not known, the two lines having
     two more parameters (the intercept and the break). It never reads
     σ. A curved t(d) always has a break, so the two-line fit alone
     would take one on a plain gradient too, and noisy picks fit two
     lines a little better than one gradient by their noise alone; the
     criterion takes the layer only when the better fit is more than
     two more parameters explain. Otherwise a line on stderr says that
     the picks show no distinct top layer, one gradient fitting them as
     well as two lines given their noise, with the statistic and 2 ln
     n, and the start is the joint fit, as direct=n.

     **The fit nested.** Steps 1 and 2 take one layer
     over a half-space. On a long line the break of least squares can
     be a deeper refractor's, and the picks to it then hold the top
     layer's own break. So while the last fit shows a layer, steps 1
     and 2 are repeated on the kept picks with $d \le$ its $x_c$, in
     their order, each level with its own n, joint fit, $t_{max}$ and
     2 ln n. A level of fewer than 6 picks, with no break that meets
     step 1's conditions, or showing no layer ends the nesting, and the
     last level that showed one is the top layer's: steps 3 and 4 and
     the sizing notes use its $x_c$, $t_i$, $v_1$ and $v_2$. A first
     level that shows no layer leaves the joint fit and the line above.
     The nesting runs wherever the two-line fit does, whatever direct=
     and start=, so that the sizing notes always describe the innermost
     layer the picks show; with direct=n the start is still the joint
     fit.
  3. **The direct waves' gradient** $v_{0s} + g_s z'$ is the joint
     fit's for the picks with $d \le x_c$ alone, $x_c$ the top
     layer's, $v_0$ and g both free.
  4. **The start** is the slower of that
     gradient and the joint fit $v_{0j} + g_j z'$ to every kept pick,
     direct=n's start, through the top layer the direct waves show, and
     the joint fit below it:
     $$v(z') = \begin{cases} \min(v_{0s} + g_s z',\ v_{0j} + g_j z') & z' < h \\ v_{0j} + g_j z' & z' \ge h \end{cases}$$
     with h the top layer's thickness from the intercept time (the
     sizing notes' h, below), then held to [vmin, vmax] as either start
     is. The direct waves' data end at h, and so does their gradient's
     reach: the direct waves give the surface speed and the joint fit
     the speed below the layer, and the start is nowhere faster than
     direct=n's. Where the two cross above h, at $z_x = (v_{0j} -
     v_{0s})/(g_s - g_j)$, the start is the slower of the two to $z_x$
     and the other from $z_x$ to h: the direct waves' gradient to $z_x$
     and the joint fit below it, or, where the joint fit is the slower
     at the surface (D8), the joint fit to $z_x$, the direct waves'
     gradient from there to h and the joint fit below. An ensemble's
     members perturb both gradients alike (sect. 8). Carried below h,
     the direct waves' gradient would be the top layer's speed all the
     way down where that layer's speed is constant ($g_s$ = 0), too slow
     below it (below, "Why the reach").
  5. **No direct segment.** With no break that meets step 1's
     conditions a line on stderr says that the picks show no direct
     segment, and the start is the joint fit, as direct=n. A segment
     holds 3 distinct distances or more, each above zero, spanning a
     tenth of its largest, so its fit is never refused.

  The start's stderr line keeps its prefix through `z' m/s,` with
  the gradient slower at $z' = 0$. When that is the direct waves', it
  then names their reach, "to z' = h m, the top layer's thickness from
  the intercept time", or the depth above it where the joint fit
  becomes the slower, and the joint fit below. When it is the joint
  fit, it names the depth from which the direct waves' gradient is the
  slower, to h, or that the joint fit is the slower to h. Of the direct
  waves' gradient it names the top layer's segment: its picks, $x_c$,
  $v_1$, $t_i$ and $v_2$, the statistic and 2 ln n; the layer's
  thickness h (below), and how many breaks the picks show, the outer
  ones' $x_c$ outermost first.
- start= gives a Vp grid instead, float or double, depth on axis 1
  and distance on axis 2, an axis of one node taken as the same all
  along it. With frame=elevation axis 1 is depth below the file's
  top_elevation, 0 when it has no key (sect. 1), the tool's frame;
  with frame=ground it is depth below the profile's surface, the
  grid is hung from it and top_elevation is not read. It is read
  bilinearly at each coarse node, the point held to the grid, a node
  not finite or not above zero read as the first node below it in its
  column that is. It must cover the stations: each one's x within
  its x range, and its depth in its frame within its depth range
  give or take dx. With start= direct= has no use, and direct= given
  with it is refused.
- Either start is held to [vmin, vmax], the active nodes held
  counted on the start's stderr line. startout= writes it on the
  grid. An ensemble's members perturb the fitted $v_0$ and g of each
  gradient (sect. 8).

**The sizing notes.** From the top layer's two-line fit (step 2,
nested), in every run whose picks show a distinct top layer, whatever
direct= and start=: one note each, after the start's line, notes and
not refusals.

- **The top layer.** Its thickness from the intercept time, $h = t_i
  v_1 v_2 / \bigl(2\sqrt{v_2^2 - v_1^2}\bigr)$. When the coarse cells'
  depth, ncell dx, is above $h/2$, the note gives the cells, h, $v_1$
  and $v_2$, and says that a smooth model on those cells holds a layer
  that thin too fast (below, "Why, measured"). It gives the ncell= of
  at most $\lfloor h/(2\,dx) \rfloor$ that keeps the cells within h/2,
  or, when even ncell=1 is deeper than that, a dx= of at most h/2 with
  ncell=1, and says that the finer cells lessen the bias but do not
  remove it. To the picks the layer is a sharp step in speed under the
  top, slow or not, and the cells smear a fast step as they smear a
  slow layer's base: T3's fast block under 20 m of ground shows as a
  top layer 20.8 m thick at the innermost of two breaks (9.2 m at the
  first), its own depth, and T3's 10 m cells are within h/2 = 10.4 m
  of it, so T3 has no note (below, and T3).
- **The start radius.** When $6\,dx > x_c$, the march's straight-ray
  start reaches past the crossover (sect. 2, the dx rule), and the note
  gives the dx at most $x_c/6$, rounded down to the mm.
- Both relations are textbook: the two lines of a layer over a
  half-space and the intercept time $t_i = 2h\sqrt{v_2^2 -
  v_1^2}/(v_1 v_2)$.

**Why, measured** on the example's ci line (examples/vp_tomography,
its config.json: receivers every 10 m from 0 to 600 m, 25 shots every
20 m from 60 to 540 m, a weathered layer over a refractor of 2000
m/s, 1500 picks, the stations on the profile), single rays runs
(nens=1) with the example's options, each setup with direct=n and with
direct=y:

- The truth between the shots: the weathered layer is 13.77 m thick
  on average (5 to 20 m), 500 m/s at the surface to 900 m/s at its
  base, 697 m/s over its nodes on the 2.5 m grid (699 on the 1.25 m
  grid).
- The two-line fit is the same in every run: $x_c$ = 40.00 m, $t_i$
  = 41.75 ms, $v_1$ = 585.9 m/s and $v_2$ = 2227 m/s, so h = 12.68 m.
  Over the 1500 picks its residual sum of squares is 0.09884 s² and
  the joint fit's 0.2528 s², so $n \ln(\mathrm{SSR}_{joint} /
  \mathrm{SSR}_{two})$ = 1409, above 2 ln n = 14.63: the picks show a
  distinct top layer (step 2). Nested, the fit on the 152 picks to
  $x_c$ breaks at 20.02 m ($v_1$ 516.8, $t_i$ 7.95 ms, $v_2$ 722.7) and
  shows no further layer (2.45 against 10.05), so the top layer is the
  first level's. The direct=y start is 502.6 + 43.20 z' to h = 12.7 m,
  the slower of the two there (they would cross at 23.44 m), and the
  joint fit below.

| setup | direct= | the start | the start over the weathered nodes | the weathered layer between the shots, mean | 10-25 m chi2 | final chi2, updates | time, peak |
|---|---|---|---|---|---|---|---|
| (a) 10 m cells, the ci config | n | v = 1110.9 + 17.25 z' | 1243 m/s, +78.2 % | +14.1 % (808 m/s) | 6.68 | 1.517, 30 | 4 s, 39 MiB |
| (a) | y | v = 502.6 + 43.20 z' to h = 12.7 m, then 1110.9 + 17.25 z' | 843 m/s, +20.8 % | +14.1 % (809 m/s) | 5.67 | 1.382, 30 | 3 s, 38 MiB |
| (b) 5 m cells, ncell=2 | n | as (a) | 1242 m/s, +78.1 % | +10.8 % (786 m/s) | 1.61 | 1.461, 30 | 8 s, 56 MiB |
| (b) | y | as (a) | 862 m/s, +23.5 % | +11.0 % (788 m/s) | 1.19 | 1.250, 30 | 6 s, 59 MiB |
| (c) 5 m cells on a 1.25 m march, dx=1.25 ncell=4 | n | as (a) | 1243 m/s, +77.9 % | +11.9 % (796 m/s, the truth 699) | 1.12 | 1.189, 30 | 17 s, 112 MiB |
| (c) | y | as (a) | 862 m/s, +23.4 % | +11.2 % (791 m/s) | 0.73 | 1.552, 30 | 11 s, 109 MiB |

- With direct=y, $v_0$ is 0.5 percent above the truth's speed at the
  surface (500 m/s), and the start's mean over the weathered nodes
  between the shots, startout= on the 2.5 m grid, 20.8 percent above
  the truth's there: the segment's own gradient is 43.20 1/s, and the
  joint fit below h is faster still. The joint fit's are 122 and 78.2
  percent above.
- With direct=y the weathered layer comes out as fast as with
  direct=n in (a), 0.2 points faster in (b) and 0.7 points less fast
  in (c), and still 11 to 14 percent too fast: most of the bias is the
  cells' (sect. 8, "What the measures cannot catch"). None of the six
  stops on a rise.
- The cell note shows in (a) only. The 5 m cells of (b) and (c) are
  within $h/2$ = 6.34 m, yet still 11 to 12 percent fast. The radius
  note shows in none: 6 dx is 15 m and 7.5 m.
- The two-line fit alone finds a break in any curved t(d): on T2's
  gradient, where there is no layer, with T8's noise it gives $x_c$ =
  170 m and h = 12.4 m. Step 2 keeps the joint start there and no note
  shows: the statistic is -326.9 on T2's picks and -25.49 on T8's,
  against 2 ln n = 14.85, and $-2.245\times10^{4}$ and -611.4 on T1's
  noise-free and noisy picks, against 11.77.
- T3's fast block bends T2's picks into two lines (373.3 against
  14.85), a segment to 70 m and h = 9.2 m. Nested, the fit on those 498
  picks breaks again at 60.21 m ($v_1$ 801.9, $t_i$ 47.40 ms, $v_2$
  1961.9; 99.85 against 12.42), h = 20.8 m, the block's top at 20 m,
  and on its 456 picks shows no further layer (about 5.4 against
  12.24). T3's start is the slower of the direct waves' gradient to
  60.21 m, 798.3 + 5.487 z', and the joint fit, 853.7 + 2.704 z',
  which cross at 19.93 m, above h = 20.8 m, so the reach changes
  nothing there. The block is a sharp step under 20 m of ground, which
  the cells smear as they smear a slow layer's base, and T3's 10 m
  cells are within h/2 = 10.4 m, so no cell note shows.
- Noise alone can make two lines fit a little better: with T5's 20 ms
  of noise their rms residual is 0.16 percent below one gradient's
  (19.24 ms against 19.27; their sums of squares differ by 0.31
  percent). The statistic is 5.267, not above 14.85, so the start is
  the joint fit. The sums alone, with no criterion, would take a
  segment of 74 picks to 10 m there, with $v_0$ held at vmin=200.

**Why nested, measured** on the example's line at full
size (its config_full.json, a synthetic line: receivers every 5 m from
0 to 2000 m, 161 shots every 10 m from 200 to 1800 m, the stations on
the profile, 64400 picks with 1 ms of noise; the weathered layer of 500 to 900 m/s over the
refractor of 2000 m/s, a layer of 2500 m/s from 130 m below
elevation zero over a slow one of 1200 m/s, and 3200 m/s below),
niter=0:

- The first level breaks at 350.73 m, a deeper refractor's ($v_1$
  1537.7, $t_i$ 104.25 ms, $v_2$ 2817.9; 6696 against 22.15, h 95.7 m).
  Without the nesting $v_0$ is that segment's, 996.8 m/s, 2.0 times
  the surface's 500, and no cell note shows.
- The second, on its 22060 picks, breaks at 35.00 m, the weathered
  layer's base (1934 picks, $v_1$ 580.2, $t_i$ 39.14 ms, $v_2$ 2072.3;
  $1.135\times10^{4}$ against 20.0), and the third, on those 1934,
  shows no layer (-0.32 against 15.13).
- So $v_0$ is 494.6 m/s, 1.1 percent below 500, and h = 11.8 m, which
  the 10 m cells' note gives.
- Step 4's start is the segment's gradient, 494.6 + 47.45 z', to h =
  11.8 m, the slower of the two there, and the joint fit, 1619.6 +
  5.443 z', below it: chi2 593.6 at the start. Member 0 ends at 1.389
  after 25 updates and the checkerboard of the example's 20 members at
  2.965 after 25 (994 at the start); the weathered layer between the
  shots is 14.6 percent too fast (814 against 699 m/s).
- **The limit.** On noise-free picks the march's own error can be a
  layer to the rule: D6's picks without their noise break a third time
  at 20 m ($v_1$ 600.0, $t_i$ 0.08 ms, $v_2$ 601.2; 231.5 against
  11.15), a layer about 0.4 m thick that is gbfbtime's time error near
  the sources, not the model. $v_0$ is still the surface speed there
  (600.0 m/s, from the picks to 20 m), but h and the notes are that
  layer's, and the direct waves' gradient reaches only to its 0.37 m
  (step 4). With D6's 0.5 ms of noise the third level shows no layer
  (1.0 against 11.15). No rule guards against it, since field picks
  carry at least their sampling's noise, and picks with noise do not
  show it.

**Why the reach, measured.** A top layer of constant speed is the
common case in the field, and there the segment's g is 0: the direct
waves' gradient, carried below h, would be the top layer's speed all
the way down. The direct waves' data end at h, and so does their
gradient's reach. Inverted with T2's options (dx=2.5, sigma=0.0005,
eps=0, ncell=4) at niter=8 and 25, final chi2 after its updates and
the top layer's mean error between the outermost shots, direct=n and
step 4's:

- M1: D6's synthetic line (600 m/s over 10 m and 1800 m/s to 100 m on
  3500 m/s, 13 sources every 100 m and receivers every 2.5 m over 1200
  m, 0.5 ms of noise) on a grid 140 m deep. At niter=8: 3.19 (+25.3
  %) and 4.481 (+25.6 %), 1.40 times direct=n's; at 25: 1.402 after 22
  (+25.0 %) and 1.438 (+24.3 %), 1.03 times. The test holds the ratio
  at niter=8 (3.4 s for both runs).
- D1 (sect. 5's reference case, 400 m, noise-free) at niter=8: 0.907
  after 5 and 0.412 after 5, the same at 25. With T1's noise, at 8:
  1.573 and 1.255; at 25: 1.274 after 13 and 1.248 after 11.
- D6 on its own 40 m grid, which does not hold the 3500 m/s layer that
  its 1200 m offsets cross, so no start fits it: at 8, 100.7 and 49.73
  (0.49 times); at 25, 15.3 and 18.87 after 19 (1.23 times).
- On the example's lines h is 11.8 and 12.7 m against crossings at
  26.78 and 23.44 m, so the reach shapes their starts (above, and the
  table).

**Measured with the joint start.** The measurements of sect. 5 to 8
that no test repeats were taken with the joint fit, the start
direct=n gives. On T2's picks, which show no distinct top layer, that
is the default's start too: the schedule's T2 column, the noise below,
and sect. 8's spread, window and counts. On T3's block it is not: the
schedule's T3 column, T3's peak, the floor's first runs (on T3; its
T2 runs started from a constant start=), sect. 6's settings and
sect. 7's limit. The costs at the guide size are the joint start's
too. The tests' own numbers are the default's.

**The objective.** On coarse slowness s, with N the kept picks and M
the active coarse nodes:

$$J(s) = \tfrac12\sum_k \omega_k\left(\frac{t_k(s) - t^{obs}_k}{\sigma_k}\right)^2 + \tfrac12\lambda^2\frac{N}{M}\left(\left\|\frac{D_x s}{\bar s}\right\|^2 + hv^2\left\|\frac{D_z s}{\bar s}\right\|^2\right) + \tfrac12\epsilon^2\frac{N}{M}\left\|\frac{s - s_0}{\bar s}\right\|^2$$

- $D_x$ and $D_z$ are the first differences between neighbouring
  active coarse nodes along x and along z, not divided by the
  spacing; $\bar s$ is the mean start slowness over the active nodes.
- **The normalization** $N/M$ makes the balance of the misfit against
  λ and ε independent of the picks per node: $J/N$ is half the weighted
  mean squared misfit plus half $\lambda^2$ times the mean over the
  nodes of the squared relative differences. λ = 100 so makes a
  relative difference of 1 percent between every pair of neighbours
  cost as much as a misfit of one σ on every pick. hv= weighs the
  vertical differences against the horizontal ones.
- $\omega_k$ are Huber's (1964) weights of width huber= seconds, 1
  within it and huber$/|r_k|$ beyond, recomputed from the residuals
  at each update; 1 for every pick with huber=0.

**The schedule.** $\lambda_{it} = \max(\text{lam0}\cdot
\text{lamfac}^{-it}, \text{lammin})$, it = 0 at the first update:
strong to weak, after Zelt and Barton (1998). The defaults are
lam0=100, lamfac=2, lammin=3, hv=0.5 and eps=0.

- **Why these.** Measured on T2 and T3 below, at sigma=0.0005 and
  niter=8 (T3's block mean is over its covered nodes):

  | lam0 | hv | T2 error | T2 chi2, updates | T3 block | T3 chi2, updates |
  |---|---|---|---|---|---|
  | 30 | 0.5 | 0.14 % | 0.23, 1 | 1473 m/s | 0.36, 7 |
  | 100 | 0.5 | 0.15 % | 0.26, 1 | 1399 m/s | 0.74, 5 |
  | 300 | 0.5 | 0.37 % | 0.67, 1 | 1272 m/s | 0.61, 5 |
  | 1000 | 0.5 | 1.19 % | 0.75, 3 | 1185 m/s | 0.98, 6 |
  | 100 | 1 | 0.25 % | 0.37, 1 | 1384 m/s | 0.74, 4 |

- **The floor.** Below a λ of about 3 a full update is not stable on
  a sharp contrast: without the step control below, lam0=20 and
  lammin=1 on T3 took chi2 to 248 after 8 updates, and from a start
  of a constant 1000 m/s on T2's line lam0=30 and lam0=300 rose past
  100 once λ was weak. With the step control the first gives chi2
  0.872 after 5 updates (the block 1548 m/s), and from the constant
  start, niter=10, lam0=100 reaches chi2 1.26 after its 10 updates
  (2.4 percent error), lam0=300 1.46 after its 10 (2.9 percent), and
  lam0=30 0.91 after 10 (2.7 percent); with three halvings lam0=100
  and lam0=30 stopped on a rise, at 1.36 after 8 and at 7.38 after 2.
  lammin=3 keeps the default
  run short of the λ where updates rise, and lam0=100 is the strongest
  start that still reaches T2's chi2 in one update.
- **Noise.** With 1 ms of noise and sigma=0.001 on T2's line,
  lam0=100 stops at chi2 0.997 after 2 updates (0.35 percent error).
  Where the noise is the given σ, chi2 hovers about 1, and an update
  past it fits the noise with weaker λ; a σ a little above the noise
  stops the run where it should.

**An update (method=rays).**

- Each source's field is marched through $P s$ (fa_march, order 2,
  r0 = 6 spacings, fbtime's defaults), the sources in parallel; each pick's
  time is sampled, and each pick's ray is traced down its field
  (fa_ray, sect. 3). Its row is put on the coarse nodes,
  each fine share spread by its node's bilinear weights and summed in
  the row's order, and kept on active nodes only, a 4-byte column and
  an 8-byte value a share.
- $\chi^2 = \tfrac1N\sum_k (r_k/\sigma_k)^2$, $r_k = t_k - t^{obs}_k$,
  without the Huber weights. At or below 1, or after niter= accepted
  updates, the run stops.
- **The step control.** An update's chi2 comes from the
  next march. When it exceeds the chi2 of the last accepted model, the
  step is halved toward that model, $s \leftarrow \tfrac12(s +
  s_{prev})$ on the active nodes, and marched again, six times at most
  (`FI_HALVES`), the last 1/64 of the step. A model whose chi2 is no
  higher is accepted. When chi2 is still higher after the sixth
  halving, the last accepted model is kept, its residuals written, one
  line on stderr says so, and the run stops.
  Only accepted models reach misout=, and λ steps down once per
  accepted update. A run so stopped ends with updates left and can end
  unfit: λ is neither held nor raised, so the stop can come well above
  chi2 1 (on the ci line above, with direct=n and lammin=0.3, the run
  stops at 4.127 after 25 of 30 updates). A halved model lies between two models
  within the bounds, so it is within them too. One line on stderr
  counts the steps halved.
- **Why six.** An update minimizes the linearized objective, held to
  maxdv= and the bounds, not chi2 itself, so it can raise chi2 where
  its rows are wrong; where they are right a small enough share of it
  lowers chi2. With three halvings, the checkerboard's inversion of
  the vp_tomography example's full line (sect. 8, on the ensemble's
  mean) stopped on a rise after 8, 23 and 21 updates on three seeds of
  its noise, its recovery over the shallow covered zone 0.482, 0.629
  and 0.616: the long offsets whose rays turn at the coverage's base
  move far from their rows' prediction, and a share of 1/8 can still
  raise chi2. With six, on the same mean, none of the three stopped in
  its 25 updates, and the recoveries were 0.621, 0.629 and 0.617. T9
  holds the limit of six on an update that every share of raises
  chi2.
- Until the run stops, s is solved from the linearized objective,
  $t(s) \approx t(s_n) + G_c (s - s_n)$, for s itself: the model is
  regularized, not the step. CGLS, after the core's `raytomo` (Paige
  and Saunders, 1982), solves for $\delta = s - s_n$ from 0 on the
  augmented system: rows $\sqrt{\omega_k}/\sigma_k$ times the picks'
  rows against $-\sqrt{\omega_k}\,r_k/\sigma_k$;
  $\lambda\sqrt{N/M}/\bar s$ times the x differences, and $hv$ times
  that the z differences, against minus those of $s_n$;
  $\epsilon\sqrt{N/M}/\bar s$ times δ against minus that of $s_n -
  s_0$. It stops after 200 iterations or when $\|A^T r\|$ or $\|r\|$
  has fallen by $10^{-6}$.
- Each node's change is held to maxdv= of its slowness, and each value
  to $[1/\text{vmax}, 1/\text{vmin}]$; both are counted, on one line,
  and a change that is not finite is dropped and counted with the
  clipped. The counts are of each accepted update's full step, halved
  or not. So every ground node of the output is finite and within
  [vmin, vmax] (Review Focus 3).

**The outputs.**

- vp.rsf: $1/(P s)$ on the grid, air 0, double for a double table and
  float otherwise, axes Depth and Distance in m, `fbtomo_unit="m/s"`.
- resout=: one value per input row, computed less observed at the
  final model in seconds, NaN for a row left out.
- misout=: chi2 of the start and of each accepted update.
- startout=: the start on the grid, as vp.rsf.
- One line each on stderr: the picks, sources and grids; the picks
  left out; the stations moved; the reciprocal pairs; the start, and
  with direct=y the line of no direct segment or of no distinct top
  layer; the sizing notes;
  chi2 and the λ used; the values clipped and limited; the rays that
  failed; with the step control, the steps halved and a stop on a
  rise.

**Threads and bytes.** The sources are marched in parallel, and each
pick's time and row are kept by the pick. Every sum over picks is in
pick order, and each product of CGLS is a sum per element in a fixed
order: $A\,\delta$ by pick, $A^T y$ by node through the rows' columns,
kept in pick order. So the outputs are the same bytes at any thread
count.

**Memory.** Before anything large is allocated, the run's memory is
estimated: the fields and marchers of the threads, and each pick's
row taken as $4\,(1.5\,d/h_c + 2)$ shares of 28 bytes (a 4-byte column
and an 8-byte value by pick, an 8-byte pick and an 8-byte value by
column), d the straight distance and $h_c$ the coarse spacing.
Above mem= MB the run is refused with the estimate. With fresnel= the
estimate is sect. 6's.

**Refused before anything is written:** no surface=, dx= or zmax=;
ncell= below 1, dx= or zmax= not above zero; niter= below 0, sigma=
or maxdv= not above zero, lamfac= below 1, lam0=, lammin=, hv=, eps=
or huber= below zero, vmin= and vmax= not $0 < \text{vmin} <
\text{vmax}$, mem= not above zero; method= other than rays or
adjoint (sect. 7); a surface= that is not rows of n1 = 2, two or more,
finite and rising; a table of n1 other than 3, 4, 6 or 7, or of no row; a
station by the rules above; an uncertainty not finite and above zero;
no pick left; a start= that is not one grid or does not cover the
stations, or holds no velocity about a coarse node; direct= given with
start=; a run above mem=.

**Reference case and tolerance.**

- T1, the start's fit: picks of $t = \tfrac{2}{g}\,\mathrm{asinh}
  (\tfrac{g d}{2 v_0})$ for $v_0$ = 600 m/s and g = 2.0 1/s on a flat
  surface, 9 sources and 41 receivers, niter=0, in two forms.
  - **T1 direct=n**, the joint fit: the column of startout= at the
    coarse nodes gives $v_0$ and g within 1 percent, and within
    $10^{-6}$ of a numpy Gauss-Newton fit of the same formula; and so
    again with 0.5 ms of seeded noise on the picks. Measured: exact to
    $4\times10^{-16}$; with the noise $v_0$ 599.865 and g 2.0075,
    within $9\times10^{-14}$ of numpy's.
  - **T1 direct=y**, the default: a plain gradient shows no distinct
    top layer (step 2), so with and without the noise stderr says so
    and startout= is the bytes of direct=n's. Measured: the statistic
    $-2.245\times10^{4}$ noise-free and -611.4 with the noise, against
    2 ln n = 11.77.
- D1, a top layer: 700 m/s over 12 m on 2000 m/s under a flat
  surface, picks from fbtime on a 0.5 m grid, 9 sources every 50 m and
  receivers every 2.5 m over 400 m, niter=0, startout=, dx=2.5. With
  direct=y $v_0$ is within 5 percent of 700 m/s and stderr's h within
  20 percent of 12 m; with direct=n $v_0$ is above 910 m/s, 1.3 times
  700. Measured: $v_0$ 700.00 m/s and h 11.8 m ($x_c$ 32.5 m, $v_1$
  700, $t_i$ 31.70 ms, $v_2$ 2000.0); with direct=n 1109.25 m/s. The
  picks to $x_c$ show no further layer (step 2, nested), so stderr
  shows one break. startout= at every coarse node is step 4's rule from
  the two gradients the start's line names, and nowhere faster than
  direct=n's. Measured: noise-free, no break to $x_c$ meets step 1's
  conditions, and with the noise below the statistic there is about
  0.8 against 10.68; the start is the direct waves' gradient, 700.00 +
  0 z' (its least at g = 0), to h = 11.84 m and the joint fit,
  1109.25 + 18.37 z', below, within $6.9\times10^{-7}$ of the rule
  from the line's printed numbers.
  - **With T1's 0.5 ms of seeded noise** on D1's picks, startout= at
    every coarse node is within $10^{-6}$ of a numpy reference of the
    start written in the test from its formulas: the two-line fit by
    numpy's least squares and its residual sum of squares over every
    pick, the joint fit's by numpy's Gauss-Newton, the statistic of
    step 2 above 2 ln n (a distinct top layer), the segment's
    gradient, $v_0$ and g both free, a least squares in $q \ge 0$ by a
    scan and a golden-section search, so that a least at q = 0 is found
    too, and step 4's rule of the two with h from the reference's two
    lines. The start's line names the reference's segment, and its
    statistic and 2 ln n within $10^{-3}$ of numpy's. Measured: the
    segment's gradient 698.654 + 0 z', its least at q = 0, to h = 11.81
    m, then the joint fit 1109.14 + 18.369 z'; startout= within
    $1.1\times10^{-7}$ of the reference (numpy's g of $7\times10^{-6}$
    1/s for 0); the residual
    sums of squares 0.000353 s² for the two lines and 0.1039 for one
    gradient, the statistic 8186 against 14.54.
- D2, no segment: a constant 1500 m/s on D1's line, noise-free, with
  fbtime's times and with d / 1500 exactly. stderr says that the
  picks show no direct segment, and startout= is the bytes of
  direct=n's. Measured: both, so; d / 1500 is the case the margin on
  $t_i$ is for.
- D3, the cell note: D1 at ncell=4 (cells 10 m deep, above h/2) has
  the note of sect. 5, and at ncell=2 (5 m, within h/2 = 5.9 m) none.
- D4, the radius note: D1 at dx=6, where 6 dx = 36 m is past $x_c$ =
  32.5 m, has the note of sect. 2 (dx at most 5.416 m); at dx=2.5
  none.
- D5, direct=y and direct=n each given with start= are refused by
  their line (sect. 5) before the output exists.
- D6, the fit nested: 600 m/s over 10 m and 1800 m/s to
  100 m on 3500 m/s under a flat surface, picks from fbtime on a 0.5 m
  grid with T1's 0.5 ms of seeded noise, 13 sources every 100 m and
  receivers every 2.5 m over 1200 m, niter=0, startout=, dx=2.5. The
  first level breaks at the deeper refractor and the second at the top
  layer. stderr shows two breaks, the outer one's $x_c$ named, both
  numpy's breaks (step 1 on every pick, then on the picks to its
  $x_c$); $v_0$ is within 5 percent of 600 m/s and stderr's h within
  20 percent of 10 m. Measured: breaks at 245 and 27.5 m, $v_0$ 600.64
  m/s, h 9.86 m ($v_1$ 600.6, $t_i$ 30.95 ms, $v_2$ 1800.3;
  $1.12\times10^{4}$ against 15.39); the segment to the first break,
  245 m, alone would give $v_0$ 885.19 m/s, above 780 (1.3 times 600).
  startout= at every coarse node is step 4's rule from the line's
  two gradients and h, the joint fit's bytes, direct=n's, at every
  coarse ground node at or below h (the guard that the direct waves'
  gradient reaches no deeper than h), and nowhere faster than
  direct=n's: the direct waves' gradient, 600.643 + 0 z', to h = 9.861
  m, then the joint fit,
  1277.71 + 11.355 z' (within $2.7\times10^{-6}$ of the rule from the
  line's printed numbers). M1, D6's picks on a grid 140 m deep with
  T2's options at niter=8 (sect. 5, "Why the reach"): the final chi2
  within 1.5 times direct=n's. Measured: 2329 to 4.481 after 8
  updates, direct=n 1434 to 3.19 after 8, 1.40 times; 3.4 s for both.
  The noise is for the limit
  above: noise-free a third break at 20 m, h 0.37 m. With 1800 m/s to
  60 m in place of 100 m the first break is at 105 to 117.5 m on lines
  of 800 to 1500 m, and the segment's $v_0$ there 532 to 556 m/s,
  below 600, so such a line would not test the nesting.
- D7, a top layer with a gradient of its own: 500 + 30 z m/s to 12 m
  on 2000 m/s under a flat surface, D1's line and picks from fbtime on
  a 0.5 m grid with T1's 0.5 ms of seeded noise, niter=0, startout=,
  dx=2.5. The direct waves' gradient is above zero and the slower at
  the surface, in the test's numpy reference and on the start's line;
  startout= at every coarse node is within $10^{-6}$ of that reference
  (D1 noisy's, steps 1 to 4); the line names the reference's two
  gradients to their six digits and its segment, one break.
  Measured: 495.913 + 32.289 z' to $x_c$ = 22.5 m and h = 9.128 m,
  the joint fit 1044.98 + 19.505 z' below, the statistic 8478 against
  14.54; startout= within $2.2\times10^{-9}$ of the reference.
- D8, the joint fit the slower at the surface: 900 m/s over 8 m on
  1000 + 80 (z - 8) m/s under a flat surface, D1's line, picks from
  fbtime on a 0.5 m grid 60 m deep with T1's 0.5 ms of seeded noise,
  niter=0, startout=, dx=2.5. The start's line is the joint fit's and
  names the depth from which the direct waves' gradient is the slower,
  as the two gradients' numbers give it; the joint fit it names is
  direct=n's start; startout= at every coarse ground node is step 4's
  rule from the line's two gradients and h within $10^{-5}$, and nowhere
  faster than direct=n's. Measured: the joint fit 766.361 + 58.7655 z', the direct
  waves' 896.708 + 7.81444 z' from z' = 2.558 m to h = 13.11 m, the
  joint fit below; two breaks, the outer at 55 m; startout= within
  $7.0\times10^{-7}$ of the rule.
- D9, the picks of one offset apart by the stations' elevations alone:
  Z1's line (a profile 100 m up, sloping 0.05 with a 6 m wave; 11
  sources every 40 m, receivers every 10 m, times $d/1200 + 2$ ms),
  its stations on the profile (sect. 9), niter=0. The 10 m offsets lie
  at 10.031 to 10.273 m. The start's break lies above them and $v_0$
  is above vmin=. Measured: the break at 20.025 m (24 picks), the
  start 936.877 + 97.942 z'. Without the span rule of step 1 the fit
  broke at 10.091 m, inside the 10 m offsets, and the direct waves'
  gradient from picks 6 cm apart held $v_0$ at vmin = 200 m/s with g =
  685 1/s.
- T2, a gradient recovered: v = 800 + 1.5 z' under hills of $-5 +
  5\cos(2\pi(x - 195)/400)$ m, 400 m of line, 21 sources every 20 m
  and 81 receivers every 5 m, each station on the inversion grid's
  surface at its column. The times are fbtime's on a grid of 1.25 m,
  twice as fine as the inversion's 2.5 m. method=rays, sigma=0.0005,
  niter=8 from the fitted start reaches chi2 at most 1.2, and the rms
  relative error of Vp is under 3 percent over the ground nodes whose
  coverage (fbtime's covout= through the truth on the inversion grid)
  is dx or more. A plain gradient: stderr says the picks show no
  distinct top layer, and has no note of the cells. Measured: the
  start is the joint fit (the statistic -326.9 against 14.85);
  chi2 13.96 at the start, 0.258 after one update; 0.150 percent over
  1984 nodes, the start's 1.077 percent. The output's grid is the
  rule's above.
- T3, a fast block of 2000 m/s, 40 by 20 m with its top at 20 m depth
  and its edges on coarse nodes, so that the test is of the inversion
  and not of the cells, in T2's gradient with T2's options: the mean
  slowness over the block and 10 m about it
  (its ground nodes) within 10 percent of the truth's there; chi2 at
  most 1.2; and the mean recovered Vp over the block's covered nodes
  at least 1.5 times the gradient's (the truth without the block) at
  those nodes.
  - **Why the integral and not the peak.** First arrivals fitted to
    their σ fix a sharp fast body's integral, not its peak. chi2
    falls 196.4, 28.52, 4.55, 1.12, 0.619 over 4 updates, and the
    run stops on a model that fits the picks within σ: a
    smooth fast anomaly, with the joint start 1424 m/s on the block's
    top row and up to 1915 m/s, spread beyond its edges.
  - **Measured:** the mean slowness over the block and 10 m about it
    (425 nodes) is 4.54 percent below the truth's; chi2 0.619 after 4
    updates; the covered mean is 1332.6 m/s over 144 of the block's
    153 nodes, against 2000, and 1.579 times the gradient's 843.9 m/s
    there. The block makes the picks show a distinct top layer at two
    breaks (373.3 against 14.85 at 70 m, then 99.85 against 12.42 at
    60.21 m; sect. 5, "Why, measured"), so the start is the slower of
    the direct waves' gradient to 60.21 m, 798.268 + 5.4869 z', and the
    joint fit, 853.732 + 2.70365 z', crossing at 19.93 m, above the
    reach h, so the joint fit below it (chi2 196.4 at the start; the
    same start with and without the reach); h is 20.8 m, the block's
    top at 20 m: a sharp step
    under 20 m of ground, the 10 m cells within h/2, so no cell note
    shows. The test holds all three: two breaks with h within 20
    percent of 20 m, the two gradients and their crossing, and no
    note. With direct=n, the joint start: 4.01 percent, chi2 0.739
    after 227.1 at the start and 5 updates, 1399 m/s, 1.66 times.
  - **The peak is the path's.** No setting tried (lam0 10 to 1000, hv
    0.1 to 2, lammin 1 and 3) brings the covered mean within 10
    percent of 2000 m/s; the best, lam0=10 and hv=2, gives 1747 m/s
    at chi2 0.47 (lammin=3; 1741 at 0.28 with lammin=1). With maxdv=0.5
    in place of 0.2 the same gives 1789 m/s and lam0=30 (hv=0.5) gives
    1804 m/s, so the number depends on the iterations' path more than
    on the picks.
- T4, misout= non-increasing over the first three updates (T2 and
  T3), and resout= NaN exactly at the rows left out: T2's 21 zero
  offsets, a NaN time and a time below zero, counted on their line.
- T5, out of bounds: T2's picks with 20 ms of seeded noise at
  sigma=0.0005 and vmax=950. The run finishes, stderr counts the
  values clipped (more than none), and every ground node of the
  output is finite and within [vmin, vmax] (Review Focus 3). The
  start lies within vmax= (788.9 to 909.7 m/s) and the first update
  alone clips (8 values; unclipped, its fastest node is 992.4 m/s),
  so the count does not depend on where the noisy run stops on a
  rise, which the compiler's arithmetic moves: with vmax=1500, under
  gcc 16 on macOS no value reached the bound over the first five
  updates and the sixth stopped the run, so none were clipped.
  The noise explains the two lines' better fit, so the picks show no
  distinct top layer and the start is the joint fit, which the test
  holds. Measured: the statistic 5.267 against 2 ln n = 14.85 (sect.
  5, "Why, measured"); with Apple clang 101 values clipped and 9
  steps halved over 4 updates, the fifth stopping the run on a rise
  (1444 to 1445), chi2 1506 at the start, Vp 588.6 to 950 m/s; with
  gcc 16, 95 clipped and 8 halved, the fifth update stopping the run
  too (1443 to 1444).
- T6, zero offset and reciprocity: 1000 m/s under a flat surface, a
  pick with xs == xr left out and counted, its residual NaN, and five
  reciprocal pairs with one off by 10 ms on the line "5 reciprocal
  pairs, rms difference 4.472 ms, 1 beyond 3 sigma" (Review Focus 4).
- T7, the contract: T2's outputs the same bytes at 1 and 4 threads;
  start= of the truth on the grid (frame=elevation) and of the
  gradient as one column below the surface (frame=ground) each start
  below chi2 1 (measured 0.254 and 0.221, against 13.96 for the
  fitted start). Refused by their lines before the output exists: no
  surface=, ncell=0, a start= that does not cover the stations, and a
  station 4 m above the surface at dx = 2.5 m; one 1.5 m above it is
  moved down and counted.
- Z1, Z2 and Z4, the depth below the highest surface (sect. 1): a
  profile 100 m up, sloping 0.05 with a 6 m wave on it, niter=2: vp.rsf
  and every grid output (startout=, sdout=, covout=, secout=, wayout=,
  chkout=, maskout=; gradout= with method=adjoint) have o1 = 0 and
  top_elevation the profile's highest elevation over the grid's
  columns, to $10^{-9}$ m (121.188607 m, 11 grids). start= as one
  file at o1 = -150 with no key and at o1 = 0 with top_elevation 150
  gives the same startout= and vp.rsf bytes. startout= fed back as
  start= gives the same startout= bytes at the coarse nodes (the
  nodes between them next to the surface are interpolated from coarse
  values at air nodes that startout= does not carry, as before), and
  the file in the old convention, o1 = -top_elevation with no key,
  fed back gives the same startout= and vp.rsf bytes in full.
- T8, the step control: T2's picks with 1 ms of seeded
  noise, sigma=0.001, lammin=0.1 and niter=12, so λ falls past where
  an update raises chi2. chi2 over the accepted updates never rises,
  stderr counts the steps halved (more than none), the run stops on a
  rise after six halvings, the model of the update before it kept, and
  stderr says so, resout= is the kept model's (its chi2 is misout='s
  last within $10^{-9}$), and the bytes are the same at 1 and 4
  threads. Measured: chi2 4.455, 1.137, 1.082, 1.069, 1.057, 1.047,
  1.043, 1.041, 1.038 and 1.0375 over 9 accepted updates, 13 steps
  halved, and the tenth update stopped on a rise (1.0375 to 1.0382
  after six halvings); the start is the joint fit, the picks showing
  no distinct top layer (the statistic -25.49 against 14.85), which
  the test holds.
- T9, the six halvings: T2's truth as start=, the picks the start's
  own times (resout= at niter=0 added to T2's) with 0.2 ms of seeded
  noise, sigma=0.0001 and lam0=lammin=10000, niter=3. The start fits
  the picks to their noise (chi2 3 to 5), and at that weight the
  update is the smoothing of the gradient, so every share of it raises
  chi2: six steps are halved, the sixth still raises chi2 by more than
  1 percent, stderr says so, and the run stops at the start, misout=
  the start's alone and the model and resout= the bytes of niter=0.
  Measured: chi2 3.965 at the start and 4.11 at 1/64 of the step
  (3.7 percent), the same with Apple clang and gcc 16. The count is
  the limit's: built with a limit of three the run stops after 3
  halvings (10.83 at 1/8), and with seven after 7 (4.01 at 1/128),
  each failing T9. Where an accepted update's halvings fall depends on
  the compiler's arithmetic: T8's ninth update took 5 with Apple clang
  and 3 with cc on Ubuntu 26.04, and under gcc 16 on macOS it stopped
  the run after 6, so T9 does not count them.
- **Cost, measured.** The test file, every section's cases, runs in
  44.2 s on 4 threads (one run, 2026-12-30). At the design's
  guide size, a line of 2 km by 300 m at 2.5 m (805 by 137 nodes) with
  300 sources and 150 receivers (44954 picks), one update takes 3.7 s
  on 4 threads, the start's fit and two marches of every source
  included, at a peak of 300 MiB (315 MB).

## 6. Rays widened to their Fresnel volumes

A thin ray gives a pick's time to the nodes it crosses and to no
other, while a wave of frequency f feels the medium over its Fresnel
volume: the points whose path from the source through them to the
receiver is later than the first arrival by at most half a period
(Schuster and Quintus-Bosz, 1993). Fresnel-volume tomography spreads
each pick's row over that volume (Watanabe, Matsuoka and Ashida,
1999), which widens the coverage beside the rays and eases their
crowding in fast zones. `fa_fresnel_row` in
`tools/fbtime/fa_core.{h,c}` widens one row; fresnel= (Hz, 0 by
default, the thin rays) asks for it in both tools.

**The volume and its weights.**

- With $t_s$ the source's field and $t_r$ the receiver's, each a
  march (sect. 2), and $t_{sr}$ the pick's computed time, the delay of
  the path through a node is $\Delta = t_s + t_r - t_{sr}$.
- The row holds every ground node with $\Delta \le 1/(2f)$, each
  weighted $1 - 2f\max(\Delta, 0)$, so 1 on the ray and 0 at the
  volume's edge; a node the march could not reach, at the field's
  largest time, is never in it. No air node is in a row.
- The weights are scaled so that they sum to the thin ray's length
  (fa_ray's `len`, sect. 3): the time a constant change of slowness
  makes is the thin ray's, and the row spreads it. The nodes are
  ascending and each once, as fa_ray's, and the ray's `failed` flag
  is kept.
- A row of length 0 or of time 0, and a volume that holds no node (a
  frequency so high that no node lies within it), are left as they
  are.

**The nodes visited.** The volume of a constant velocity is the
ellipse with foci at the two stations and axis $v\,(t_{sr} +
1/(2f))$. `fa_fresnel_row` takes the ellipse at the ray's mean
velocity, axis $\text{len}\,(1 + 1/(2 f t_{sr}))$, and visits the box
about it, a node wider each way. While an edge of the box holds a node
of the volume, the box grows by a column or a row on that side. So
every part of the volume that reaches the box is in the row, wherever
the velocity bends it; only a part of the volume apart from the rest
and outside the box, a second path within half a period that never
touches the first, is left out. The box is visited twice, once to
count and sum the weights and once to write them, in index order, so
the row is the same bytes whatever the thread.

**The receivers' fields.** By reciprocity a receiver's field is a
march from it. The receivers are numbered in the order of their first
pick, by their placed positions (sect. 5), and then the sources, so a
source on a receiver's station takes its number and its field is
marched once, as a receiver.

**In fbtime.** fresnel= widens the rows behind covout= and
frechetout= (sect. 3), on the grid's nodes. Every receiver's field is
marched first, in parallel, and held, $8\,n_1 n_2$ bytes each, with no
budget: fbtime is the forward and the test tool. A source on a
receiver's station takes that field, unless gradout= is given, whose
adjoint needs the source's own march. The time column, fieldout= and
gradout= do not change with fresnel=. One line on stderr names the
frequency and the receivers. Refused before anything is written:
fresnel= below zero or not finite, and fresnel= above 0 with neither
covout= nor frechetout=. A receiver the march refuses refuses the run,
naming a row it is in.

**In fbtomo.** `fi_opts.fresnel`. In each forward with an update to
come:

- the receivers' fields are marched a chunk at a time, in parallel,
  each into its own place;
- then the sources run in parallel, each with its picks whose receiver
  is in the chunk. A source takes the chunk's field when it lies on
  one of its receivers, else it is marched. Each of those picks has
  its time sampled, its ray traced, its row widened from the two
  fields and put on the coarse nodes (sect. 5), and kept by the pick.

The last forward, with no update to come, needs no rows and marches
the sources alone, as sect. 5's. Each pick's time and row come from
the same two fields whatever the chunk, so the outputs are the same
bytes at any thread count and in any number of chunks. With fresnel=,
the inversion's refusals name this section.

**The switch to thin rays.**

- The Fresnel rows lead while their updates lower chi2. Sect. 5's
  step control applies to them: an update whose chi2 rises is halved
  toward the model before it, six times at most.
- The first update that still raises chi2 after the six halvings
  does not stop the run. The model before it is kept, and the run goes
  on from it with thin rays (sect. 3) for the rest of the run, the
  update made again from their rows at the same λ.
- One line on stderr says so: the update that switched, its chi2
  before and after, and the model the run went on from.
  `fi_trace.nswitch` records that update, -1 when the run did not
  switch.
- A thin-ray update that later raises chi2 still after six halvings
  stops the run, as sect. 5 says.

**Why.**

- Widened rows smooth the early updates, but they are not the
  derivative of the march's times, which are of infinite frequency
  (see "What the rows are" below). For a Gaussian change of slowness
  10 m wide below the rays, the 30 Hz rows give the times' change
  +440 percent too large.
- Once the residuals are the rows' own error, a Fresnel update no
  longer lowers chi2, and only the thin rays, which follow the march,
  can fit the picks to their σ.
- So a Fresnel run ends as thin-ray tomography started from a
  Fresnel-smoothed model.
- **The evidence:** on T3's block without the switch, 90, 120 and 1000
  Hz pass W2's checks, but 30, 60, 180, 250 and 500 Hz fail them, the
  run stopping on a rise or ending at chi2 above 1.2 (W2 below;
  measured when the limit was three halvings).

**Memory.** Before anything large is allocated:

- each pick's row is taken as the coarse nodes of its volume at the
  start's mean slowness $\bar s$ (sect. 5): the ellipse of axis $d\,(1
  + 1/(2 f d \bar s))$ about the straight distance d, a coarse cell
  wider each way, $\pi(a + h_c)(b + h_c)/h_c^2$ nodes, no fewer than a
  thin ray's and no more than the active nodes;
- a share is 28 bytes, a 4-byte column and an 8-byte value by pick and
  an 8-byte pick and value by column;
- to that are added the threads' fields, marchers and widened rows on
  the fine nodes, the receivers' tables, and the receivers' fields,
  $8\,n_1 n_2$ bytes each.

One line on stderr gives the estimate, the fields' share of it and
mem=. When the whole estimate exceeds mem= but the rest with one
field does not, the fields are marched in as few chunks of equal size
as fit, and the sources once per chunk, which the line says. When even
one field at a time does not fit, the run is refused with the
estimate, mem= and the rows' share (Review Focus 5).

**What the rows are.** The widened rows are not the derivative of the
march's times, which the thin rays follow (sect. 3): they give the
time's change to nodes the first arrival does not cross. Measured on
F2's gradient with five sources and 40 receivers on the surface,
the rows times a Gaussian change of slowness of width w (its standard
deviation), at three places, differed from the change of the times by:

| w | thin rays | 30 Hz | 60 Hz | 120 Hz |
|---|---|---|---|---|
| 40 m | 0.04 % | -5.9 to +11.4 % | -2.6 to +10.1 % | -1.1 to +9.1 % |
| 20 m | 0.28 % | -14.4 to +49.9 % | -7.0 to +39.3 % | -2.9 to +27.0 % |
| 10 m | 2.3 % | -26.4 to +440 % | -15.3 to +329 % | -7.1 to +206 % |

The largest are for a Gaussian below the rays, which the volume
reaches and the rays do not. Each thin ray lies wholly inside its
volume: on that grid at 30 and 60 Hz, every node of every thin row is
in its widened row.

**Reference case and tolerance.**

- W1, constant 1000 m/s on a 1 m grid of 401 by 61 nodes under a flat
  surface, f = 50 Hz, a source and a receiver 200 m apart on the
  surface. The row from fbtime's frechetout= is non-zero only inside
  the ellipse of semi-axes a = 105 m and $b = \sqrt{105^2 - 100^2}
  \approx 32.0$ m, or within one fine cell of it; its half-width at
  the midpoint, its deepest node there, is at least 90 percent of b;
  its weights sum to 200 m within 1 percent. Then four sources and
  eleven receivers give the same bytes at 1 and 4 threads, fresnel=0
  gives the bytes of no fresnel=, and the two refusals by their lines.
  Measured: 5393 nodes, 18 of them outside the ellipse, the furthest
  0.061 m out; the half-width 32 m, 100.0 percent of b; the weights
  200.0000 m.
- W2, T3's block (sect. 5) with fresnel=60 and direct=n, the joint
  start (its subject is the widened rows, not the start): T3's three
  checks, the mean slowness over the block and 10 m about it within 10
  percent of the truth's, chi2 at most 1.2, and the covered mean in
  the block at least 1.5 times the gradient's there; and the line that
  says the run switched to thin rays, so that path is tested.
  - **With the default direct=y** the run starts at chi2 196.4 against
    227.1 (T3's start, sect. 5, the slower of two gradients). Its
    Fresnel updates 4 and 5 are accepted after four and five halvings,
    and it switches to thin rays at update 7 (3.087 to 3.110 after six
    halvings), three updates later than direct=n; it reaches chi2 0.811
    after 8 updates. With three halvings it switched at update 4 and
    reached 0.822 after 4.
  - **Measured:** chi2 227.1, 31.49, 4.529 and 4.044 over 3 Fresnel
    updates. Update 4 raised it to 4.074 still after six halvings
    (4.357 after three), so the run went on from the model of update 3
    with thin rays, whose update 4 gives 0.542, and the run stops
    there, at chi2 below 1.
    The mean slowness is -8.30 percent; the covered mean 1488 m/s,
    1.76 times the gradient's 844. The bytes are the same at 1 and 4
    threads and with the receivers' fields in 3 chunks.
  - **Without the switch** (three halvings) the run stopped at update
    3, at chi2 4.02, the mean slowness -10.59 percent and the covered
    mean 1.69 times, failing the first two checks. At 60 Hz the volume's half-width at
    the midpoint of 200 m of offset (about 27 m) is more than the
    block's height (20 m). On T2's smooth gradient the Fresnel rows
    fit alone: chi2 0.904 after 2 updates at 30 Hz and 0.967 after 2
    at 60 Hz.
  - **Other settings, measured on T3's block without the switch,
    when the limit was three halvings:**

    | setting | chi2, updates | the mean slowness | covered mean |
    |---|---|---|---|
    | 30 Hz | 6.50, 4, a stop on a rise | -17.74 % | 1.89 x |
    | 60 Hz, lamfac=1.5 | 0.71, 7 | -10.06 % | 1.80 x |
    | 60 Hz, maxdv=0.1 | 3.78, 8 | -2.95 % | 1.70 x |
    | 60 Hz, hv=1 | 2.23, 4, a stop on a rise | -16.50 % | 1.86 x |
    | 90 Hz | 0.985, 5 | -7.84 % | 1.82 x |
    | 120 Hz | 0.667, 6 | -8.77 % | 1.83 x |
    | 180 Hz | 1.34, 8 | -9.42 % | 1.83 x |
    | 250 Hz | 2.41, 8 | -8.54 % | 1.80 x |
    | 500 Hz | 2.17, 6, a stop on a rise | -3.94 % | 1.64 x |
    | 1000 Hz | 0.933, 8 | -7.97 % | 1.53 x |

- W3, mem=1 on T2's geometry with fresnel=30: refused before the
  output exists, by a line naming the estimate in MB and mem=1 (Review
  Focus 5). Measured: "the run needs about 6 MB, more than mem=1, even
  with the receivers' fields one at a time: 5 MB of it the picks' rows
  on their Fresnel volumes at 30 Hz".
- W4, the chunks: T2's picks with fresnel=30 and niter=2, the same
  bytes at 1 and 4 threads, and again with a mem= between the
  estimate less its fields and the whole estimate, where the fields
  are marched in more than one chunk. Measured: the estimate 8.3 MB,
  2.1 MB of it the fields of 81 receivers; at mem=6.9, 27 at a time
  in 3 chunks; the same bytes all three ways.
- W5, fresnel=0 against no fresnel=: T2's picks (niter=8) and T3's
  block (direct=n), every output and stderr, at 1 and 4 threads, the
  same bytes. Measured: identical in all four comparisons.
- **Bytes.** fresnel=0 gives the bytes of no fresnel= in fbtime (W1)
  and in fbtomo (W5), and fbtime's outputs and stderr without fresnel=
  are those of sect. 2 to 4 alone, the fbtime commits before this
  section, on sect. 4's model with hills and a block (n1 = 4 and 7,
  every output).
- **Cost, measured.** At the design's guide size (sect. 5: 805 by
  137 nodes, 300 sources and 150 receivers, 44954 picks), one update
  with fresnel=30 takes 10.7 s on 4 threads, at a peak of 1602 MiB,
  against an estimate of 1744 MB; the rows held 51.4 million shares
  where the estimate counted 59.7 million (counted before sect. 9's
  placement, and not recounted).

## 7. fbtomo: first-arrival tomography by the adjoint state

method=adjoint minimizes sect. 5's objective with no rays: its
gradient comes from the adjoint of each source's march (sect. 4), the
adjoint-state method of Leung and Qian (2006) as Taillandier and
others (2009) apply it to first arrivals, and the model is stepped
down it by a quasi-Newton method of limited memory, L-BFGS (Nocedal,
1980; Liu and Nocedal, 1989). The `FI_ADJOINT`
path of `fi_invert` in `tools/fbtomo/inv.{h,c}` holds it; the grid,
the stations, the picks, the start and the outputs are sect. 5's.

**The objective, exactly.** On the active coarse slowness s (an
inactive node keeps the start's), with N the kept picks, M the active
coarse nodes, $s_0$ the start and $\bar s$ the mean of $s_0$ over the
active nodes:

$$J(s) = \tfrac12\sum_k \omega_k\left(\frac{t_k(s) - t^{obs}_k}{\sigma_k}\right)^2 + \tfrac12 c_x^2\sum_{x\ \mathrm{pairs}}(s_b - s_a)^2 + \tfrac12 c_z^2\sum_{z\ \mathrm{pairs}}(s_b - s_a)^2 + \tfrac12 c_\epsilon^2\sum_j (s_j - s_{0,j})^2$$

with $c_x = \lambda\sqrt{N/M}/\bar s$, $c_z = hv\,c_x$ and $c_\epsilon =
\epsilon\sqrt{N/M}/\bar s$, the coefficients the rays method's
augmented system takes, so this is sect. 5's J term by
term.

- $t_k(s)$ is `fa_sample` of the march of $P s$ from the pick's source
  (order 2, r0 = 6 spacings).
- A pair is two active coarse nodes next to each other along x (ncz
  apart) or along z (in one column), each pair once, the first
  differences not divided by the spacing.
- $\omega_k$ are Huber's weights of sect. 5, from the residuals of each
  update's first model, held through its steps, so J is smooth within
  an update; 1 with huber=0.

**The gradient.** $\nabla J = P^T\sum_{src}$ `fa_adjoint`$(\omega_k
r_k/\sigma_k^2) + c_x^2 D_x^T D_x s + c_z^2 D_z^T D_z s +
c_\epsilon^2 (s - s_0)$, with $r_k = t_k - t^{obs}_k$.

- The sources run in parallel. Each is marched, its picks sampled,
  and the adjoint of its march weighted $\omega_k r_k/\sigma_k^2$ is
  taken into the thread's own array on the fine nodes, zeroed for each
  source. $P^T$ puts it on the coarse nodes, into the source's own row.
- The rows are summed in source order after the parallel loop, the
  misfit in pick order, and the regularization's gradient in the order
  of the pairs.
- A march or an adjoint that fails (times that are not the march's,
  sect. 4) fails the run, naming the first source in index order, so
  no gradient in part reaches the steps.
- With huber=0 the data's part at a model is kept and used again when
  λ changes, since only the regularization's part depends on λ.

**An update.** λ follows sect. 5's schedule, one value per update.
Each update forgets the steps' memory and takes nsub= steps (5 by
default) at its λ:

- **The direction:** $-H\nabla J$ by the two-loop recursion
  (Nocedal, 1980; Liu and Nocedal, 1989) over the
  last 5 pairs of a step and its change of gradient, H's start
  $s^T y/y^T y$ of the newest pair, and $-\nabla J$ with none. A pair is
  kept when $s^T y > 10^{-12}\,|s|\,|y|$. A component that would push
  a value at a bound out of it is 0, and a direction that does not go
  down J is replaced once by the gradient's, from a memory of none.
- **The line search:** the first trial is the step 1 with pairs kept,
  held so that no node's slowness changes by more than maxdv= of
  itself, and the step counted as limited when it is held. With no
  pair kept it is the step whose largest change is maxdv=. Each
  trial's values are clipped to $[1/\text{vmax}, 1/\text{vmin}]$. A
  trial is accepted when $J_t < J$ and $J_t \le J + 10^{-4}\,\nabla
  J^T (s_t - s)$, the step it took after the clip (Armijo's, 1966, test
  of sufficient decrease), else halved, 10 trials at most. The clipped
  values and the limited steps of the accepted steps are counted.
- **The stop:** chi2 (sect. 5, without the weights) at or below 1
  after a step, or niter= updates. When no trial lowers J, the run
  stops at the model before it, with a stderr line (the analogue of
  sect. 5's stop on a rise), and no step that raises J is ever taken.
  misout= holds chi2 of the start and of each update's last model.

**The outputs.** Those of sect. 5. gradout= is for tests: $\nabla J$
on the coarse nodes at the final model, 0 on the inactive ones, on
the inversion grid's axes (n1 = ncz and n2 = ncx, spacing ncell= dx,
the grid's origins), in m/s since J is a number and s is in s/m,
double for a double table and float otherwise. Its λ is the next
update's, $\max(\text{lam0}\cdot\text{lamfac}^{-n}, \text{lammin})$
after n updates, and its weights those of the final residuals; with
niter=0 it is the start's gradient at $\max(\text{lam0},
\text{lammin})$. One line each on stderr: the values clipped and the
steps limited over the steps and updates; the evaluations of J and
the trial steps halved; and a stop where no trial lowered J.

**The coverage.** The adjoint method's coverage of a model is the
summed sensitivity of the kept picks' times with unit weights,
$\partial(\sum_k t_k)/\partial s_i$ on the fine nodes, in metres, the
units of ray coverage: fbtime's gradout= through the model with wts=
of ones (sect. 4). sect. 8's covout= writes it for method=adjoint.

**Threads and bytes.** The bytes are the same at any thread count:
each source's gradient is its own until the sums in source order, and
every other sum is serial in a fixed order.

**Memory.** Before anything large is allocated: each thread's marcher,
field, a source's gradient on the fine nodes, the adjoint's 9 bytes
a node and that gradient on the coarse nodes ($58\,n_1 n_2 + 8\,n_2 +
8\,n_c$ bytes, $n_c$ the coarse nodes), each source's gradient on the
active nodes ($8\,M$ bytes a source), and the picks' arrays and the
steps' pairs. No row is held. Above mem= MB the run is refused with
the estimate, as sect. 5's.

**Refused before anything is written,** besides sect. 5's: fresnel=
above 0 or nsub= below 1 with method=adjoint (there are no rays to
widen), nsub= given with method=rays, which takes no quasi-Newton
steps, and gradout= with method=rays.

**Reference case and tolerance.**

- J1, the gradient. method=adjoint niter=0 gradout= on T2's picks,
  from a start= of T2's gradient (defined in the air too, as the
  surface's velocity, so each coarse node reads it exactly) with 3
  percent of seeded noise on its nodes, huber=0.001, eps=1 and lam0=20.
  It is compared against central differences of J at 20 active coarse
  nodes within 25 m of the surface, drawn with a seed, each moved by
  $10^{-6}$ of itself either way. J is evaluated in the test: the
  data's part from fbtime's times through $P s$ in numpy, with Huber's
  weights from the start's resout=, and the regularization above in
  numpy, with N, M and $\bar s$ as stated. Each node's relative error
  is below $10^{-3}$, and the start's chi2 from fbtime's times is
  misout='s first within $10^{-9}$.
  - **Measured:** the largest relative error is $4.1\times10^{-8}$,
    the median $6.7\times10^{-9}$; the data's part is 0.20 to 1.13 of
    each difference. The damping's gradient is 0 at the start, so J1
    takes its value, not its gradient.
- J2, T2 with method=adjoint (T2's options): chi2 at most 1.2, the
  rms relative error of Vp under 3 percent over T2's covered nodes,
  every ground node within the bounds, and the same bytes at 1 and 4
  threads.
  - **Measured:** chi2 13.96 at the start, 0.886 after one update,
    which stopped on the fit after 2 steps (7 evaluations); 0.334
    percent over 1984 nodes, against the rays' 0.150. T2's picks show
    no distinct top layer, so the default start is the joint fit.
- J3, T3's block with method=adjoint nsub=20. Each method
  is judged by its own coverage in its own final model, one cell or
  more: the rays' by fbtime covout= through the rays' model, the
  adjoint's as above through the adjoint's, since the two models' rays
  differ (below, "The method's limit"). T3's three checks hold, the
  covered mean over the block nodes the adjoint's
  own model covers; chi2 is at most 1.2; and Vp from the two methods
  is within 5 percent rms over the nodes covered in both.
  - **Measured:** chi2 196.4, 5.52, 1.76 and 0.959 over 3 updates (46
    steps, 57 evaluations), from T3's start (sect. 5, the slower of two
    gradients). The mean slowness over the block and 10 m about it is
    3.57 percent above the truth's. The covered mean is 1339.8 m/s over
    35 of the block's 153 nodes, 1.611 times the gradient's 832 m/s
    there. The two methods differ by 2.540 percent rms over the 1402
    nodes covered in both; the adjoint's own model covers 1610 ground
    nodes, the rays' 1490. With direct=n: 227.1, 5.48, 1.86 and 0.874
    (62 evaluations), 5.71 percent, 1342 m/s over 34 nodes, 2.81
    percent over 1300, 1481 and 1376 nodes.

**The method's limit, measured on T3's block.**

- From the same smooth start, the adjoint's local descent ends at a
  higher J than the rays'. At nsub=5, J at λ = 3 (its last then) was
  862 at the adjoint's final model and 739 at the rays'; at λ = 100
  the order was the other way (30542 against 47488), measured on the
  method's first build, before sect. 9's surface and the six halvings,
  and not rerun. J is not convex, and the descent ends in another
  basin.
- In that basin the block's top row is fast (1507 m/s at 20 m depth at
  x = 195 m, the rays' 1451), and its interior slow (999 m/s at 30 m,
  the rays' 1895). The interior lies outside the adjoint's own
  coverage: 0 to 3.4 m at 22.5 to 30 m depth there, against the rays'
  317 to 472 m through their own model. Once the top row is fast, the
  first arrivals run along it, and the interior takes no gradient but
  the smoothing's.
- At the default nsub=5, with direct=n, the run stops at chi2 0.998
  after 6 updates (55 evaluations, 24 trial steps halved), with the
  mean slowness 10.2 percent above the truth's, the covered
  mean 1331 m/s over its own 34 covered block nodes (1.60 times) and
  3.89 percent from the rays over 1305 nodes. Over the rays' coverage
  through the truth, as T3 measures, the covered mean is 1084 m/s
  (1.28 times) and the two methods differ by 8.4 percent. At nsub=20
  the numbers are J3's above.
- No setting tried brings the interior up: nsub=3 to 200, lam0=30 and
  300, maxdv=0.05 and 0.5, hv=1, lamfac=1.5, lammin=1, the stop
  checked after each update, each λ minimized until its line search
  fails, and two preconditioners (the roughness operator and the
  coverage) give a covered mean of 1078 to 1179 m/s over the truth's
  rays' coverage, as first measured; rerun with sect. 9's surface, the
  options among them give 1078 to 1163 m/s (the last three are code
  variants, measured once and not rerun). As for the rays (sect. 5,
  "The peak is the path's"), the block's peak is the path's.
- So each method's trust measures, and the mask of sect. 8, use its
  own coverage in its own final model: the adjoint's says where its
  model is not constrained.

**Cost, measured,** on 4 threads.

- **The tests:** T2 takes 0.05 s for the rays and 0.09 s for the
  adjoint (J2); T3 takes 0.09 s for the rays (4 updates) and 0.13 s for
  the adjoint at nsub=20 (J3: 3 updates, 57 evaluations) and at the
  default nsub=5 (6 updates, 52 evaluations, 21 trial steps halved),
  each the wall time of one run.
- **At the design's guide size** (sect. 5: 805 by 137 nodes, 300
  sources, 44954 picks), an evaluation of J (a march and an adjoint of
  every source) takes 0.79 to 0.81 s. An update at nsub=5 takes 4.0 s
  (6 evaluations, the start's gradient included) and one at nsub=20
  16.5 s (22 evaluations), against
  2.8 s for a rays update. The start's fit and march take 1.0 s with
  either. The peak is 52 MiB, against an estimate of 47 MB (not
  remeasured), where the rays' is 300 MiB. Per λ value the adjoint
  costs about $(n_{sub} + h + 1)$ evaluations, h the trial steps
  halved: 1.4 times a rays update at nsub=5 and 5.9 times at nsub=20.

## 8. The measures of trust: an ensemble, a checkerboard, the coverage and the mask

Every velocity `fbtomo` writes comes with how far it can be trusted,
and the nodes the picks do not constrain are written as NaN in
maskout=, never filled quietly. vp.rsf stays unmasked, air 0, so a
figure shows those nodes only by choosing to. `tools/fbtomo/trust.h`
and `tools/fbtomo/trust.c` hold the measures, over `fi_invert`
(sect. 5 to 7); `tools/fbtomo/main.c` reads their options and writes
their outputs.

**The random numbers.** A portable generator, never the C library's:

- xoshiro256\*\* (Blackman and Vigna, 2021), a generator of four 64-bit
  words. Each output is the
  second word times 5, rotated left by 7, times 9; the words then move
  on by xors of each other, a shift left by 17 xored into the third,
  and a rotation left by 45 of the fourth.
- Its state is four outputs of splitmix64 from the seed, the
  fixed-increment form of SplitMix (after Steele, Lea and Flood, 2014):
  a 64-bit counter moved on by $\texttt{0x9E3779B97F4A7C15}$ and mixed
  by two rounds of a shift right (30, then 27) xored in and a multiply
  ($\texttt{0xBF58476D1CE4E5B9}$, then $\texttt{0x94D049BB133111EB}$),
  and a last shift right by 31 xored in.
- A uniform on [0, 1) is an output's top 53 bits over $2^{53}$. Two
  normals are $\sqrt{-2\ln u_1}\,(\cos 2\pi u_2, \sin 2\pi u_2)$, the
  transform of Box and Muller (1958), $u_1 = 1 -$ a uniform, on (0, 1],
  and $u_2$ a uniform; the second is kept for the next draw.
- Member k draws from seed= + k, and the checkerboard from seed=, so a
  run repeats exactly. The integers and the uniforms are the same on
  any platform. The normals and the perturbation's kernel use libm
  (log, cos and sin, and exp in the kernel), so the bytes of an
  ensemble and of a checkerboard are the same on one platform and may
  differ across platforms.
- **Checked** against a second writing of the same algorithms in
  Python: the first integers and uniforms of seed 7 and normals of
  seed 8 are the same bits.

**The ensemble.** nens= members, 1 by default.

- Member 0 is the plain run with the observed picks, sect. 5 or 7.
  resout=, misout=, startout= and gradout= are its own.
- Member k, from 1, draws from seed= + k, in this order: two uniforms
  $u_1$ and $u_2$, a normal for each active coarse node in index order,
  and a normal for each kept pick in pick order.
- **Its start.** The node normals, 0 on the inactive nodes, are
  convolved along x with $e^{-(\Delta x/l_x)^2}$ and then along z with
  $e^{-(\Delta z/l_z)^2}$. $\Delta$ is the distance in metres between
  coarse nodes, and each kernel reaches 3 lengths. The result $\phi$ is
  0 on the inactive nodes and scaled to an rms of pert= over the active
  ones; its correlation falls as $e^{-\Delta x^2/2l_x^2 - \Delta
  z^2/2l_z^2}$. lx= and lz= are four and two coarse cells by default.
  With $p$ = pert=, the start is
  $$v_k = \bigl(v_0\,(1 + p\,(2u_1 - 1)) + g\,(1 + p\,(2u_2 - 1))\,z'\bigr)(1 + \phi)$$
  for the fitted gradient, and start='s Vp times $1 + \phi$ with
  start=, each held to [vmin, vmax]. With a distinct top layer's two
  gradients (sect. 5) each is perturbed so, by the same $u_1$ and
  $u_2$, and the slower of the two above h and the joint fit's below
  it are taken before $1 + \phi$; h is the picks', not the model's, and
  is not perturbed (E8). So a start need not grow with depth, and its
  $v_0$ and $g$ are each within pert= of their fit.
- **Its picks** are $t_i + \sigma_i n_i$, each pick's uncertainty
  times a normal.
- It is inverted with member 0's options, so every rule of sect. 5 to
  7 applies in it: the step control, the switch from Fresnel rows to
  thin rays, the bounds. A member that
  `fi_invert` refuses refuses the run, named with its seed.
- The members run one after another, each with its threads, so the
  memory is one member's.
- vp.rsf is the mean of Vp on the fine nodes of the members used (the
  members that fit, below), and sdout= their standard deviation in
  m/s, over their number less 1. Both come from the running mean and
  sum of squared deviations, updated member by member in member order,
  the first member used beginning the mean; air 0. With every member
  used, they are the mean and the deviation of all nens. With nens=1,
  vp.rsf is member 0's model, and chimax= has no effect.
- **Members that do not fit (chimax=).** A member whose final chi2 per
  pick, the one the ensemble's line reports, is above chimax= (5 by
  default) is left out of vp.rsf's mean, of sdout= and of the mean
  model the checkerboard is added to; member 0 is no exception. So a
  member that did not fit neither widens the spread nor pulls the
  mean.
  - The default, 5, is the limit the example's check holds members to.
  - One line on stderr names each member left out, with its index and
    chi2, and the ensemble's line says how many were used ("used k of
    n").
  - With fewer than two members left the run refuses, after the
    members, by a line naming pert=, lamfac= and niter=: a smaller
    perturbation, λ falling faster or more updates let the members fit.
    Nothing is written: every output is written after the mask, and the
    refusal discards them all, vp.rsf, sdout=, chkout=, maskout= and
    member 0's own.
  - The checkerboard is still inverted with member 0's options from
    member 0's start, whether member 0 fits or not; and covout=,
    secout=, wayout= and the mask's rules of coverage and of both ways
    are still member 0's through its final model: its rays with
    method=rays, its sensitivity with method=adjoint.
  - A member's picks carry the added noise on top of any noise already
    in them. So when the picks are already noisy at σ, a member that
    fits them has chi2 per pick of about 2 against σ, and the stop at
    chi2 1 cannot fire for it: it runs to niter=. Such a member is
    used at the default.
  - **Measured:** at T2 (T2's grid, eps=0, nens=4, seed=7) every
    member fits, final chi2 per pick 0.258 to 1.51, and the mean is
    within 1.19 percent rms of the truth over the 1268 nodes the mask
    keeps ("The mask", below), against member 0's 0.15 percent (sect.
    5). On E1's run (below) the members end at 0.247 to 2.50,
    every one used. At the guide size (Cost, below) the members ended
    at chi2 per pick up to 200 after niter=10, measured with every
    member in the mean: at the default they are left out.
- One line on stderr gives the members, their seeds, the perturbation,
  the lowest and highest final chi2 and number of updates, and the
  members used at chimax=.

**What the spread measures.** For method=rays the
members' spread shows what the picks leave free only when eps= above 0
ties each member to its own start.

- **Why.** Sect. 5 penalizes the roughness of the model, not of the
  step. So where no ray goes, the roughness fixes the model from the
  covered nodes, the same way in every member, and the members forget
  their starts there. The design's update penalized the roughness of
  the step, which would have left each member's start where no ray
  goes.
- **At eps=0** the spread below the rays is the picks' noise alone,
  and only covout= masks those nodes. Measured on T2's picks and
  options at T2's grid, nens=4: below the deepest ray the spread is
  1.56 percent of Vp with pert=0.1 and 1.71 percent with pert=0, the
  spread of the covered nodes above (0.93 percent) carried down by the
  smoothing, 1.74 times theirs.
- **With eps= above 0** the damping toward each member's own start
  keeps its perturbation where no ray reaches. On the same run:

  | eps= | spread below the deepest ray | times the well-covered nodes' |
  |---|---|---|
  | 0 | 1.56 % of Vp | 1.74 |
  | 1 | 3.91 % | 3.74 |
  | 3 | 5.62 % | 6.65 |
  | 10 | 7.25 % | 9.41 |

  A deeper grid alone does not show it: with zmax=80, 1.15 times at
  eps=0 and 6.61 times at eps=1 (E2). The damping costs the members
  some fit: at eps=1 E1's largest final chi2 per pick is 2.50, member
  0's 0.247.
- **The adjoint's members** keep part of their starts at eps=0. Its
  descent is local, a few steps a λ, and moves the nodes below the
  rays only by the roughness's gradient (E5: 6.74 times, over its 68
  nodes of no coverage). What is left is the descent's, not the picks'.
- **One line on stderr** says so when nens= is 2 or more and eps=0;
  nothing is said with nens=1. For the rays it says that the spread
  below the rays is the picks' noise alone and that eps= above 0 ties
  each member to its own start, so that the spread shows what the
  picks leave free. For the adjoint it says that where the coverage is
  low the spread is what each member's descent leaves of its start,
  the roughness moving the model there more than the picks do.
- The ensemble's line gives the lowest and the largest final chi2 per
  pick of the members and the member of the largest, so a member that
  did not reach a fit shows.

**The coverage.** covout= is member 0's coverage in
metres on the fine nodes, from its final model, each method its own:

- method=rays: each kept pick's ray, traced down its source's field
  through that model (sect. 3), and with fresnel= widened to its
  Fresnel volume (sect. 6, every receiver's field marched and held), its
  weights summed per node. This is fbtime's covout= through the model.
- method=adjoint: the summed sensitivity of the kept picks' times with
  unit weights, $\partial(\sum_k t_k)/\partial s_i$ (sect. 7), each
  source's adjoint (sect. 4) with weights of 1. This is fbtime's
  gradout= with wts= of ones.
- The sources run in parallel, a chunk of as many as the threads at a
  time, each into its own array; the arrays are added in source order
  after the chunk. So the bytes are the same at any thread count.
- One line on stderr gives the kind and the ground nodes below covmin=
  times dx=.
- **Measured** on T2 through member 0's model: within $3\times10^{-16}$
  of its sum of fbtime's covout= for the rays (fbtime's slowness is
  $1/(1/s)$, an ulp off), and fbtime's gradout= exactly for the
  adjoint.

**The directions (secout=, method=rays).**

- At each node of a ray's thin row, before any Fresnel widening, its
  direction is that of its source field's gradient there, the one the
  ray steps down (`fa_grad`, sect. 3), or the straight segment's for a
  failed ray. All the rays of a source through a node share it.
- Its sector is one of six of 30 degrees over 0 to 180 degrees, a
  direction and its reverse alike. A node's sectors go to its nearest
  coarse node, a half rounded up.
- secout= is, on each fine node, the number of sectors its nearest
  coarse node holds: 0 to 6, 0 in the air. One sector means every ray
  there runs one way, and a change of the model across that way is
  not resolved.
- **Measured** on E1's run: the covered nodes hold 1 to 5 sectors,
  a median of 3 over the shallow covered ones, and 357 of the 1939
  covered ground nodes hold one (309 of 1863 at T2's grid and eps=0).
- secout= is a diagnostic; the mask does not read it. A count of
  sectors cannot tell rays from one side from rays from both, because
  the rays from one side span several sectors.

**The ways (wayout=, twoway=, method=rays).**

- Each coarse node holds two bits: one set when a kept pick's thin ray
  with xr > xs crosses it, one when a ray with xr < xs does. A ray's
  nodes go to their nearest coarse nodes as for the sectors, and the
  threads' bits are joined by a bitwise or, so the bytes are the same
  at any thread count. Zero offsets are left out (sect. 5), so every
  kept ray runs one way or the other.
- wayout= is, on each fine node, the bits of its nearest coarse node:
  1 for rays with xr > xs only, 2 for rays with xr < xs only, 3 for
  both, and 0 for none and in the air.
- **In the mask.** With twoway=y, the default, maskout= leaves out a
  ground node whose wayout= is below 3 ("The mask", below). The ways
  are found whenever twoway=y and maskout= is given, with or without
  wayout=; finding them changes no other output. Beyond the outermost
  shots every ray comes from one side, and the members share that
  geometry, so their spread cannot show what one direction of rays
  leaves free, however well the rays cover the nodes there.
- Near the outermost shots the nodes crossed both ways reach deeper
  the farther they are from them: on E6's small line, 15 m inside the
  outermost shot, the nodes below 10 m are still crossed one way only.

**The checkerboard.**

- checker=n adds to the ensemble's mean model, the mean of the members
  used (chimax=), a pattern of squares n coarse cells (n ncell= nodes)
  a side from node (0, 0), +1 and -1 by the parity of the square's
  column and row. On the ground the model is
  the mean times $1 \pm$ chkamp= (0.1 by default).
- Its times are marched through it from every source to the same
  picks, plus each pick's σ times a normal drawn from seed= in pick
  order. They are inverted with member 0's options from member 0's
  start, whether member 0 is used or not.
- chkout= is the recovery: on each ground node, the correlation
  coefficient between the pattern and the recovered relative change
  $(v_{rec} - \bar v)/\bar v$. It is taken over the ground nodes within
  half a square of the node along each axis, a window one square wide,
  and is 0 in the air and where either has no variance in the window.
  Each node's sums are its own, so the bytes are the same at any thread
  count.
- **The window.** One square is the width that tells covered from
  uncovered best. Measured on E3's model, the checkerboard inverted
  again with noise of its own and the recovery taken in numpy, the
  medians over the shallow covered nodes and below the deepest ray are
  0.000 and 0.43 in a window half a square wide (where the pattern is
  mostly of one sign, so the correlation is 0), 0.75 and 0.52 in one a
  square wide, and 0.61 and 0.60 in one two squares wide.
- One line on stderr gives the pattern, the noise's seed, and chi2 at
  the start and the end of its inversion.
- **What it measures.** The roughness carries the recovered pattern
  below the rays, as it carries the model (above). On T2's grid, 40 m
  below the lowest surface, the nodes below the deepest ray lie within
  half a square of covered nodes and mostly in the same row of squares,
  and their median recovery is 0.455 (0.706 over the shallow covered
  nodes). On the same picks with a grid 80 m deep it is 0.122 at eps=0,
  0.017 at eps=1 and 0.069 at eps=3, the shallow covered nodes' 0.723,
  0.710 and 0.726. A square n coarse cells high tests the resolution at
  that scale only, and squares taller than the covered depth are
  recovered below the rays by the smoothing, which the coverage then
  masks.

**The mask.**

- maskout= is the mean model with NaN in the air and on each ground
  node the picks do not constrain:
  - coverage below covmin= times dx= (metres of ray, or of the
    adjoint's sensitivity, per node);
  - with nens= 2 or more, sdout= over vp.rsf above sdmax=;
  - with checker=, chkout= below chkmin=;
  - with method=rays and twoway=y, the default, a node whose nearest
    coarse node the rays do not cross both ways, wayout= below 3 ("The
    ways", above). method=adjoint traces no rays, so its mask has no
    rule of direction, and twoway= or wayout= given with it is refused,
    as secout= is. Its mask so keeps ground the picks cross from one
    side only, such as the line beyond the outermost shots, where a
    model can be wrong while the members agree, and one line on stderr
    says so whenever method=adjoint writes maskout= ("What the measures
    cannot catch", below).
- Each value is read as its output holds it, rounded to float for a
  float table, so the rule recomputed from covout=, sdout=, chkout=,
  wayout= and the air gives the same nodes. Elsewhere maskout= is
  vp.rsf's bytes. With twoway=n the mask is that of the coverage, the
  spread and the checkerboard alone (E6).
- One line on stderr gives the ground nodes left out and how many each
  rule leaves out, the nodes not crossed both ways with twoway=y. When
  the rule of both ways leaves out 90 percent or more of the ground
  nodes the coverage keeps (covout= of covmin= times dx= or more), a
  note says so and names twoway=n: where the receivers lie on one side
  of every shot no node is crossed both ways (E9).
- **The defaults,** covmin=1, sdmax=0.05, chkmin=0.5 and, for the
  rays, twoway=y:
  - covmin=1: a node crossed by less than one cell's length of ray in
    all takes almost nothing from the picks; T2's covered nodes (sect.
    5) are those of one cell or more.
  - sdmax=0.05: 5 percent of Vp is five times the spread the picks'
    noise gives the covered nodes on T2 (1.0 percent at σ = 0.5 ms).
  - chkmin=0.5: on T2 the shallow covered nodes recover the pattern at
    a median of 0.70; a node below 0.5 shares less than a quarter of
    its variance with the pattern.
  - twoway=y, measured on the example's ci line
    (examples/vp_tomography, its config.json: receivers every 10 m from
    0 to 600 m, 25 shots every 20 m from 60 to 540 m, a weathered layer
    over a refractor of 2000 m/s, the stations on the profile), run by
    rays with nens=1, wayout= and the flow's other options. Over the
    ground nodes 0 to 20 m below the surface:

    | wayout= | 0 | 1 | 2 | 3 | nodes | left out |
    |---|---|---|---|---|---|---|
    | (a) beyond the outermost shots, x below 60 or above 540 m | 25 | 175 | 192 | 24 | 416 | 392, 94.2 % |
    | (b) between the shots | 0 | 0 | 16 | 1529 | 1545 | 16, 1.0 % |

    So the rule leaves out 94.2 percent of (a), against the 80 percent
    it was held to; the 24 nodes of (a) it keeps lie at x of 542.5 to
    547.5 m and share their nearest coarse node with the shot at 540 m,
    whose rays leave it both ways. The 16 nodes of (b) it leaves out lie
    15.4 to 18.8 m below the surface at x of 280 to 297.5 m, crossed
    only by rays with xr < xs.
  - On T2 and E1, whose shots span the line, the rule leaves out none
    of the covered ground nodes (covout= of dx= or more): 0 of 1863 at
    T2's grid and eps=0, 0 of its 901 shallow covered ones (within 15 m
    of the surface), against the 30 percent of them the rule was held
    to; and 0 of 1939 at E1's grid and eps=1 (0 of 907 shallow). The
    nodes it leaves out there are all below covmin= too.
  - **Measured** on T2's picks and options with nens=4 and checker=4:
    at T2's grid and eps=0, maskout= leaves out 1779 of 3047 ground
    nodes, 1184 below covmin=, 9 above sdmax=, 1260 below chkmin= and
    871 not crossed both ways (a node may fall to several rules), and
    the mean is within 1.19 percent rms of the truth over the 1268
    nodes left; on E1's grid at eps=1, 4380 of 5687, of them 3748,
    2584, 3872 and 3391, the mean within 1.41 percent over the 1307
    left. With twoway=n the masked nodes are the same: every node the
    rule of both ways leaves out there is below covmin= too.

**What the measures cannot catch.** Three limits of the method that
no measure here shows, stated as limits, with the example's numbers
(examples/vp_tomography, a synthetic line; ci, its config.json, and
the full line, config_full.json):

- **A slow layer under a fast one.** First arrivals cannot see it:
  they dive through it to the faster ground below, so it is covered,
  its spread is small and the mask keeps some of it, at the faster
  layers' speed. On the example's layer of 1200 m/s under 2500 m/s
  every node is too fast in both means, by 1.77 times or more at ci
  and 1.95 or more at full size; the masks keep 2 of its 971 nodes in
  the rays' mean and 54 in the adjoint's at ci, and 85 of 3211 and 889
  at full size. It needs other data, such as Vs from surface
  waves or full-waveform inversion.
- **A thin, sharp, slow top layer is held too fast,** even where the
  picks fit within their noise and the members agree, and the mask
  does not flag it. On the ci line (sect. 5, "Why, measured"), single
  rays runs from the default start make the weathered layer between
  the shots too fast on average by 14.1 percent with 10 m cells, 11.0
  with 5 m cells and 11.2 with 5 m cells on a 1.25 m march (14.1, 10.8
  and 11.9 with direct=n); the last fits the 10 to 25 m picks at a chi2
  per pick of 0.73. The example's rays ensemble (10 m cells) keeps
  857 of those 1045 weathered nodes in its mask, on average 14.6
  percent too fast with a spread of 1.4 percent, and at full size 2914
  of 3496, 13.9 percent too fast with a spread of 0.67 percent. The
  members share the cells and the smoothing, so they get the layer
  wrong the same way. The start moves it by 0.7 point at most
  (sect. 5's table): most of it is the cells' and the smoothing's. The
  cell note of sect. 5 says when the picks' own two-line fit makes the
  cells deeper than half the top layer; finer cells lessen the bias
  and do not remove it.
- **method=adjoint's mask beyond the outermost shots.** The adjoint
  traces no rays, so its mask has no rule of direction ("The mask",
  above) and keeps ground the picks cross from one side only. On the
  full line it keeps 900 of the 1063 weathered nodes beyond the
  outermost shots, at 942 m/s against the truth's 700 (1.35 times),
  with a spread of 3.6 percent over the 1063; at ci 227 of 338, at 859
  against 698 m/s. The rays' rule of both ways leaves out all of them at both
  sizes.

**The outputs.** As vp.rsf: on the grid's axes, double for a double
table and float otherwise. sdout= and maskout= are in m/s and covout=
in m (`fbtomo_unit`); secout=, wayout= and chkout= are numbers, with
no unit.

**Refused before anything is written,** besides sect. 5 to 7's:
nens= below 1; pert= below 0 or not below 1; lx= or lz= given and not
above zero; checker= below 0; chkamp= not above 0 and below 1; covmin=
below zero; sdmax= not above zero; chkmin= not finite; chimax= not
above 0 or not finite; secout=, wayout= or twoway= with
method=adjoint, which traces no rays; sdout= with nens= below 2;
chkout= without checker=; and a coverage whose estimated memory
exceeds mem=. **Refused after the members,** with nothing written:
fewer than two members at or below chimax= ("The ensemble", above).

**Memory.** Before the work, when covout=, secout=, wayout= or
maskout= is given: the coverage's each thread's marcher, field, a
source's sum, the adjoint's own 9 bytes and a row of up to a node each
(66 bytes a node in all), the fine slowness and the coverage, and
with fresnel= every receiver's field, $8\,n_1 n_2$ bytes each; and
eight fine arrays of the measures. Above mem= MB the run is refused
with the estimate. Each member and the checkerboard's inversion make
sect. 5 to 7's estimate.

**Threads and bytes.** The members run in member order, and each
`fi_invert` gives the same bytes at any thread count (sect. 5 to 7).
The coverage's sources are summed in source order, the checkerboard's
times kept by pick and its noise drawn in pick order, each node's
recovery taken from its own sums, and the sectors and the ways joined
by a bitwise or. So every output is the same bytes at any thread
count.

**Reference case and tolerance.** On T2's line and picks (sect. 5),
sigma=0.0005 and niter=8. E1 to E4, for the rays, run on a grid 80 m
deep (zmax=80) with eps=1, so that the spread shows what
the picks leave free and the nodes below the deepest ray lie beyond the
smoothing's reach of the covered ones; E5 runs on T2's own grid at
eps=0. T2's picks show no distinct top layer (sect. 5), so every case
here starts from the joint fit, the default's start on these picks.

- E1, the ensemble repeats: nens=4 seed=7 checker=4 with every output,
  on 4 threads and on 1, gives the same bytes of vp.rsf, sdout=,
  covout=, secout=, wayout=, chkout=, maskout= and misout=; seed=8 gives
  another vp.rsf and sdout=. The ensemble's line gives the lowest and
  the largest final chi2 per pick, member 0's between them, and the
  line of eps=0 is absent at eps=1 and with nens=1. **Measured:** the
  same bytes, in 0.77 s on 4 threads and 1.92 s on 1; final chi2 per
  pick 0.287 to 4.48, the largest member 1's, every member used at
  chimax=5.
- E2, the spread where no ray goes: the median of sdout= over the
  ground nodes below the deepest ray (covout= 0) is at least 3 times
  its median over the well-covered shallow nodes, within 15 m of the
  surface with covout= of 10 dx= or more. **Measured:** 58.26 m/s over
  3690 nodes against 8.82 m/s over 889, 6.61 times. At T2's grid and
  eps=0 it is 1.74 times ("What the spread measures", above).
- E3, the checkerboard: on E1's run the median of chkout= is above 0.6
  over the shallow covered nodes (within 15 m of the surface, covout=
  of dx= or more) and below 0.2 below the deepest ray. **Measured:**
  0.710 over 907 nodes and 0.017 below the rays. At T2's grid and eps=0
  they are 0.706 and 0.455 ("What it measures", above).
- E4, the mask: maskout= is NaN exactly where the rule says, computed
  in the test from covout=, sdout=, chkout=, for the rays wayout=, and
  the air at the defaults, and vp.rsf's bytes elsewhere; some ground
  is masked and some is not. covout= of a run with nens=1 is fbtime's
  covout= through its vp.rsf within $10^{-6}$ of its sum, and so with
  fresnel=60 on both, and E1's covout= is the same bytes (member 0's,
  whatever nens=). Every node with coverage has a sector and a way;
  secout= is a whole number from 0 to 6 and wayout= from 0 to 3, each
  0 in the air. **Measured:** the mask is the rule's exactly, 4380 of
  5687 ground nodes, the same as with twoway=n; covout= is within
  $3.1\times10^{-16}$ of fbtime's, and $5.4\times10^{-16}$ with
  fresnel=60.
- E5, method=adjoint with nens=3 (its members cost more, sect. 7): E1
  and E4 hold, covout= fbtime's gradout= with wts= of ones through
  member 0's model within $10^{-6}$; the line of eps=0 is on stderr,
  and not with nens=1. Refused by their lines before the output exists:
  secout= with method=adjoint, sdout= with nens=1, and chkout= without
  checker=. **Measured:** the same bytes, in 0.45 s on 4 threads and
  1.47 s on 1; final chi2 per pick 0.886 to 2.33; covout= fbtime's
  gradout= exactly; 2432 of 3047 ground nodes masked. Not held, but
  measured: the spread below the deepest ray 6.74 times the shallow
  nodes' (68 nodes), and the recovery 0.489 over the shallow covered
  nodes and 0.044 below the rays.
- E6, rays both ways in the mask (twoway=). On a small
  line, T2's picks from the shots 100 to 300 m only with the receivers
  still 0 to 400 m: with nens=2, checker=4 and every output, maskout=
  is NaN exactly where the rule recomputed in the test from covout=,
  sdout=, chkout=, wayout= and the air says, the two-way rule leaves
  out nodes the others keep, and stderr's count of it is the test's;
  with nens=1, every shallow covered node beyond the outermost shots
  (x of 85 m or less, or 315 m or more) is crossed one way only and
  masked, and every one between them (125 to 275 m) is crossed both
  ways and kept. On E1's grid and options, twoway=n with direct=n
  gives the maskout= of the rule without ways, recomputed in the test
  on any platform; its sha256 is printed and not held, since libm and
  fused multiply-adds may change the bytes across platforms and
  compilers.
  twoway=y, twoway=n and wayout= with method=adjoint are refused before
  the output exists. **Measured:** on the small line with nens=2, 2489
  of 3047 ground nodes masked, 2294 not crossed both ways, 375 of them
  by that rule alone; with nens=1, 278 shallow covered nodes beyond the
  shots, all masked, and 367 between them, all kept; at twoway=n with
  direct=n, the rule without ways exactly.
- E7, members that do not fit (chimax=), on E1's grid and options with
  checker=4: with every member at or below 5, chimax=1e30 and the
  default give the same bytes of vp.rsf, sdout= and chkout=, and the
  ensemble's line says "used 4 of 4"; chimax= at the lowest member
  chi2 plus 0.99 of their range (from that line) names the largest
  member, and each member it leaves out with a chi2 above chimax=,
  says "used k of 4", and changes vp.rsf and chkout=; chimax= at half
  the lowest, chimax=0 and chimax=-1 are refused before the output
  exists; and with nens=1, chimax= below member 0's chi2 changes
  neither vp.rsf nor stderr. **Measured:** at chimax=2.478, member 1
  (2.501) left out, "used 3 of 4".
- E8, a member's start against the rule: D8's picks (sect. 5), niter=0,
  nens=2, ncell=1, chimax=1e30 and lx= and lz= of $10^9$ m, so that
  $\phi$ is the same on every node and member 1's start is $1 + \phi$
  times the rule of the two gradients, each perturbed by the same
  $u_1$ and $u_2$. Member 1's start, $2\,$vp.rsf less startout= at
  niter=0, gives the joint fit's two factors from its line below h,
  and is then within $10^{-6}$ of the rule at every node: the joint fit
  to $z_x$, the direct waves' gradient to h and the joint fit below,
  each perturbed alike. Measured: factors 0.828393 and 0.940594, within
  $2.1\times10^{-7}$ over 2805 nodes.
- E9, the mask's notes on T2's line: method=adjoint with maskout= has
  the line that its mask has no rule of direction, and method=rays on
  T2's picks has neither it nor the note of one way; on T2's picks
  with every receiver after its shot (xr > xs), the note says that the
  rule of both ways leaves out nearly all the covered ground and names
  twoway=n, its counts the test's from covout= and wayout=. Measured:
  1836 of the 1836 covered ground nodes left out by that rule.
- **Bytes.** The measures add outputs and change none of sect. 5 to
  7's: with nens=1 and no checker=, vp.rsf, resout=, misout= and
  startout= are member 0's run alone, by both methods, at any thread
  count.

**Cost, measured,** on 4 threads. The design's guide of about 10
minutes is a guide, not a gate.

- **T2 with nens=20:** 2.4 s for the rays and 2.6 s for the adjoint,
  at a peak of 8 and 5 MiB; with checker=4 and every output, 2.5 and
  2.8 s.
- **At the design's guide size** (sect. 5: 805 by 137 nodes, 300
  sources and 44954 picks, here with 1 ms of noise, sigma=0.001 and the
  default niter=10, the stations on the profile in the picks' forward
  as in the inversion), nens=20 with checker=4 and every output takes
  1201.1 s, 20.0 minutes against the design's guide of about 10, at a
  peak of 1096 MiB against its 2 GB; a rerun took 1201.0 s to the same
  chi2 at a peak of 949 MiB: the peak varies from run to run. With
  nens=3 the run is refused
  after its members, two of the three ending above chimax=5, at a peak
  of 744 MiB.
- **The members are the cost.** Member 0 fits in 4 updates (chi2 483.3
  to 0.977). The others, whose picks carry twice the noise's variance,
  run to 10, and their final chi2 reaches 173: from a start 10 percent
  rough over 40 m by 20 m on a line 300 m deep, sect. 5's inversion
  climbs slowly. One start like theirs, through start=, falls from
  chi2 629 to 65 in 10 updates and to 28 in 20, with 18 and 37 steps
  halved, at a peak of 754 MiB: its rays through the rough start fill
  more of the rows than the plain run's (300 MiB). At this size the
  checkerboard's inversion ends at chi2 2.61 after 10 updates, and
  chkout= below chkmin= leaves out 70825 of 103447 ground nodes.
- At chimax='s default the members whose chi2 ends above 5 are left
  out of the mean and the spread: here 18 of the 19 others, 7.92 to
  173, so the mean and the spread are member 0's and member 19's; with
  fewer than two left the run is refused, as at nens=3.
- **The tests:** the test file runs in 44.2 s on 4 threads (sect. 5,
  "Cost, measured").

## 9. Stations at their elevation on the surface profile

A station given the line's elevation lies on the line's profile, which
a grid's staircase of first ground nodes (sect. 1) lies below by up to
a node. Moved down to the staircase, such a station carries a static
of up to d1 over the top layer's speed that no node of the model
holds. So the surface every rule tests can be the profile itself.

**The surface.** $z_s$ holds the surface's depth at each column's x:
the grid's own, $o_1 + k\,d_1$ for the column's first ground row $k$
(sect. 1), or a profile's depth there, linear between the profile's
points and held at its end ones beyond them; NaN over a column with no
ground. Without a profile the surface is linear in $z_s$ between
columns. With one it is the profile itself, its depth at x, which lies
above the line between two columns at a convex vertex of the profile
between them: a station there, given the profile's elevation, keeps it
(B6). Where no point of the profile lies between two columns the two
are one line, and the line of $z_s$ is used, the same bytes. The tools
pass the surface as `fa_surf` (`tools/fbtime/fa_core.h`): $z_s$ and the
profile's points. Every test of "at or below the surface" reads it: a
station's placement (sect. 1), the start's 24 midpoints (sect. 2), and
the ray's steps, straight finish and rule of the air (sect. 3).

- A column whose profile lies below its first ground node by more than
  a billionth of d1 is refused: the grid's ground reaches above its
  surface.
- A column whose profile lies above its first ground node by more than
  d1 and a billionth is refused too: its band would be read at that
  node's slowness, and a station in it would take the fill's rise over
  more than a node, beyond the bands measured below. A grid made from
  the profile, ground at and below it, has its first ground node within
  d1 below the profile at every column. A station above the grid's
  first row, on a profile above it or given an elevation there, is
  refused: the grid holds no time above that row (B8). gbfbtomo's own
  grid begins at the highest of its columns' surfaces, so a station at
  a vertex of the profile between two columns, above every column,
  lies above its first row: fbtomo keeps it, and the march reads its
  time at that row (B6's fbtomo part, 0.09 m above it).
- **The band** between a column's first ground node and the profile
  is ground to every such test. Its slowness is that node's, the rule
  that reads an air corner as the first ground node below it (sect. 2).
- **The fill** (sect. 2) gives a station in the band its time. An air
  node $k$ rows above the first ground node $b$ takes $t_b + k\,(t_b -
  t_{b+1})$ where the node under $b$ is ground, accepted and earlier,
  so it rises at the arrival's own vertical slowness, and $t_b$
  otherwise, so a wave along the surface reaches it no later than $b$.
  The fill of the core's `ttfield`, $t_b$ plus the height at $b$'s
  slowness, rises at the full slowness whatever the arrival's angle:
  on B1's model it gave the stations on the profile the direct waves
  0.86 ms late on average between 5 and 26 m, 7.1 percent at 6 m. The
  fill's adjoint is sect. 4's.
- **The rays** (sect. 3): a step that ends above the surface by at
  most d1 is put on it, so a ray from a station in the band stays in
  the ground; one above it by more is in the air and the ray fails.
  On Z1's line (sect. 5) with its stations on the profile, 39 of 440
  rays failed without this rule and none with it.
  A source nearly a node above its first ground node stalled the rays
  from uphill where a chord between the stations lies above the
  profile, so that the straight finish is refused: the first ground
  node of a column beside it uphill is a row higher, its neighbour
  toward the source is air, and its start time is earlier than any
  ground neighbour's. A stall within the start steps toward the source
  (sect. 3), as B7 holds on a curved profile. On the vp_tomography
  example's full line, its stations on the profile, 13 of 64400 rays
  through the truth failed this way before this rule and none with it.

**surface=** is read in two forms (`tools/fbtime/fa_surf.c`): rows of
(distance, elevation), n1 = 2, two rows or more, each finite, the
distances rising; or a geometry station table, n1 = 6 (x, y, z, s, n,
id), whose points (s, z) are its rows of finite s and z, sorted by s,
the first row of each s kept, two or more. A table that has all four
keys line_x0, line_y0, line_ux and line_uy gives the line too. The
table's form is that of the topo= of gabbro-active's fbtomo (PR #17).

**fbtime** takes surface= as an option. With it a station given the
profile's elevation keeps it, and one given none lies on the profile.
Without it the surface is the grid's own, and the placement, the start
and the rays read the surface as before this section; the fill of the
air, which applies to every run, changes the times read at air nodes,
so a station's time whose sample reads air nodes (a station between
columns whose surfaces differ, or in the band), fieldout='s air nodes
and gradout= through them. Measured on the suite's runs against the
build before this section: 72 of fbtime's 135 outputs changed, all by
the fill (the times of A1 to A3's hill model, 64 runs, and its 2
gradout= files; F5's 4 runs; B2's fieldout= on the grid's own surface),
and the other 63, every output of F1 to F4, F6 to F8, R1 to R4, W1 and
Z3 among them, are the same bytes.

**Measured.**

- The march's own head-wave error, which the band does not change:
  500 m/s over 2000 m/s with the interface on a node row taking the
  mean of the two slownesses (F3's rule), stations on the first ground
  row, beyond the crossover, +0.795, +0.392 and +0.193 ms late at 1,
  0.5 and 0.25 m nodes, first order in the spacing.
- B1, the band on 0.5 m nodes: the stations on the profile are later
  than the same stations moved to the first ground row 0.4 m below by
  1.5424 ms beyond the crossover, against $2 h_b \cos i_c / v_1$ =
  1.5492 ms, and within 0.73 percent of the two-layer time from 5 m
  on. Against that time they are +0.390 ms on average beyond the
  crossover and the moved stations -1.152 ms, the march's own +0.39.
- **The band's near offsets,** a limitation measured, not fixed. A
  station more than half a node above its column's first ground node
  is about a sigma early at offsets of 5 to 15 m on the 2.5 m grid
  against the 0.625 m grid. On the vp_tomography example's full line,
  its stations on the profile and σ = 1 ms, the truth's times on the
  inversion grid less its times on the fine grid, each by gbfbtime
  with surface=, have medians of -1.05 ms at 5 to 10 m and -0.75 ms at
  10 to 15 m where either station is that far into the band, and
  -0.26 and +0.24 ms where neither is. At offsets up to 4 nodes (10 m)
  such picks are 430 of the 64400 (0.67 percent), their median -0.82
  ms, and 0.8 percent of the summed squared error (on the ci line 39
  of 1500, -1.13 ms, 4.8 percent). From 20 m on the median is -0.27 to
  +0.74 ms and the 90th percentile of the error 1.5 to 2.5 ms where
  either station is that far into the band, and -0.08 to +0.79 ms and
  1.4 to 2.7 ms where neither is.
- **Each with its own reference.** B7 measures against the path in
  the ground under its profile: from a source 2.4 m into the band the
  march is up to 10.7 percent late at 5 m downhill and 0.24 to 0.32
  percent early uphill. On B7's own profile the 2.5 m grid is later
  than the 0.625 m grid downhill (0.09 to 1.02 ms) and earlier uphill
  (0.40 to 1.30 ms from 10 m on), and the 0.625 m grid is itself up to
  1.25 ms late against the path uphill. So B7's late and the example's
  early do not contradict each other: the sign follows the direction
  and the reference. B7's bounds, the march within 12 percent and the
  paths never earlier than the path with no upper bound (+33.8 percent
  at 5 m today), pin today's error so that a change shows; they are
  not an accuracy target.

**Reference cases and tolerances** (tests/test_fbtime.py):

- B1, the band: 500 m/s over 2000 m/s, the interface on the node row
  10.4 m below the profile (the mean slowness there, F3's rule), 0.5 m
  nodes with one air row, so the profile at elevation 0 lies 0.4 m
  above the first ground row; a source at x = 0 and receivers every 2
  m to 120 m on the profile, surface=. Within 1 percent of $\min(d/v_1,
  d/v_2 + 2h\cos i_c/v_1)$ from 5 m on, h = 10.4 m and $\sin i_c =
  v_1/v_2$; beyond the crossover, the mean of the times less those of
  the stations moved to the first ground row within 0.1 ms of $2 h_b
  \cos i_c / v_1$, $h_b$ = 0.4 m. The mean against the two-layer time
  is printed, not held.
- B2, a flat profile through the first ground row, stations on it and
  at depth: the times, fieldout=, covout=, frechetout= and gradout=
  the bytes of the grid's own surface in the same build, and so again
  with the profile as a geometry station table, shuffled, with an s
  repeated. The comparison is within one build, not with the build
  before this section, whose fill differs (above); against that build
  the grid's own surface is the same bytes where no air node is read.
- B3, F5's hill with its profile given and the stations at its
  elevation: every time at least the straight line less 0.5 percent;
  on the far flank within 1 percent of the path in the ground under
  the profile and at most 0.1 percent shorter; from a source at the
  foot never shorter than that path and at least 3 percent later than
  the straight line; and none of the rays from the flanks and the foot
  (14) fails, since a failed ray is the straight segment across the
  flank. That no time runs through the air rests on the checks against
  the path in the ground.
- B5, refused by its line before the output exists: a profile below a
  column's first ground node, and surface= of n1 = 3.
- B6, a vertex of the profile between two columns: a grid of 9 by 11
  nodes, 0.5 by 2.5 m, o1 = -1, 1000 m/s at or below the profile at
  each column and air above; surface= (0, 0), (11.25, 1), (25, 0); a
  source at x = 0 on it and a receiver at the vertex, x = 11.25 m,
  elevation 1 m, above the line between the columns at 10 and 12.5 m
  (0.899 m). The receiver keeps its elevation and its time is within 1
  percent of the path in the ground, $\sqrt{11.25^2 + 1}/1000$ s.
  Measured: 0.194 percent early.
- B7, rays from a source deep in the band: 500 m/s on 2.5 m nodes,
  under the profile $2.4 + 0.07\,(x - 50) + 0.0005\,(x - 50)^2$ m, its
  points every 0.625 m (a slope of 5 to 9 percent over the receivers);
  the source at x = 50 m on it, 2.4 m above its first ground node, and
  receivers on it 5 to 20 m away on both sides; and so mirrored in x.
  No ray fails, by either solver. The march's times are at least the
  path in the ground under the profile less 0.5 percent and at most 12
  percent above it, uphill within 0.5 percent, and each row's weights
  sum to that path within 0.5 percent; the paths are never earlier
  than it and their rows sum to their times. Measured, the march:
  uphill -0.32 to -0.24 percent, downhill +0.83 to +10.67 percent (a
  station deep in the band takes its first ground node's time, the
  fill above); the paths: +0.01 to +0.13 percent uphill and +1.4 to
  +33.8 percent downhill, where the segment between the stations lies
  above the profile and the path goes down to the nodes and back.
  Before the rule of a stall within the start, 7 of the 14 rays of
  each case (every one uphill) failed.
- B8, refused by its line before the output exists, on 11 by 41 nodes
  of 1 m and 1000 m/s: a profile 1.5 m above its columns' first ground
  nodes, under two rows of air; a receiver at a vertex of the profile
  (19, 0), (20.5, 0.5), (22, 0), 0.5 m above the grid's first row,
  between two columns whose profile lies a third of a metre above it;
  and a source on a profile 0.5 m above the first row. A profile
  exactly d1 above the first ground nodes runs, its time within 1
  percent of the straight line's. Measured: 0.435 percent late.

**fbtomo** hangs its grid from surface= as sect. 5 says, and its
surface is the profile itself: a station keeps its elevation on the
profile, one given none lies on it, and lift moves a station down to it
only when the station is given above it, by at most dx= (sect. 5). On
a flat profile, which passes through the grid's first row, the suite's
cases (T1, D1 to D8, M1, T6, T7, B2) are the bytes of the build before
this section.

- **Measured** on the example's ci line (examples/vp_tomography, its
  config.json): the truth's times on the inversion grid (2.5 m) less
  its times on the 0.625 m grid, each through gbfbtime with surface=
  and the stations at the profile's elevation, are +0.160 ms a pick on
  average (rms 1.013 ms; -0.66 to +1.41 ms by receiver), and 0.495 ms
  earlier by receiver (0.157 to 1.481) than with the stations on the
  2.5 m grid's nodes in both. With the stations moved down to the 2.5
  m staircase, as sect. 5 placed them before this section, they were
  3.17 ms early a pick (1.46 to 5.17 ms by receiver). The example
  gives its stations the profile's elevation in the truth and in the
  inversion, and its own run gives the same +0.160 ms (its
  truth-times.rsf less times.rsf).

Reference cases (tests/test_fbtomo.py):

- B2, fbtomo's part: on a flat profile, the stations on it, the
  start's residuals (niter=0, resout=) are gbfbtime's through
  startout= on the grid's own surface within $10^{-12}$ s, and a
  station given the profile's elevation is one given none, the same
  bytes.
- B4, T2's picks with their stations at the profile's elevation: no
  station is moved down, and the profile as a geometry station table,
  reversed with rows repeated, gives the same bytes.
- B6, fbtomo's part: B6's profile with stations at its elevation on
  the vertex between two columns and on columns, two sources and
  eight receivers, niter=0: no station is moved down.

## 10. Shortest paths beside the march

`fbtime` has a second solver, solver=paths, beside the march of sect.
2 (solver=march, the default): the first-arrival times as the
shortest paths of a graph on the grid's nodes (Moser, 1991). The graph
is the one of gabbro-active's fbtomo (draft PR #17, its `rays.c`),
rewritten onto the march's nodes so that both solvers read one model
by one rule (`tools/fbtime/fa_paths.{h,c}`). A ray is then its path,
whose row is the exact derivative of its time; there is no adjoint.
`fbtomo` takes the same choice for every forward it runs (**gbfbtomo**,
below).

**The graph.**

- Its nodes are the grid's ground nodes. Each is joined to the node at
  every primitive offset $(d_i, d_j)$ of its star, $|d_i|$ and $|d_j|$
  at most star= (1 to 10, 5 by default) and their greatest common
  divisor 1, both ways: 4 offsets a way at star=1, 40 at 5 and 128 at
  10, in fbtomo's order.
- An edge's time is its length times the mean slowness of its 24
  midpoints, each read bilinearly with an air corner read as the first
  ground node below it. It is taken only when every midpoint is at or
  below the surface `fa_surf` (sect. 9: the profile where one is
  given, the line between columns otherwise), a billionth of d1 above
  it allowed: the rule of the march's start segments (sect. 2). Nor is
  it taken when a midpoint is in a pocket of air below its column's
  first ground node, by the rule of the rays (sect. 3): a point is air
  when its nearest node is. Each edge's time is kept once, at the node
  it starts from: the table holds 8 bytes a node and offset, 320 bytes
  a node at star=5.
- **A pocket of air** is so gone around, as the march goes around it,
  but the two see it half a spacing apart. The paths' pocket is the
  model's air by the nearest-node rule, which ends half a spacing
  outside its outer nodes. The march marches no air node, so its
  obstacle reaches the ground nodes next to the pocket, half a spacing
  wider on every side, and near a pocket the two solvers differ by
  that much (S9: 1.5 to 1.7 percent on 0.5 m nodes).
- A source or a receiver is joined to every ground node within star
  node spacings of it along each axis by the same rule, a station on a
  node included (its join is of length 0).
- The times are Dijkstra's from the source's joins. The heap holds each
  node once, ordered by (time, node), so a tie goes to the lower node,
  a node's time is lowered only by a strictly earlier path, and the
  bytes are the same on every run and at any thread count.
- A receiver's time is the least, over the reached ground nodes within
  star spacings of it whose segment to it is in the ground, of the
  node's time plus the segment's; or the direct segment from the
  source, when the two are within star spacings along each axis and
  the segment is in the ground, which wins a tie. A receiver no path
  reaches takes the field's largest time, the march's rule for ground
  it cannot reach, and its ray fails.
- The field written by fieldout= is the paths' times on the reached
  ground nodes, and the air filled as the march fills it (sect. 2 and
  9), by the march's own code (`fa_fill`, its reached nodes the
  paths'); ground no path reaches takes the largest time (S10). The receiver is
  read by its joins, not from the field, so the two solvers read a
  station in the band above the first ground nodes by different rules
  (the march by the fill of sect. 9), on purpose.
- **The row** of a pick is the derivative of its time with the path
  held: each segment of the path (the join to the receiver, the edges
  back through the predecessors, the join from the source, or the
  direct segment) gives its length over 24 to each of its midpoints,
  spread at the midpoint's bilinear shares, an air corner's share to
  the first ground node below it. It sums to the path's length. A
  receiver no path reaches takes the straight segment to the source,
  spread as `fa_ray` spreads a failed ray (sect. 3), by its code
  (`fa_shares_line`; a row's shares are merged by `fa_shares_row`, the
  rays' too), and
  `fbtime_failed` names it.
- **The bias bound.** On square nodes in a constant medium a path
  between two nodes is never early, and at most
  $1/\cos\!\left(\tfrac{1}{2}\arctan(1/r)\right) - 1$ late for star
  $r$: 8.2 percent at 1, 2.7 at 2, 0.489 at 5 and 0.124 at 10. Two
  neighbouring offsets of the star are a unimodular pair, so every
  node between their directions is reached by whole steps of the two,
  and their path is longest against the straight line, by
  $1/\cos(\gamma/2)$, at the middle of the angle $\gamma$ between
  them; the widest pair is the axis and its neighbour $(1, r)$,
  $\arctan(1/r)$ apart. On nodes of another aspect the
  widest pair decides it: on 2.5 by 0.5 m nodes (F5's grid), the star
  of 5 has no offset between $(5, 1)$, 45 degrees down, and the
  vertical, so a path steeper than 45 degrees is up to 8.2 percent
  late. In a medium that varies, the same few directions can only
  lengthen a path, and S2 and S3 hold 1 percent.

**gbfbtime.**

- solver= is march or paths; star= is 1 to 10 in either and is read by
  the paths only.
- order=, r0=, gradout= and wts= are the march's, and so is fresnel=,
  which widens the march's rays from the receivers' fields (sect. 6);
  with solver=paths each is refused by its line when it is given,
  naming solver=march, before anything is allocated or written (S7,
  S7b). fieldout=, covout= and frechetout= work with either solver.
- **mem=** (MB, 2000 by default) bounds the paths' estimate: the edge
  table, $n\,n_h \cdot 8$ bytes for $n$ nodes and $n_h$ offsets a way
  (and $8\,n_x$ for each column's first ground row),
  and for each thread its work, $33\,n$ bytes (the times, the
  predecessors, the heap and its places, the flags), and its field,
  $8\,n$. A run above it is refused before any of them is made, its
  estimate and the budget named. The march takes no estimate.
  `fa_paths_bytes` counts the table and one thread's work; the field
  is the caller's array, as the march's is, and the caller adds it.
- The sources run in parallel, a work each, one edge table shared and
  read only; the table's columns are made in parallel, each entry its
  own. Each pick's row is kept in its own slot and the rows are summed
  in source order, as the march's are (sect. 3), so the bytes are the
  same at any thread count. One more line on stderr gives the star and
  the edges taken.

**gbfbtomo.**

- solver= (march, the default, or paths) and star= (1 to 10, 5 by
  default, refused off it with either solver) choose the solver of
  every forward the tool runs: member 0's inversion, each member's,
  the checkerboard's times and its inversion, and the coverage (sect.
  5 and 8). With the paths each ray is its path and its row the
  path's, put on the coarse nodes as a ray's row is ($G_c = G_f P$).
- **One table a model.** Each pass of the inversion (the start, an
  update, a halving) puts $P\,s$ on the fine nodes and makes its edges
  once (`fa_edges`), into the arrays the table held for the pass
  before, which are kept for a model of the same grid and star; the
  threads share it read only. Then each source's paths (`fa_paths`),
  each pick's time at its best join (`fa_path_time`) and, with an
  update to come, its path's row (`fa_path_ray`). The coverage and the
  checkerboard's times make a table for their own model. The
  checkerboard frees it, and with either solver its threads' marchers
  or paths' work and their fields, before its inversion makes its own,
  so one table is held at a time and its forward's arrays are not held
  beside the inversion's estimate. A kept table rewrites every edge, each
  column's first ground row and the count of edges, and its forward is
  the bytes of a fresh table's (P6).
- method=adjoint, the adjoint of the march (sect. 7), and fresnel=,
  which widens the march's rays from the receivers' fields (sect. 6),
  are refused with solver=paths, each by its line ("method=adjoint is
  the adjoint of the march; give solver=march", "fresnel= widens the
  march's rays; give solver=march"); fresnel= when it is given, as
  fbtime's.
- secout='s directions are the gradient of each source's field at the
  nodes of a row (sect. 8), with the paths the paths' field;
  wayout= and twoway= are the march's rule. The note of sect. 5 on the
  march's straight-ray start against the crossover is the march's and
  not printed with the paths; one line on stderr gives the star and
  the edges taken.
- **mem=.** The inversion's estimate (sect. 5) takes each thread's work
  as the paths', $33\,n$ bytes, in place of the marcher's 25, and adds
  the edge table; so does the coverage's (sect. 8). A run above it is
  refused before the work, the line naming the table's share. The
  field each thread holds, $8\,n$, is counted as it is with the
  march.
- The members, the checkerboard and the coverage keep their order, and
  each pick's time and row are kept by the pick, so the bytes are the
  same at any thread count (P3).

**Measured** on the vp_tomography example's fine grids, a gradient
of 800 + 4 z m/s at 0.625 m, four sources and a receiver every 2.5 m,
at 4 threads: on the ci line's 977 by 433 nodes the paths took 1.3 s
and 189 MB at most (the march 0.1 s and 47 MB), on the full line's
3217 by 561 nodes 5.4 s and 804 MB (the march 0.2 s and 198 MB), the
edge table 551 MB of it. The paths were 0.2 and 0.3 ms later on
average than the march.

**When to choose shortest paths.** Measured on the two synthetic
examples, the paths' accuracy did not pay for their cost: over the
nodes both masks keep, their median relative error was 0.5 point
below the march's on `vp_tomography`'s ci line (9.8 against 10.2
percent; thin rays, an ensemble and a checkerboard, the stations on
the profile) and 0.1 below on `first_arrival_tomography`'s default run
(12.7 against 12.8), and 4.5 points above it on its layered run (11.6
against 7.1, at the same weight, choose=chi's $\lambda$ = 13.895);
over each one's own mask it was 1.0 and 0.2 points below the march's
on the first two (8.6 against 9.6, 13.4 against 13.6) and 2.2 above
on the third (9.9 against 7.7); and the paths took 10, 4.7 and 12
times the march's wall time at 4 threads (123 s against 12 s on the
first).

**Reference cases and tolerances** (tests/test_fbtime.py), each run
with solver=paths and with solver=march beside it:

- S1, constant velocity: 1000 m/s on 1 m nodes, five sources each to
  the other 40 stations of a 40 m line on the surface (fbtomo's F1):
  the paths never early, to 1e-9, and at most 0.5 percent late; the
  march within 0.4 percent. And a source at a corner of 41 by 41 nodes
  to every node: the paths never early and at most the bound of star=5
  late. Measured: on the surface both exact to rounding (under 1e-15);
  from the corner the paths 0 to +0.4890 percent, the bound, the march
  -0.397 to +0.225 percent.
- S2, a gradient (F2): $v = 500 + 25 z$ on 0.5 m nodes, S1's line:
  within 1 percent of $\tfrac{2}{k}\,\mathrm{asinh}\!\left(\tfrac{k
  d}{2 v_0}\right)$ from 5 m on, both solvers. Measured: the paths
  +0.079 to +0.373 percent, the march -0.093 to +0.207.
- S3, two layers (F3): 600 m/s over 2400 m/s at 8 m on 0.5 m nodes,
  the node row on the interface taking the mean of the two slownesses
  (F3's rule of sect. 2), S1's line: within 1 percent of $\min(d/v_1,
  d/v_2 + 2h\cos i_c/v_1)$ from 5 m on, both solvers. Measured: the
  paths 0 to +0.848 percent, the march 0 to +0.980.
- S4, a valley (F4): the profile (0, 6), (20, 0), (40, 6), 1000 m/s on
  0.25 m nodes, surface= the profile, a source and a receiver at its
  two ends: within 1 percent of $2\sqrt{20^2 + 6^2}/1000$ s, both
  solvers. Measured: the paths +0.070 percent, the march +0.923.
- S4b, B3's flank by the paths (Review Focus 2): B3's checks (sect.
  9), at the foot never shorter than the path in the ground to 1e-9,
  and none of the 14 paths fails. Measured: the far flank +0.000 to
  +0.051 percent against the path in the ground under the profile (the
  march -0.040 to +0.040), at the foot 0 to +0.475 percent (the march
  +11.694 to +13.933). And R4's receiver beyond a column of air, which
  no path reaches: its path fails, its row is the straight segment,
  35.4 m, and its time is the field's largest.
- S5, a symmetric line of 1000 m/s, three sources 10 m apart and
  receivers on the surface and between nodes at 7.5 m depth: the
  paths' times, covout= and frechetout= the same bytes at 1 and 4
  threads and on two runs (Review Focus 4), and solver=march the bytes
  of no solver=. Measured: the same bytes.
- S6, the rows are the derivative: three picks through $v = 1000 + 20
  z$ with a block of 1600 m/s, on 1 m nodes; for each, the node of the
  largest weight in its row has its slowness raised by 1e-6 of itself,
  and $|\delta t - \mathbf{row}\cdot\delta s| \le 10^{-6}|\delta t|$.
  Measured: the paths 6.1e-9, 5.3e-9 and 5.0e-9; the march's rows,
  printed and not held, 7.0e-2, 1.18 and 8.5e-2 (its rays follow its
  gradient, sect. 3).
- S7, refused by their lines, one line each, before the output exists:
  star= 0 and 11, solver= of another name, and order=, r0=, gradout=
  and wts= with solver=paths.
- S7b, fresnel= with solver=paths, a run otherwise, refused by its line,
  one line, before the output and covout= exist.
- S8, mem= (Review Focus 3): 1001 by 1001 nodes at star=5 under mem=100
  are refused by one line before the output exists: "solver=paths
  needs about 345 MB, 306 MB for the edge table and 39 MB a thread for
  1 thread, more than mem=100", the process staying under a quarter of
  the table (15 MB measured); 101 by 201 nodes run under mem=50 and are
  refused under mem=2.
- S9, a pocket of air: 1000 m/s on 0.5 m nodes, 121 by 61, air at x =
  29 to 30.5 m and 10 to 20 m deep (4 by 21 nodes, narrower than the
  star of 5); the picks (20, 15) to (40, 15) m and back and (21.3,
  12.2) to (38.7, 17.6), whose straight segments cross the pocket, and
  a receiver inside it. The paths are never earlier (to 1e-9) than the
  way around the pocket's edge by the nearest-node rule, the box x
  28.75 to 30.75 m and 9.75 to 20.25 m deep, over or under it to two
  of its corners and along its side, and within 1 percent of it; no
  row of theirs has weight on a pocket node; the receiver in the pocket
  fails, its row the straight segment (9.75 m) and its time the
  field's largest on the ground. The march is held within 1 percent of
  the way around its own obstacle, the box through the ground nodes
  next to the pocket, x 28.5 to 31 m and 9.5 to 20.5 m deep. Measured,
  against 22.8402, 22.8402 and 21.0150 ms around the edge (20, 20 and
  18.2187 ms straight): the paths +0.539, +0.539 and +0.681 percent
  (before the pocket rule, straight through it, -12.0 to -13.2); the
  march +0.216, +0.239 and +0.292 percent against its box (23.1717,
  23.1717 and 21.3655 ms), +1.671, +1.694 and +1.965 against the edge,
  printed and not held. A source of the march within r0 of a pocket is
  not tested here: the march's start segments test the surface alone.
- S10, the fill of the air: 1 m nodes, 81 by 41, a surface stepped
  between elevations 0, 3, 1 and 6 m over $v = 1000 + 20\,(z + 6)$, z
  the depth below elevation zero, sources at x = 10 and 70 m: every
  air node of each solver's fieldout= is $t_b + k\,(t_b - t_{b+1})$ of
  its column's own ground times where $t_{b+1} < t_b$, and $t_b$
  otherwise, within $10^{-12}$ relative (exactly at a source's own
  column, where the fill is 0), both branches met. Measured: no
  departure (0) for either solver; the paths' fill of 418 nodes risen
  and 142 at $t_b$, the march's 415 and 145. A paths fill of $t_b$
  alone fails it (0.19).

**gbfbtomo's reference cases** (tests/test_fbtomo.py):

- P1, the I1 case of fbtomo's PR #17: exact times of 800 m/s on its
  line(5, 21, 40), every one of five sources over 40 m of a flat
  surface to every one of 21 receivers at another position, dx=1 and
  zmax=16, method=rays: every node maskout= keeps within 2 percent of
  800 m/s, by either solver. Measured: the start fits the picks (chi2
  below 1e-28), no update, and the 41 nodes kept, the surface's row,
  which the rays along it cover, at 800 m/s to rounding.
- P2, T1's case by the paths (sect. 5): T1's picks, exact and with its
  0.5 ms of noise, inverted with solver=paths at the default niter=:
  chi2 per pick at most 1 at the end, the start's v0 and g within T1's
  1 percent of the truth, and Vp within the same 1 percent over the
  ground nodes the paths cover by one dx= or more. Measured: the start
  fits already, chi2 0.0305 (exact) and 0.0917 (noisy) by the paths,
  0.0020 and 0.0630 by the march, so no update is taken; v0 and g
  within 0.000 and 0.000 percent (exact), 0.022 and 0.373 (noisy); Vp
  over the 2785 covered nodes at most 0.027 and 0.043 percent from the
  truth.
- P2b, an inversion by the paths: T1's exact picks from start= T1's
  truth times 0.9, at the default niter=, by either solver: at least
  one update, chi2 per pick at most 1 at the end, and the rms of Vp /
  truth - 1 over the nodes covered by one dx= or more at most half the
  start's. Measured: by the paths chi2 259.4 to 0.0889 in one update,
  the rms 0.500 percent against the start's 10.013 over 2387 nodes; by
  the march 253.3 to 0.0882, 0.495 percent over 2389. With each path's
  row replaced by its straight line's (a scratch mutation) P2b fails;
  with each share moved one node row down it passes (0.438, 0.563
  percent), measured with three halvings. From a constant start of
  660 m/s, T1's mean over the grid, the paths level off at chi2 5.483 after 10 updates (161 nodes
  covered): their first arrivals run along the flat surface, no path
  samples depth, and the updates cannot build the gradient below it.
  The march goes from 85.87 to 0.662 after 10 (2152 nodes covered);
  with three halvings it stopped on a rise at 3.614 after 3 (875). The
  paths' stall is their own illumination from this start, which the
  march's rows, reaching depth, do not share; no test holds it.
- P3, P2's exact picks with nens=3 and checker=4 by the paths: every
  output, vp.rsf and resout=, misout=, startout=, sdout=, covout=,
  secout=, wayout=, chkout= and maskout=, the same bytes at 1 and 4
  threads. The members, from perturbed starts and noisy picks, take 0
  to 5 updates to chi2 0.9966 at most, and the checkerboard's inversion
  4, from 12.86 to 0.8924, so the paths' rows are inverted.
- P4, refused by their lines, one line each, before the output exists:
  method=adjoint and fresnel= with solver=paths, and star=11.
- P5, mem=: P1's line at dx=0.1, 65205 nodes, on one thread under
  mem=1, refused by each solver's estimate. Measured: the march about 4
  MB, the paths about 25 MB, "20 MB of it the edge table of
  solver=paths"; the difference is the table, 19.90 MB, and the work
  in place of the marcher's, 0.50 MB, within the rounding of the lines.
- P6, the table kept for the next model. gbfbtomo's outputs give a
  forward through a kept table no exact comparison from outside:
  start= and gbfbtime read Vp and take its inverse, which need not be
  the slowness the inversion held. So a probe built by the test from
  `tools/fbtime`'s sources fills one table for $v = 1000 + 20 z$ under
  a surface of $3 + 2\sin(x/8)$ m on 61 by 31 nodes of 1 m, then for
  the same with a block of 1600 m/s, then with a pocket of air too,
  keeping its arrays. For each, the edges and the fields, times and
  rows of three sources' paths at five receivers are the bytes of a
  fresh table's on the same model, and not those of the first model.
  Measured: 57173 and 54775 edges taken, 59604 and 59492 bytes the
  same.

## 11. The pick table of three columns, a layered start, and the weight's choice

**The table.** Both tools read a pick table of n1 = 3, (xs, xr, the
time), beside the forms of sect. 1: `delaytime`'s head-pick form, as
gabbro-active's fbtomo (draft PR #17) read it. Its distance is $|x_r -
x_s|$, and both stations are on the surface at their x, as in the n1 =
4 form: a NaN elevation, which with surface= is the profile itself
(sect. 9). Each tool reads a row by `fa_pick_get`
(`tools/fbtime/fa_picks.{h,c}`), which both share with the time's
column (`fa_pick_tcol`), and everything after the reading is the n1 =
4 form's: so a table of n1 = 3 gives the bytes of its n1 = 4 form with
the distance $|x_r - x_s|$, in every output of either tool.

- `fbtime` writes the table back as it came, n1 = 3, its time the
  third column.
- `fbtomo` leaves out a pick with $x_s = x_r$, the zero offset of
  sect. 5, whose distance $|x_r - x_s|$ is 0.
- A table of any other n1 is refused by the line that names the four
  forms.

**The layered start (refractor=, v1=).** `fbtomo` starts from
`delaytime`'s refractor model in place of the fitted gradient, as
fbtomo's draft PR #17 did:

- refractor= is `delaytime`'s output, n1 = 3 (the delay, the
  refractor's velocity $v_2$ and its depth below the surface) by its
  nodes along the line at $o_2 + i\,d_2$, $d_2$ above zero when there
  are two nodes or more; and v1= is the velocity above it, in m/s,
  above zero, as `delaytime`'s v1=.
- **The fill.** A node whose $v_2$ or depth is not finite, whose $v_2$
  is not above v1= or whose depth is not above 0 (`delaytime` writes
  depth 0 where its refractor is no faster than v1) takes $v_2$ and
  the depth linear between the usable nodes about it, held beyond the
  first and the last usable one. One line on stderr counts them: "K of
  N refractor= nodes have no depth or no v2 above v1=; filled from
  their neighbours". With no usable node the run is refused.
- **The start** at each coarse node, at x and z' below the profile's
  surface (negative in the air): the depth h and $v_2$ linear in x
  between the nodes and held beyond the end nodes, and $v = v_1$ for
  $z' < h$, $v_2$ for $z' \ge h$, held to [vmin, vmax] as the other
  starts are and counted on the start's line. Two layers only, as in
  PR #17; the delay is not read.
- refractor= and start= are two starts, and given together they are
  refused; refractor= without v1=, v1= without refractor=, and direct=
  with refractor= are refused, each by its line: direct= chooses where
  the fitted start takes its surface speed, and with start= or
  refractor= there is no fitted start, so it does not apply. The
  sizing notes (sect. 5) are printed as with start=, from the direct
  waves' fit.
- An ensemble's members perturb the layered start as they perturb a
  start= (sect. 8), $v (1 + \phi)$, and their line names no $v_0$ and
  g.

**The weight's choice (choose=).** choose=none (the default) keeps
sect. 5's schedule, λ falling from lam0= by lamfac= to lammin=. With
choose=lcurve or choose=chi, λ is one weight, taken from a ladder:

- **The ladder.** Rung i of nlambda= (8, 3 or more) has the weight
  $\lambda_i = \text{lmax}\,(\text{lmin}/\text{lmax})^{i/(n_\lambda -
  1)}$, lmax= 100 and lmin= 1 by default, $0 < \text{lmin} <
  \text{lmax}$, the smoothest first. Each rung runs niter= updates of
  the inversion (either method= and either solver=) at its weight alone,
  from the model of the rung before it (the first from the start), the
  start the reference of every rung ($\bar s$ and the damping's
  model, sect. 5). A rung does not stop at chi2 1, so that the weaker
  rungs show what fitting below the noise costs in roughness; it keeps
  the inversion's other stops, and with method=rays an update whose
  chi2 rises is halved and the rung stops as sect. 5 says. So with
  method=rays chi2 never rises down the ladder, and a rung whose
  weight cannot lower it keeps the model of the rung before it.
- **The L-curve** (Hansen, 1992, SIAM Review 34(4):561-580): rung i is
  the point $(x_i, y_i) = (\ln\sqrt{N\chi^2_i}, \ln R_i)$, the
  misfit's norm without Huber's weights against the roughness R, the
  norm λ multiplies, $J$'s roughness term being $\tfrac12\lambda^2
  R^2$:
  $$R^2 = \frac{N}{M}\left(\left\|\frac{D_x s}{\bar s}\right\|^2 +
  hv^2\left\|\frac{D_z s}{\bar s}\right\|^2\right).$$
  choose=lcurve takes the interior rung of greatest signed curvature
  through its two neighbours,
  $$k_i = \frac{-2\,(a_x b_y - a_y b_x)}{|a|\,|b|\,|c|},$$
  a the step into it, b the step out and c the chord across it, PR
  #17's rule: a corner turns from the flat run of the smooth rungs up
  to the steep run of the rough ones, and k is positive there. A rung
  whose $|a|\,|b|\,|c|$ is not finite and above $10^{-12}$ is left out
  (two rungs at one model, or a roughness or chi2 of 0), the first
  rung of a tie wins, and when none is left the middle rung, $n_\lambda
  / 2$ counted from 0, is taken. PR #17 took $\ln(\text{misfit} +
  10^{-12})$ and $\ln(R + 10^{-3})$; the offsets are left out here, as
  R is this tool's own measure, and a point that is not finite is left
  out instead.
- **choose=chi** takes the smoothest rung of chi2 per pick at most 1,
  or the roughest when none is, PR #17's rule.
- **The weight is then fixed**, lam0= and lammin= set to it and
  lamfac= to 1, for member 0, every member and the checkerboard (sect.
  8): member 0 runs from the start as with choose=none, with its stop
  at chi2 1. One line on stderr gives the ladder, its updates per rung,
  chi2 and R from the smoothest rung to the roughest, the rung the rule
  takes and its weight; lcurveout= writes the ladder, (λ, chi2, R) by
  rung, n1 = 3, the smoothest first, `fbtomo_columns` naming them.
- lam0=, lamfac= and lammin= are refused with choose=lcurve and
  choose=chi, and nlambda=, lmax=, lmin= and lcurveout= with
  choose=none; nlambda= below 3, lmin= and lmax= not $0 < \text{lmin}
  < \text{lmax}$, and niter=0 are refused with a ladder.
- The ladder costs nlambda= inversions of niter= updates before member
  0's: on C1's picks 0.3 s by the march.

**Reference cases.**

- N1 (tests/test_fbtime.py), on S10's stepped surface over its
  gradient: 36 picks from three sources, as (xs, xr, the time) and in
  their n1 = 4 form, by either solver: the times, fieldout=, covout=
  and frechetout= the same bytes, and the table back with n1 = 3, xs
  and xr as they came. Measured: the same bytes with both solvers.
- N1 (tests/test_fbtomo.py), T1's noisy picks (sect. 5) as (xs, xr,
  the time) and in their n1 = 4 form: vp.rsf, resout=, misout=,
  startout= and covout= the same bytes with the fitted start by the
  march and by the paths (no update; the start fits), and from P2b's
  start (sect. 10) by the rays (1 update) and by method=adjoint (2
  updates); a table of n1 = 5 refused by its line before the output
  exists. Measured: the same bytes in all four.
- N2 (tests/test_fbtomo.py), PR #17's tests 20 and 21: the model
  (0.01, 2400, 4), (0, 1, 0) and (0.01, 2400, 6) on nodes 20 m apart
  from 0, v1=800, on P1's line (sect. 10) at dx=1 and ncell=1,
  niter=0: stderr has the fill's line, "1 of 3 refractor= nodes", and
  startout= is 800 m/s above the depth and 2400 at it and below at
  every node of every column (to $10^{-12}$), the depth linear in x
  from 4 m to the filled 5 m at x = 20 m and on to 6 m at 40 m and
  held beyond; with solver=paths and with method=adjoint startout= is
  the march's bytes; with nens=2, pert=0 and niter=0 the mean is the
  layered start's bytes and the spread 0, and the ensemble's line names
  no $v_0$ and g. Measured: every node of the rule's; at x = 20 m 800
  m/s to 4 m and 2400 from 5 m.
- N3, refused by their lines, one line each, before the output exists:
  a refractor= of no usable node, refractor= without v1=, refractor=
  with start=, v1= without refractor=, direct= with refractor=, and a
  refractor= of n1 = 4.
- C1 to C3 on T1's picks with its 0.5 ms of noise at sigma=0.0005,
  from P2b's start (T1's truth times 0.9, chi2 4053 at the start), the
  march, lmax=1000:
  - C1, choose=lcurve: lcurveout= holds the eight weights of the rule
    to $10^{-12}$, chi2 never rises down the ladder, and the rung on
    stderr is the corner the test computes from lcurveout= by the rule
    above, at its weight. Measured, (λ, chi2, R) from the smoothest:
    (1000, 17.46, 0.1264), (372.8, 2.524, 0.1703), (139.0, 1.162,
    0.1917), (51.79, 0.9866, 0.2151), (19.31, 0.8231, 0.2933), (7.197,
    0.7888, 0.5412), (2.683, 0.7775, 1.144) and (1, 0.7762, 1.195)
    (each rung took 1 to 10 updates); the curvatures of rungs 2 to 7
    -0.003, 2.324, 1.428, 0.532, 0.037 and -0.022; the corner rung 3,
    λ = 138.95, in 0.6 s. Member 0 at that weight goes from chi2 4053
    to 0.9585 in one update. With three halvings rungs 6 to 8 kept the
    fifth's model, their updates raising chi2, and the corner was rung
    4, λ = 51.7947.
  - C1b, choose=lcurve on P1's line, whose start fits exactly: every
    rung keeps it, chi2 $1.5\times10^{-29}$ and R = 0 on each, no
    curvature is computed, and the rung is the middle one, the fifth
    of eight, λ = 7.197.
  - C2, choose=chi: the ladder the bytes of C1's, chi2 above 1 on the
    first three rungs and at or below it on the rest, and the rung on
    stderr the smoothest at or below 1. Measured: rung 4, λ = 51.7947,
    one rung rougher than C1's corner on these picks.
  - C3, choose=lcurve with nens=3 and checker=4: stderr states the
    weight, member 0's line gives λ 138.95 to 138.95, and vp.rsf,
    misout=, sdout= and chkout= are the bytes of choose=none with lam0=
    and lammin= at that weight and lamfac=1; every output, lcurveout=
    too, the same bytes at 1 and 4 threads. Measured: the same bytes;
    the members end at chi2 0.9585 to 2.075, the checkerboard at 5.577
    after 6 updates, its seventh raising chi2 still after six
    halvings.
- C4, refused by their lines, one line each, before the output exists:
  lam0= with choose=lcurve, nlambda= and lcurveout= with choose=none,
  nlambda=2, lmin= at lmax=, and niter=0 with choose=chi.
- C5, choose=chi by solver=paths and by method=adjoint on C1's picks at
  the default lmax=100: each runs and takes the rung of the rule from
  its own lcurveout=. Measured: by the paths chi2 0.917 to 0.7375, rung
  1, λ = 100, in 6.3 s; by the adjoint 1.145 to 1.004, no rung at or
  below 1, so the roughest, rung 8, λ = 1, in 0.5 s.

## 12. Another run's agreement, the full model for the wave tools, and jointvs' rows

Three outputs of gabbro-active's fbtomo (draft PR #17), ported to this
tool's nodes, its mask (sect. 8) and its axes (sect. 1).

**Another run's agreement (agree=, maxdiff=).** agree= is another
run's Vp on this run's grid, its vp.rsf or its full= (below), float or
double, as from another start (start= or refractor=, sect. 5 and 11).
It is one more rule of the mask:

- A ground node is left out where agree='s value $v_a$ is not above 0,
  or where $|v - v_a| > \text{maxdiff}\,(v + v_a)/2$, v the mean model
  (vp.rsf) as written (sect. 8), maxdiff= 0.2 by default, above zero.
  PR #17's rule.
- The mask's line counts the nodes the rule leaves out, each rule's
  count on its own as before: ", N disagree with agree= by more than
  maxdiff=0.2". The line is sect. 8's and ends with its section; it is
  unchanged without agree=.
- agree= changes maskout= and jvsout='s rows (below), and nothing
  else: vp.rsf, full= and the other outputs are those of the run
  without it. Given without maskout= and jvsout=, it is read and
  checked and changes nothing, as covmin= and the other rules do.
- **The grid** is checked before any inversion, after the start is
  made and before an output is opened: n1 and n2 this run's, d1 and d2
  within $10^{-6}$ of a spacing of dx=, o1 within $10^{-6}$ of a
  spacing of 0 and o2 of this run's, and top_elevation (0 when the
  file has none, sect. 1) within $10^{-6}$ m of this run's. Otherwise
  the run is refused by one line that names this run's grid, before
  any output exists. PR #17 checked the grid after its whole inversion
  and ensemble had run, and did not check o1.
- maxdiff= without agree=, and maxdiff= not above zero or not finite,
  are refused.
- The coverage's memory (sect. 8) counts agree='s grid as a ninth fine
  array.

**The full model (full=)** is the unmasked model for gabbro-wave's
`acoustic2d` and `elastic2d`: vp.rsf with each air node the first
ground node below it in its column, on vp.rsf's axes and
top_elevation, in m/s (`fbtomo_unit`). PR #17 filled its cells so.
full= is float whatever the pick table's type, unlike the tool's other
outputs, its values vp.rsf's rounded to float: the wave tools read
float data only, refusing any other ("must hold float data; run dd
first", gabbro-wave's `src/wave/waveio.c`).

- The wave tools read a model of depth down axis 1 and x on axis 2, in
  metres, two samples or more on each axis, every value positive and
  finite, and full= is that, its depth from o1 = 0 at the highest
  surface of the grid's columns (sect. 1). The air filled, the model's
  top is flat at that surface: a wave tool's free=y surface is its
  first row.
- vs is not written: `elastic2d` takes its own vs=.

**Rows of refraction for jointvs (jvsout=, jvscells=, jvsdepth=,
jvswin=, jvsx=).** jvsout= writes rows of P refraction for the core's
`jointvs`, in its data table's form (the core's
`docs/specs/joint-vs-v1.md` sect. 4): n1 = 7, (frequency, value,
sigma, type, mode, cell, depth) = (0, Vp, sigma, 4, 0, k, d), the
header key `fbtomo_columns` naming them, double for a double pick
table and float otherwise.

- jvscells= is `jointvs`' cells table, n1 = 5 (ix, iy, x, y, surface
  elevation), one cell or more; cell k is its row k from 0. A cell's
  place along the line is
  $(x - \text{line\_x0})\,\text{line\_ux} + (y - \text{line\_y0})\,\text{line\_uy}$
  when surface= is a geometry station table with the four keys
  (sect. 9), as PR #17 placed it, and its x, column 2, as the
  distance otherwise. Its elevation is not read: the depths are below
  surface='s profile, which is `jointvs`' depth below a cell's surface
  where the cell's elevation is the profile's there.
- jvsdepth= is a comma list of 1 to 32 depths below the profile, in
  metres, each above zero. PR #17 read 32 and dropped the rest without
  a word; here more are refused.
- **The window** of cell k and depth d: the ground nodes whose x is
  within jvsx= of the cell's place and whose depth below the profile
  at their column is within jvswin= of d, each bound $10^{-9}$ of a
  spacing wider. jvswin= is two of the grid's depth spacings, 2 dx=,
  by default (PR #17's 2 dz), and jvsx= five node spacings, 5 dx=;
  each above zero.
- **A row** is written where the mask (sect. 8, agree= among its
  rules) keeps one node or more of the window and half or more of its
  ground nodes. Its value is the mean Vp of the kept nodes as vp.rsf
  holds them; its sigma is the larger of 0.05 and their mean sdout=
  over vp.rsf with nens= 2 or more, and 0.1 with nens=1. With an
  ensemble at the default sdmax=0.05 the mask keeps no node of a larger
  spread, so every row's sigma is 0.05; a larger sdmax= lets the spread
  show (V2).
- `jointvs` takes these rows beside rows of dispersion, or alone with
  its mindisp=0: at its default, mindisp=2, it drops a cell of fewer
  than two rows of dispersion, and with every cell dropped refuses the
  run ("no cell carries data", V4).
- The rows come cell by cell and, within a cell, in jvsdepth='s order.
  A window that gives no row is left out, and with no row the table
  has n2 = 0. One line on stderr gives the rows written of the cells
  times the depths, the window, sigma's rule and how the cells were
  placed.
- jvsout= makes the coverage and the mask as maskout= does, with or
  without maskout=, and their memory is counted as for maskout=; the
  mask's own line comes with maskout= only.
- **Refused,** each by its line, before any output exists: jvscells=,
  jvsdepth=, jvswin= or jvsx= without jvsout=; jvsout= without
  jvscells= or jvsdepth=; jvswin= or jvsx= not above zero or not
  finite; a depth not above zero, not finite or not a number, or more
  than 32; and jvscells= not of n1 = 5.

**Reference cases** (tests/test_fbtomo.py):

- G1, T1's noisy picks (sect. 5) with nens=2, so that vp.rsf is the
  members' mean: agree= its own run's full=, float, gives maskout= the
  bytes of the run without it, and the mask's line counts 0
  disagreeing; from a float table at maxdiff=0.2 and at $10^{-9}$,
  with the full= and with its values written as double, and from a
  double table at 0.2, whose vp.rsf is double. Measured: the same
  bytes in all five, 1352 of 4125 ground nodes left out by the other
  rules.
- G2, agree= twice the float table's full= on its axes and key: every
  ground node NaN in maskout=, and the line counts them all
  disagreeing. Measured: 4125 of 4125.
- G3, P1's line (sect. 10): agree= the full= of a dx=2 run against
  dx=1, and the dx=1 run's full= with top_elevation 1 m off, o1 half a
  spacing off and o2 $10^{-3}$ of a spacing off: each refused by its
  line, the one line on stderr, before any output exists (vp.rsf,
  maskout= and full=); a grid off by $10^{-9}$ in o1, o2 and the key is
  taken. The line: "agree= is another run's Vp on this run's grid: n1
  = 17 and n2 = 45 nodes, d1 = d2 = 1 m, o1 = 0, o2 = -2 m and
  top_elevation 0 m, each within 1e-6 of a spacing and the key within
  1e-6 m".
- G4, refused by their lines: maxdiff= without agree=, and maxdiff=0.
- U1, T1's noisy picks, a double table, under a tent of a profile, 0 m
  at x = -20 and 420 m and 6 m at 200 m, so that the grid has air, two
  updates: full= is float while vp.rsf is double, positive and finite
  at every node, vp.rsf's values rounded to float on the ground nodes,
  and each air node its column's first ground node, on vp.rsf's axes
  and top_elevation, in m/s. Measured: 274 air nodes of 4785 filled;
  full= 600.0 to 739.9 m/s.
- V1, P1's run with three cells at x = 10, 20 and 30 m (column 2) and
  jvsdepth=2,4, the mask keeping every ground node (covmin=0 and
  twoway=n): six rows (0, value, 0.1, 4, 0, cell, depth), cell by cell
  and depth by depth, each value within 2 percent of 800 m/s, and the
  rows those the test computes by the rule; `fbtomo_columns` names the
  columns. With P1's default mask, which keeps the surface row alone
  (41 nodes), the half rule: no row at jvsdepth=2,4, an empty table
  (each depth-2 window keeps 11 of its 55 ground nodes), and at
  jvsdepth=0.5,1 with jvswin=1 the three rows of depth 0.5 alone (11
  of 22 kept, against 11 of 33 at 1 m). Measured: each value 800 m/s,
  P1's start fitting the picks.
- V2, P1's run with nens=3, pert=0.3 and sdmax=10: each row's sigma
  the larger of 0.05 and the mean sdout= over vp.rsf of its kept nodes,
  as the test computes, with rows on both sides of 0.05; vp.rsf,
  jvsout=, maskout=, sdout= and full= the same bytes at 1 and 4
  threads. Measured: twelve rows (three cells by the depths 1, 4, 8
  and 12 m), ten at 0.05, and 0.1118 and 0.2230 at 8 and 12 m under the
  cell at 30 m.
- V3, 33 depths refused by their line, and 32 run.
- V4, the core's `jointvs` reads V1's rows with its cells by its
  smallest call that reads a data table and attaches them to cells,
  `mindisp=0` (its default drops a cell of fewer than two rows of
  dispersion), `hang=fixed th=2,2 ndeep=0 betas=1 niter=1 nprobe=0`:
  it runs, and every row is a P refraction on its cell. Measured:
  "data: 6 rows: p_refraction 6; cells with data 3, ... with a P datum
  3", exit 0.
- V5, a geometry station table as surface=, with line_x0 = 500 m,
  line_y0 = 1000 m and (line_ux, line_uy) = (0.6, 0.8), a profile of
  1.5 m relief, and start= of Vp rising 5 m/s a metre along the line
  (frame=ground, ncell=1, niter=0): three cells 7 m off the line, their
  column 2 near 500 m, placed by the keys at 10, 20 and 30 m, and the
  rows those the test computes there. Measured: the cells at 10.000006,
  20.000006 and 29.999976 m (their float coordinates), values 752.5,
  802.44 and 847.5 m/s at both depths; each window holds 10 columns,
  not 11, as each place lies up to $2.4\times10^{-5}$ m past a node,
  which so falls just outside one bound.
- V6, refused by their lines, one line each, before the output exists:
  jvscells=, jvsdepth=, jvswin= and jvsx= without jvsout=; jvsout=
  without jvscells= or jvsdepth=; a depth of 0, one below 0 and one
  not a number; jvswin=0, jvsx= below 0; and jvscells= of n1 = 4.

## 13. The second example: a layered start and agree= on a refractor with a hidden zone

`examples/first_arrival_tomography` is gabbro-active's fbtomo example
(draft PR #17, its spec's sect. 6 and that section's amendment of
2026-12-27) ported to `fbtime` and `fbtomo`: its model, its line, its
noise seed and its tolerances, E1 to E10, here L1 to L10. It is the
first inversion from refractor= (sect. 11) beyond the tests, which
take it at niter=0.

**The line.** 60 receivers 2 m apart on 0 to 118 m and 15 sources
8 m apart on 1 to 113 m, every source into every receiver, 900 picks,
under the surface $e(x) = 100 + 1.5\sin(2\pi x/90) + 0.6\sin(2\pi x/31
+ 1)$ m. An overburden of $400 + 40z$ m/s, z below the surface, on a
2400 m/s refractor whose top is $h(x) = 8 + 2\sin(2\pi x/80 + 0.5)$ m
down; a 1500 m/s zone on 54 to 66 m in the refractor's top 6 m (the
seen zone); and a 1200 m/s zone on 20 to 44 m, 8 to 14 m below the
refractor's top (the hidden zone).

**The flow.**

- The picks: `fbtime`'s times through the truth on 0.25 m nodes, air
  above the profile, by the march (solver=march) under surface=, the
  stations on the profile (sect. 9), as the n1 = 4 table; plus normal
  noise of 1 ms from numpy's `default_rng(84)`, PR #17's draws pick by
  pick, each time at least $10^{-4}$ s.
- The layered start: the picks at offsets of 30 m or more as (xs, xr,
  the time), and `delaytime v0=2000 v1=600 ddel=8 dslo=40`, PR #17's.
- Three runs of `fbtomo`, each single (nens=1), on one grid: surface=
  the profile at the truth's columns, dx=1, ncell=1, zmax=40 and
  sigma=0.001. The default: the tool's start (direct=y) and schedule.
  The layered: refractor= `delaytime`'s model, v1=600, choose=chi.
  The agreed: the layered run with agree= the default run's full=,
  maxdiff=0.2, which changes its mask alone (sect. 12).
- "Kept" is a ground node that maskout= keeps (not NaN): with one run,
  coverage of covmin=1 times dx= and the rule of both ways (sect. 8),
  and for the agreed run agree= too. PR #17's "supported" was a cell
  of 3 rays or more within 10 percent of spread over its built-in
  ensemble of seven runs.

**The claims**, PR #17's values (`check.py`, which prints each value
and exits 1 when one fails), with h the refractor's depth below the
surface:

- L1, the layered run: the median relative error of Vp over its kept
  nodes at most 10 percent.
- L2, its overburden more than 2 m above the refractor ($0 < z < h -
  2$): the median error at most 8 percent.
- L3, its refractor 1 to 4 m below its top ($h + 1 \le z < h + 4$),
  outside 50 to 70 m: the median Vp within 10 percent of 2400 m/s.
- L4, the seen zone: kept nodes there, their median Vp at least 15
  percent below L3's.
- L5, the hidden zone: at most 10 percent of its nodes kept.
- L6, the layered run's rms residual (resout=) at most 1.5 ms.
- L7, at least half of L2's region kept between the outermost sources,
  1 to 113 m.
- L8, the default run: the median error over L2's region at most 8
  percent.
- L9, the default run's rms residual at most 1.5 ms.
- L10, the agreed run: its kept nodes a strict subset of the layered
  run's, none in the hidden zone, and their median error below the
  surface at most 8 percent.

**Measured**, seed 84: L1 7.7 percent over 1242 nodes; L2 3.3 over
661; L3 2215 m/s over 165; L4 1399 m/s over 72, 37 percent below L3's;
L5 0.0 percent of 144; L6 1.018 ms; L7 91 percent of 729; L8 5.9
percent over 661; L9 1.214 ms; L10 1056 of 1242 nodes, 6.8 percent,
none in the hidden zone. Every claim holds.

- The layered run: `delaytime` read 506 head picks at an rms residual
  of 1.10 ms, its $v_2$ 2639 m/s at 0 m falling steadily to 1984 at
  120 m (median 2263, for 2400) and its depth 6.62 to 10.22 m (for 6
  to 10). The start's chi2 per pick is 13.66 (the default start's
  21.82); the ladder runs from chi2 8.044 at $\lambda$ = 100 to 0.909
  at 1, and choose=chi takes rung 4, $\lambda$ = 13.895 at 0.986, rung
  3 ending at 1.241; member 0 reaches 1.037 in 4 updates, the fifth
  raising it still after six halvings. The default run reaches 1.473
  in its 10 updates.
- Not claimed: the default run reads the refractor at 1904 m/s (211
  nodes of L3's region) and keeps none of the hidden zone; unmasked
  the hidden zone is 2114 m/s from the layered start and 2281 from the
  default, for 1200. Where the two agree, the 90th percentile of the
  error is 41 percent, and they agree on 98 of the 309 nodes of L3's
  region. The mask keeps 246 of the layered run's nodes off by 30
  percent or more, 226 of them within 2 m of the refractor's top, and
  agree= removes 43 of them.
- **With an ensemble, rule by rule**, measured once and not claimed
  (`check.py` does not hold it):
  - The run: seed 84, nens=7 in all three runs, with the tool's
    default members (pert=0.1, eps=0, lx and lz of 4 and 2 coarse
    cells, so 4 m and 2 m at ncell=1), and sdout=, covout= and wayout=
    written.
  - The coverage and both-ways rules (sect. 8) are member 0's, the
    same run as with nens=1. The mask without the spread is computed
    from covout= (1 m of ray or more, covmin=1 at dx=1) and wayout=
    (3, crossed both ways, each node its own coarse node at ncell=1).
    With sdout= over vp.rsf at most sdmax=0.05 added, it gives maskout=
    node for node.
  - L3's region, the 309 nodes 1 to 4 m under the refractor's top:
    - the coverage and both-ways rules keep 165 of them, as with
      nens=1;
    - the spread rule removes 149 of those 165, their spread over the
      mean 5.25 to 28.9 percent (median 12.6), and the 16 it keeps, at
      1.4 to 4.9 percent, read a median of 1433 m/s;
    - of the 144 nodes the coverage rules leave out, 84 are above
      sdmax too.
  - The layered run's 152 kept nodes within 2 m of the top that are
    off by 30 percent or more are all below sdmax: their spread over
    the mean is 0.9 to 4.9 percent (median 3.4).
  - agree= (sect. 12) left out 3 nodes the other rules kept, of its
    165 disagreeing nodes, all 3 among those 152 and none of L3's
    region. So L10 holds with nens=7 (846 of 849 nodes, 6.1 percent),
    where L3 fails (1433 m/s on 16 nodes).

  The other 149 of the 152 nodes are a smooth model's bias at a sharp
  contrast, and they pass the spread rule and agree= alike. That bias
  is a question of resolution, which a checkerboard (checker=, sect. 8)
  measures and this example does not run; `examples/vp_tomography`
  runs one.
- **The seeds.** At the noise seeds 1 to 4 the claims do not all hold:
  L3 reads 2020, 1972, 2244 and 2041 m/s, failing at 1, 2 and 4; L1 is
  11.0 and 10.5 percent at 1 and 2; L10's median is 9.9, 10.3, 8.0 and
  8.8 percent, failing at 1, 2 and 4, its subset and its hidden zone
  holding. L2 and L4 to L9 hold at every seed. So the layered run reads
  the refractor 6 to 18 percent low across the seeds 1 to 4 and 84,
  where PR #17's read it 4 to 11 percent high, seed 4 failing E3. The
  tolerances are PR #17's and are not relaxed here.
- The run takes 4.8 s for `gb run` at 4 threads (5.3 to 6.0 s at the
  seeds 1 to 4), and 4.9 s for the run and for `gb repro` each in the
  gate's flow examples.
