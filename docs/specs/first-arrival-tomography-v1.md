# First-arrival tomography, v1

Updated 2026-12-30 16:10 MST

A Vp grid under a 2-D land line from its first breaks, with how far
it can be trusted. The core picks the first breaks (`fbpick`) and
fills the geometry (`geometry`), and `picktable` joins them into a
pick table; the tools here turn that table into first-arrival times
through a grid and, later, into the grid itself. Each section is a
tool's specification: its rule, its reference case and its
tolerance, written before its code. Sections 1 to 4 are the grid,
the pick table, `fbtime`, its rays and the adjoint of its march; the
inversion follows with its tool, section 9 the stations at their
elevation on the line's surface profile, and section 10 the shortest
paths beside the march.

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

**The pick table.** A row per pick, float or double, in one of three
forms:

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
The distance column is carried
as it is; the times are computed from the positions.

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
  fourth for n1 = 4, the sixth for 6 and 7) replaced by the computed
  time: the same n1, type, keys and rows in order. fieldout= writes the
  fields, (n1, n2, the sources) in the order the sources first appear,
  double for a double grid and float otherwise, `fbtime_unit="s"`.
- The sources run in parallel, one to a thread at a time; the fields
  are written in source order, so the bytes are the same at any thread
  count. One line on stderr gives the picks, the sources and the
  grid's nodes.
- Refused before anything is written: a station by the rules of sect.
  1; a table of n1 other than 4, 6 or 7; a grid that is not one (an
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
  problem that the inversion linearises: at each marched node the
  gradient's length is the node's slowness.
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
  whatever its spacings; when it stalls ($|\nabla t|$ below $10^{-12}$ s/m) farther than r0= node
  spacings from the source, or when a step ends in an air node. Within
  them a stall steps toward the source, the descent of the start's
  straight rays (sect. 2): a first ground node whose one earlier
  neighbour is air, beside a source in the band (sect. 9), has a
  gradient of 0. A point is in an air node when the node nearest it is air
  and lies below its column's surface (a pocket of air), when that
  node is above its column's surface and the point is above the
  surface too, or when the point is over a column with no ground. A
  failed ray is replaced by the straight segment from receiver to
  source, spread the same way, and its row is flagged `failed`. No
  ray is looped on: every ray ends. (Review Focus 2.)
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
    source (none fails), in 0.01 s. The unreachable receiver's ray
    fails, counted once, and its row is 35.4 m long, the straight
    distance.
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
  refused: the grid holds no time above that row (B8).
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
  On a line sloping 0.05 with a 6 m wave on it (2.5 m nodes), its
  stations on the profile, 39 of 440 rays failed without this rule and
  none with it.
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

## 10. Shortest paths beside the march

`fbtime` has a second solver, solver=paths, beside the march of sect.
2 (solver=march, the default): the first-arrival times as the
shortest paths of a graph on the grid's nodes (Moser, 1991). The graph
is the one of gabbro-active's fbtomo (draft PR #17, its `rays.c`),
rewritten onto the march's nodes so that both solvers read one model
by one rule (`tools/fbtime/fa_paths.{h,c}`). A ray is then its path,
whose row is the exact derivative of its time; there is no adjoint.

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
- order=, r0=, gradout= and wts= are the march's, and with
  solver=paths each is refused by its line, naming solver=march.
  fieldout=, covout= and frechetout= work with either solver.
- **mem=** (MB, 2000 by default) bounds the paths' estimate: the edge
  table, $n\,n_h \cdot 8$ bytes for $n$ nodes and $n_h$ offsets a way
  (and $8\,n_x$ for each column's first ground row),
  and for each thread its work, $33\,n$ bytes (the times, the
  predecessors, the heap and its places, the flags), and its field,
  $8\,n$. A run above it is refused before any of them is made, its
  estimate and the budget named. The march takes no estimate.
- The sources run in parallel, a work each, one edge table shared and
  read only; the table's columns are made in parallel, each entry its
  own. Each pick's row is kept in its own slot and the rows are summed
  in source order, as the march's are (sect. 3), so the bytes are the
  same at any thread count. One more line on stderr gives the star and
  the edges taken.

**Measured** on the vp_tomography example's fine grids, a gradient
of 800 + 4 z m/s at 0.625 m, four sources and a receiver every 2.5 m,
at 4 threads: on the ci line's 977 by 433 nodes the paths took 1.3 s
and 189 MB at most (the march 0.1 s and 47 MB), on the full line's
3217 by 561 nodes 5.4 s and 804 MB (the march 0.2 s and 198 MB), the
edge table 551 MB of it. The paths were 0.2 and 0.3 ms later on
average than the march.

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

