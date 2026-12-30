# Checks of a Sub-Step

`Morph_LS_Checks`
([`src/lib/levelset/Morph_LS_Checks.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_Checks.f90))
compares the fluid region at the start and at the end of a sub-step of the regression: the walls that touched and the
islands of propellant that burnt out, the change of the fluid's volume and the volume the burning faces swept, and the
spans next to held anchors that collapsed, and the faces whose wall nodes became inert. It turns what it finds into
the events the regression reports; the two volumes are a balance for the caller.

## The fluid region

The caller gives $\psi$ on its active blocks: the field whose positive side is the fluid inside the inert bodies,
$\min(\max(\phi_{P0}, \phi), \phi_I)$ as `Morph_LS_Psi` composes it ([Inert Bodies and Start-Up](startup.md)). A node
with $\psi > 0$ is fluid, one with $\psi \le 0$ is solid ($-0.0$ too), as `Morph_LS_Contour` reads $\phi$
([Front and Distance](front.md)). The two fields compared, $\psi_\text{prev}$ and $\psi$, are on the same slots. The
sub-steps of the regression give $\psi$ before and after the step of the level set, on the blocks of the start of the
sub-step, and $\psi$ before and after a reinitialisation ([Regression Sub-Steps](substep.md)). A $\psi_\text{prev}$
moved to the slots of a new set of blocks by `Morph_LS_Grid_Remap` has a NaN at every node of the blocks just
activated.

### The terms

The fluid of the nodes is read on the items of the grid:

- a node of an active block;
- the east edge $(i, j) \to (i+1, j)$ and the north edge $(i, j) \to (i, j+1)$ of the whole grid, each of the block
  of node $(i, j)$;
- the cell $(i, j)$, of the block of its corner $a$, with the corners $a = (i, j)$, $b = (i+1, j)$,
  $c = (i+1, j+1)$, $d = (i, j+1)$.

An item (a term) enters when all its nodes lie in active blocks, by the grid's flags as the contour reads them, and
are finite in $\psi_\text{prev}$ and in $\psi$. The ghosts toward an inactive block are extrapolated, finite, and not
read; a block just activated has a NaN in $\psi_\text{prev}$ and does not enter. No node of such a block changes
sign: it lies at least the band's margin less the stroke from the front, and the contour refuses a front at the edge
of the band ([Narrow Band](narrow-band.md), [Band That Follows the Front](band-follow.md)). A block the band switches
off may hold nodes that changed: an island that burnt out leaves its blocks far from every front. The two fields are
therefore compared before the band is updated. The corner $c$ of a block's north-east cell lies in the diagonal
block, which the ghost layers do not hold: the first node of every active block is gathered from all the ranks for
it.

### The index

The shape of the fluid is read from its Euler characteristic, the number of fluid regions minus the number of their
holes:

$$
\chi = n_\text{nodes} - n_\text{edges} + n_\text{cells} - n_\text{saddles},
$$

with $n_\text{nodes}$ the fluid nodes, $n_\text{edges}$ the edges with both ends fluid, $n_\text{cells}$ the cells with
four fluid corners, and $n_\text{saddles}$ the cells whose saddle is joined. A cell is a saddle when $a$ and $c$ have
one sign and $b$ and $d$ the other; it is joined when its centre

$$
\frac{((\psi_a + \psi_b) + \psi_c) + \psi_d}{4} > 0,
$$

the contour's rule: its fluid diagonal is then one more edge. The region the contour bounds retracts cell by cell
onto these nodes, edges and cells, so $\chi$ is its Euler characteristic, at the edge of the grid too.

| What happens in the fluid | Regions | Holes | $\Delta\chi$ |
|---|---|---|---|
| two fluid regions join | $-1$ | 0 | $-1$ |
| a ring of fluid closes round an island | 0 | $+1$ | $-1$ |
| an island of propellant burns out | 0 | $-1$ | $+1$ |

### Where the shape changes

The change of $\chi$ is read place by place, so that a touch in one place and an island gone in another are both
seen. The change of each term that enters goes to one of its nodes whose sign changed:

- a node's own term to the node;
- an edge's to its lower node if that one changed, else to the other;
- a cell's to the first of its corners $a$, $b$, $c$, $d$ that changed.

Two changed nodes are neighbours when they are at most one apart along each axis of the grid. A group is the set of
nodes reached from neighbour to neighbour, and its change $\Delta\chi_G$ is the sum of its nodes' (a changed node
whose own terms sum to 0 still joins its neighbours). No edge and no cell has nodes of two groups, so $\Delta\chi_G$
is the change of $\chi$ where that group alone changes. A saddle whose centre alone changed side, none of its corners
changing, is a group by itself. Then

$$
n_\text{touch} = \sum_{G:\ \Delta\chi_G < 0} \bigl(-\Delta\chi_G\bigr), \qquad
n_\text{gone} = \sum_{G:\ \Delta\chi_G > 0} \Delta\chi_G .
$$

Where no node goes back from fluid to solid, two fluid regions that join or a ring that closes round an island give 1
in $n_\text{touch}$ (the walls that touched), and an island that burns out gives 1 in $n_\text{gone}$. A touch and an
end in the same sub-step are both seen; only within one group do they cancel. A node that goes back from fluid to
solid ($\psi_\text{prev} > 0$, $\psi \le 0$) is counted in $n_\text{back}$. Every rank gathers the changed nodes of
all the ranks and joins them into groups by itself.

<figure>
  --8<-- "docs/theory/regression/images/checks-touch-gone.svg"
  <figcaption>A sub-step of stroke h on the unit test's grid: ψ of two round ports 1.1h apart at its start, and of a ring port round an island of propellant 0.95h in radius. The zero level at the start (dashed), the fluid at the end (filled) and the nodes that turn from solid to fluid (amber): the two ports join and the island burns out, and Morph_LS_Checks_Fluid gives ntouch = 1, ngone = 1 and nback = 0 (1 and 0 for the two round ports alone, 0 and 1 for the ring port alone).</figcaption>
</figure>

### The contacts

At the tip of propellant thinner than a cell the grid's nodes can join or part where no two faces meet: a whole
tooth on a grid inclined to its axis gives a touch, then an island burnt out, while its two flanks are still apart.
The wall of the start tells a meeting of two faces from these. `Morph_LS_Checks_Contacts` takes the groups of
`Morph_LS_Checks_Fluid` (with `groups`: each group's change and its nodes; a saddle whose centre alone changed by the
node of its corner $a$) and keeps as a contact a group $P$ where one of these holds, with $R = 2h$ and
$A = 2°$:

- an island gone ($\Delta\chi_G > 0$) with a node of an island's wall within $R$ of a node of $P$: a closed chain
  with the propellant inside, clockwise on the wall of the start (the fluid on its left), its signed area below 0;
  a bore, the gas inside, is not one, nor a chain of area 0;
- the sides whose middle lies within $R$ of a node of $P$ (nonzero at the start, two at least), their directions
  $t$ read on the wall of the start: $(\pi - \arccos \min_{i<j} t_i \cdot t_j)/2 \le A$;
- the feet on the wall of the start: from each node $p$ of $P$, at $q = p$ and after each of up to 32 moves of
  $q$ to the place between its two feet given below (while that place lies within $3h$ of $p$), the half-angle
  $(\pi - \arccos(u \cdot v / |u||v|))/2$ between the ways $u$, $v$ to the two feet is at most $A$.

The feet of $q$ are read on the distance that remains to be burnt, not on the distance alone: two faces that burnt
different thicknesses do not meet halfway. A side of length $L$ has burnt $D(s) = D_m + g\,(s - L/2)$ at $s$ from its
first node: $D_m$ its displacement, $g$ its slope along the wall, limited as the speed's
([The limited slopes](velocity.md#the-limited-slopes)) and cut to $\pm 0.95$: a steeper side is read at $\pm 0.95$, its
foot and its $D$ there, while its exact least lies farther toward the end that burnt more, at that end once $|g| \ge 1$.
Over the sides of 13395 sub-steps of 3128 burn-back runs used to check this rule, the largest $|g|$ was 0.225: none came
near the cut. The distance that remains from its points
to $q$, $|x(s) - q| - D(s)$, is least at $s = a + b\,g/\sqrt{1 - g^2}$, in $[0, L]$, where $a$ is the coordinate of $q$
along the side and $b$ its distance from the side's line on the propellant's side, 0 behind it: with $g = 0$ the nearest
point. A foot is that point where it is inside its side, at an end of an open chain, or at a node where the two sides
that meet both have theirs, and only where $q$ is not behind the side: a face burns into its own propellant, the far
face of a slot does not reach $q$. At a node each of the two sides gives a foot, with its own $D$.

The first foot $f_1$ is the one of least remaining distance, the second $f_2$ the least of those at least
$\max(|f_1 - q|, h/2)$ from it. With $l = |f_2 - f_1|$ and the displacements $D_1$, $D_2$ at the feet, the place is
at $(l + D_1 - D_2)/2$ from $f_1$, where as much remains to be burnt from either foot, nearer the face that burnt less:
the fronts meet there at the contact (before it, burning on at their rates, they would meet nearer still to the slower
face). The place is kept $h/2$ off either foot (halfway
where $l < h$), so that $q$ has a direction to both; a $q$ within $10^{-6}h$ of a foot, a node on a face that does not
burn, gives no angle, and the moves go on from it.

$n_\text{touch}$ and $n_\text{gone}$ of the events count the contacts' changes; the other groups are no event and
are counted in `nfalse` ([Regression Sub-Steps](substep.md#what-the-regression-keeps)). $A$ is a constant of its own,
not `fin_angle`. A caller reads `nfalse` as a sign of the wall, not as an error: many groups that were no contact mean
tips of propellant thinner than a cell, which the grid does not resolve.

On a set of scenes (a sample: whole teeth of 2.5° to 20°, rounded tips, fillets, ports of 12 to 96 sides, a port
above a face, a C-shaped port, curved fins, grains; three grid offsets, three inclinations, strokes of 0.1, 0.3 and
0.5 cells per sub-step) the count alone stopped 661 runs falsely and 452 rightly; with the rule 0 and 452, and none of
those 452 contacts was missed. On 918 runs of closed bores of 4 and 6 teeth with no contact (three grid offsets, three
inclinations, three strokes) the rule stopped none. Over 6103 runs (these scenes; teeth, ports and fins whose speed varies
along the wall or between faces; ports beside a mirror plane or the casing; the bores) the first stop of every run is
the one an independent implementation of the rule gives from the run's own walls.

What the rule leaves out:

- a tooth cut off at its base (its flanks slower than its bottom): no event, rightly. In the scenes measured the
  piece cut off was at most 0.625 cells$^2$ and 2.00 cells tall, burnt within 0.292 cells of stroke;
- a few contacts the count does see. On 4284 runs of two walls that meet (two ports, a port or a fluid corner above a
  flat face, parallel and tapered webs, a C-shaped port, ports cut by a mirror plane or the casing; equal or unequal
  speeds, a speed varying along a wall or jumping at the contact) the count sees 4194 contacts, and 4 of them give no
  contact event: two ports cut by the mirror plane through their centres and half a port above a flat face, 7 and 17
  cells apart, one burning at 0.35 of the other's speed (in the second a face that burns out stops the run first), and
  two ports 31 cells apart, each burning at 1 on one side of the contact point and at 0.9 or 0.65 on the other. Four
  more, ports 7 cells apart at the ratio 0.35 on a mirror plane or above a face, give it one to three sub-steps after
  the count, at most 0.6 cells of stroke later in this sample;
- a contact the count of the fluid never sees: two walls less than a cell apart at the start, a wall that meets its
  own image in a symmetry plane, a grain or a fin that vanishes all at once within one sub-step. These need events
  of their own, read from the geometry.

### The volume

$\Delta V$ (`dvol`) is the change of the volume of the fluid, cell by cell, from the polygon of the zero level. The
fluid of a cell is the polygon of its fluid corners and of the points of its edges where $\psi$ changes sign, taken
counter-clockwise from $a$ in the cell's own coordinates (0 to $h$ from $a$). An edge from node $p$ to node $q$ holds
its point at $h\,\psi_p / (\psi_p - \psi_q)$ from $p$ (`Morph_LS_Edge_Cross`, from the lower node: $p$ itself where
$\psi_p = 0$, $q$ where $\psi_q = 0$). A saddle that is not joined holds two triangles: the triangle of $a$, then that
of $c$ (of $b$, then of $d$, where $b$ and $d$ are the fluid ones). Over the vertices $(x_k, y_k)$ in order, the last
followed by the first, the shoelace sums

$$
c_k = x_k\,y_{k+1} - x_{k+1}\,y_k, \qquad S = \sum_k c_k, \qquad M = \sum_k c_k\,(y_k + y_{k+1}),
$$

run from 0 (both triangles of a saddle in one sum) and give the area $A = S/2$ and the first moment $M/6$ about the
cell's lower side. The volume of the fluid of the cell is $A$ in the plane, and in the meridian plane

$$
V = 2\pi\,\bigl((r_a\,A) + M/6\bigr), \qquad r_a = x_{0,2} + (j - 1)\,h,
$$

$2\pi$ times the first moment about the axis: the grid's second axis is the radius, $x_{0,2}$ its first node, and
$r_a$ the radius of $a$, on row $j$. $\Delta V$ is the sum, over the cells that enter, of the volume in $\psi$ less
the volume in $\psi_\text{prev}$. The sums go in
block order (`ordered_sum`, [Ranks and Threads](../../development/parallel.md)): the same bits on any number of ranks
and threads.

### The swept volume

`Morph_LS_Checks_Swept` gives the volume the burning wall faces swept in the sub-step, from the places of the wall
nodes at its start and at its end ([Wall Nodes](wall-nodes.md)). The sides of the chains are taken in order (an open
chain's node $k$ to $k+1$, a closed chain's also its last to its first), one per wall face; over the burning ones, in
order,

$$
V_\text{swept} = \sum_{\text{burning sides}} \delta_s\,\frac{A_s^\text{prev} + A_s}{2},
$$

with $\delta_s$ the displacement of the face in the sub-step and $A_s$ the side's area: its length
$L = \sqrt{\Delta x\,\Delta x + \Delta y\,\Delta y}$ in the plane, $2\pi\,(\bar r\,L)$ in the meridian plane with
$\bar r = (r_k + r_{k+1})/2$. It is the trapezoid of the areas at the start and the end of the sub-step, second order
in its stroke. The two volumes, $\Delta V$ and $V_\text{swept}$, are a balance for the caller and give no event.

### The spans next to the held anchors

A caller holds the corners of its mesh blocks (`hold` of the wall nodes' step: an anchor on a held node stays on
it). `Morph_LS_Checks_Spans` gives `SPAN_BLOCKEDGE` when a span next to a held anchor has collapsed: the mesh block's
face there needs a new mesh. It reads the spans of the chains:

- an open chain's from its first node to its first anchor, from anchor to anchor, and from its last anchor to its
  last node;
- a closed chain's from anchor to anchor, the last one across the chain's start; none in a closed chain without
  anchors.

A held node that is not an anchor bounds no span: it lies inside a span, where the passings keep the spacing, until
an anchor reaches it. The length of a span is read, not its single sides, since the wall nodes keep their
proportions. A span with a held anchor at either end has collapsed when the sum of its sides' lengths falls below a
quarter of the same sum at the reference places:

$$
\ell < \tfrac14\,\ell_\text{ref},
$$

with $\ell$ the sum, in order from its first side, of the lengths of its sides now, and $\ell_\text{ref}$ the same sum
over the same sides (the same nodes) at the reference places `x_ref`: the places at the start, or at the last
remeshing. The collapsed spans give one `SPAN_BLOCKEDGE` event: its count the number of spans, its face the first
side of the first span, numbered as the swept volume's sides, with the stroke. It is a state, not a change: each
sub-step that ends with a span collapsed gives it.

### The faces that become inert

`Morph_LS_Checks_Inert` compares the wall nodes' inert flags at the start and at the end of a sub-step: a node is
inert where it lies on the casing or on an inert plane and the propellant is gone there ([Wall Nodes](wall-nodes.md)).
A side of the chains is inert where both its nodes are. The sides inert at the end and not at the start give one
`FACE_INERT` event: its count the sides, its face the first of them, numbered as the swept volume's sides, with the
stroke. A node's flag is computed at every step from its place, so a side may become inert again.

### The fins that vanish all at once

A fin is a piece of propellant between two straight stretches of the wall that face each other across it, or between
one stretch and a symmetry plane: when the faces burn parallel to themselves they meet along their whole length at
once, and the wall that is left needs a new mesh. `Morph_LS_Checks_Fin_Pairs` finds the pairs on the wall of the start
(the start's step 9, [Start of the Regression](start.md)); `Morph_LS_Checks_Fins` compares them with the
accumulated displacement at the end of each sub-step.

A run is a maximal stretch of consecutive sides of a chain whose directions turn by at most $0.5°$ from its first
side's (a side of zero length ends it); a closed chain's runs start at a side that turns by more than that from the
one before it. Its length $L$ is the sum of its sides'; $\mathbf a_0$, $\mathbf a_1$ are its first and last nodes,
$\mathbf d$ the unit direction of $\mathbf a_1 - \mathbf a_0$, $\mathbf n = (d_y, -d_x)$ the normal on the
propellant's side, $\mathbf m$ its middle. Runs with $L \ge 2h$ pair, for each run $A$ with each later run $B$ of its
chain, then with each symmetry plane, where:

| | Two runs $A$, $B$ | A run $A$ and a symmetry plane ($\mathbf p$, unit normal $\mathbf u$) |
|---|---|---|
| angle | half-angle $\tfrac12\operatorname{atan2}(\lvert\mathbf d_A\times\mathbf d_B\rvert, -\mathbf d_A\cdot\mathbf d_B) \le 45°$ | $\operatorname{atan2}(\lvert\mathbf d_A\cdot\mathbf u\rvert, \lvert\mathbf d_A\times\mathbf u\rvert) \le 45°$ |
| facing | $(\mathbf m_B - \mathbf m_A)\cdot\mathbf n_A > 0$ and $(\mathbf m_A - \mathbf m_B)\cdot\mathbf n_B > 0$ | the plane on $A$'s propellant side: $-v\,\mathbf u\cdot\mathbf n_A > 0$, $v = (\mathbf m_A - \mathbf p)\cdot\mathbf u$ |
| overlap | $B$ projected on $A$'s line, clipped to $A$: at least $2h$ | |
| nothing between | the segment from the overlap's middle on $A$ to its foot on $B$ crosses no side of any chain but those of $A$, $B$ and the sides next to their ends | the segment from $\mathbf m_A$ to the plane, likewise |
| gap $g$ | the least distance between the overlap of $A$ and $B$ | the least of $\lvert(\mathbf a_0 - \mathbf p)\cdot\mathbf u\rvert$, $\lvert(\mathbf a_1 - \mathbf p)\cdot\mathbf u\rvert$ |
| begin $b$ | $g/2$ | $g$ |
| stroke $s$ | $(s_A + s_B)/2$ | $s_A$ |

$s_A$ is the largest accumulated displacement over $A$'s sides (each side's that of its wall segment). A pair of
half-angle at most `fin_angle` (2° by default; a plane pair: the angle) fires when $s \ge b - h/2$: the two faces,
moved parallel to themselves, meet first at $b$, and the event comes half a cell before it. A pair built at
`fin_angle` exactly fires: the comparison allows $2^{-30}$ rad above it, which covers the rounding of the half-angle,
at most $1.6\times10^{-16}\,X/h$ rad with $X$ the wall's largest coordinate, for $X$ up to $5.9\times10^{6}\,h$, and is
$1.1\times10^{-7}$ of the $0.5°$ to the first angle that must not fire. The pairs that fire give one `FIN_CONSUMED`:
its count the pairs, its face the first side of the first one's $A$, with the stroke. It is a state, as
`SPAN_BLOCKEDGE`: each sub-step that ends with a pair fired gives it, and it stops the call. The caller then gives the
wall anew (a new start on a new mesh); a call made without it advances one sub-step and returns the event again. A
tooth whose flanks meet at a point within `fin_angle` (begin 0) fires in the first sub-step: such a mesh asks for a
new one at once.

Not covered: two different chains facing each other across the propellant are not paired. Their walls meet as two
walls that touch, `FRONTS_MERGE` (`test_morph_ls_checks`, `events_of_step`: "two walls that touch give one
FRONTS_MERGE"; `test_morph_regression_advance`, `ports`: two ports that burn into each other); the sides of every
chain block the way between the faces of a pair.

### The events

`Morph_LS_Checks_Events` turns the counts of the contacts ([The contacts](#the-contacts)) and the ends of the open
chains into events,
appended in this order, each with the accumulated stroke:

| Event | Code | Given by | When | Count | Face |
|---|---|---|---|---|---|
| `FRONTS_MERGE` | 4 | `Morph_LS_Checks_Events` | $n_\text{touch} > 0$: two walls became one | $n_\text{touch}$ | 0 (none) |
| `PATCH_CONSUMED` | 3 | `Morph_LS_Checks_Events` | $n_\text{gone} > 0$: islands burnt out, their closed walls gone | $n_\text{gone}$ | 0 |
| `PATCH_CONSUMED` | 3 | `Morph_LS_Checks_Events` | ends of open chains alive at the start of the sub-step and dead at its end: finished where the front left the symmetry plane they slid on ([Wall Nodes](wall-nodes.md#the-end-of-a-wall)) | the ends | the wall face of the first, in chain order, a chain's start before its end |
| `SPAN_BLOCKEDGE` | 2 | `Morph_LS_Checks_Spans` | spans next to a held anchor collapsed | the spans | the first side of the first |
| `FACE_INERT` | 1 | `Morph_LS_Checks_Inert` | sides whose two nodes became inert | the sides | the first of them |
| `FIN_CONSUMED` | 10 | `Morph_LS_Checks_Fins` | fin pairs of half-angle at most `fin_angle` with $s \ge b - h/2$ | the pairs | the first side of the first one's $A$ |

!!! note "The events emitted today"
    `Morph_Events` ([`src/lib/base/Morph_Events.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/base/Morph_Events.f90))
    defines twelve event codes. Only these five, `FACE_INERT`, `FIN_CONSUMED`, `FRONTS_MERGE`, `PATCH_CONSUMED`
    and `SPAN_BLOCKEDGE`, are emitted today, all by this module. An event is not an error: the status stays
    `MORPH_OK`. Codes below `MORPH_EV_STOP_LIMIT` (100) stop the call, and these five all do. See
    [Status Codes and Events](../../user/reference/status-codes.md).

## The contract

The contract that all the level-set modules share is on the [Surface Regression](index.md) page. For this module:

- **Order of operations.** The parentheses of the formulas are part of the contract, as in `Morph_LS_HJ`: a build
  without fused multiply-adds gives the bits of any implementation of the same formulas in the same order. A block's
  sums go cell by cell ($i$ fastest), each term in the order node, east edge, north edge, cell.
- **A collective.** `Morph_LS_Checks_Fluid` is a collective: every rank calls it, in the same order, outside any
  OpenMP region. In order, the ranks share their verdicts (an allgather), fill the ghosts of both fields
  (`Morph_LS_Halo_Fill`), gather the first node of every active block (an allgather), gather how many changed nodes
  each rank has (an allgather) and, where any rank has one, the changed nodes themselves (an allgather), and sum the
  volume and $n_\text{back}$ in block order (two ordered sums). $n_\text{touch}$, $n_\text{gone}$, $\Delta V$ and
  $n_\text{back}$ are then the same on every rank, with the same bits for any split of the blocks and any number of
  threads. The other seven routines talk to no other rank.
- **Threads.** The one parallel loop runs over the blocks of the rank, its index its only variable: each block writes
  its own partial sums and its own list of changed nodes.
- **Refusals.** The routines never stop and write nothing. A refused call returns its status with the outputs 0 and
  the events untouched. `Morph_LS_Checks_Fluid` refuses on every rank together: its own message on the refusing rank,
  the code of the first refusing rank elsewhere. The refusals, in the order they are tried:

| Routine | Refused | Status |
|---|---|---|
| `Morph_LS_Checks_Fluid` | a grid not initialised | `MORPH_ERR_SHAPE` |
| | $\psi$ or $\psi_\text{prev}$ not `(nbn, nbn, slots)` | `MORPH_ERR_SHAPE` |
| | an exchange that is not the grid's (its rank or its number of ranks) | `MORPH_ERR_EXCHANGE` |
| | a value of $\psi$ that is not finite | `MORPH_ERR_INPUT` |
| | $\psi_\text{prev}$ infinite, or a slot of it neither all NaN nor all finite | `MORPH_ERR_INPUT` |
| | in the meridian plane, a grid below the axis ($x_{0,2} < 0$) | `MORPH_ERR_INPUT` |
| | an exchange that fails | its status |
| `Morph_LS_Checks_Swept` | places at the start and the end not both `(2, nn)`, chain starts not `nch + 1` | `MORPH_ERR_SHAPE` |
| | no chain; chains that do not cover the nodes in order; an open chain of fewer than 2 nodes or a closed one of fewer than 3 | `MORPH_ERR_INPUT` |
| | burning flags or displacements not one per side | `MORPH_ERR_SHAPE` |
| | a place that is not finite; a displacement negative or not finite | `MORPH_ERR_INPUT` |
| | in the meridian plane, a node below the axis ($r < 0$) | `MORPH_ERR_INPUT` |
| `Morph_LS_Checks_Spans` | places now and at the reference not both `(2, nn)`, chain starts not `nch + 1`, anchor or hold flags not one per node | `MORPH_ERR_SHAPE` |
| | no chain; chains that do not cover the nodes in order; an open chain of fewer than 2 nodes or a closed one of fewer than 3 | `MORPH_ERR_INPUT` |
| | an anchor at an open chain's end; a held open end | `MORPH_ERR_INPUT` |
| | a place that is not finite; a stroke that is not finite | `MORPH_ERR_INPUT` |
| `Morph_LS_Checks_Inert` | the flags at the start and at the end not of one size, chain starts not `nch + 1` | `MORPH_ERR_SHAPE` |
| | no chain; chains that do not cover the nodes in order; an open chain of fewer than 2 nodes or a closed one of fewer than 3 | `MORPH_ERR_INPUT` |
| | a stroke that is not finite | `MORPH_ERR_INPUT` |
| `Morph_LS_Checks_Events` | the ends at the start not `(2, nch)`, the ends at the end or their faces not of that shape | `MORPH_ERR_SHAPE` |
| | $n_\text{touch}$ or $n_\text{gone}$ below 0 | `MORPH_ERR_INPUT` |
| | an end dead at the start of the sub-step and alive at its end | `MORPH_ERR_INPUT` |
| | a stroke that is not finite | `MORPH_ERR_INPUT` |
| `Morph_LS_Checks_Contacts` | groups not allocated, or not `n` changes and `n + 1` offsets with nodes of 2 indices; `keep`, `opening` or `feet` not one per group | `MORPH_ERR_SHAPE` |
| | places now and at the start not both `(2, nn)`, chain starts not `nch + 1` | `MORPH_ERR_SHAPE` |
| | offsets that do not start at 0, do not grow or do not end at the nodes; a change of 0 | `MORPH_ERR_INPUT` |
| | no chain; chains that do not cover the nodes in order; an open chain of fewer than 2 nodes or a closed one of fewer than 3 | `MORPH_ERR_INPUT` |
| | a place or the grid's first node not finite; $h$ not finite and positive | `MORPH_ERR_INPUT` |
| | displacements or slopes not one per side | `MORPH_ERR_SHAPE` |
| | a displacement negative or not finite; a slope not finite | `MORPH_ERR_INPUT` |
| `Morph_LS_Checks_Fin_Pairs` | places not `(2, nn)`, chain starts not `nch + 1`, plane points and normals not both `(2, npl)`, mirror flags not one per plane | `MORPH_ERR_SHAPE` |
| | no chain; chains that do not cover the nodes in order; an open chain of fewer than 2 nodes or a closed one of fewer than 3 | `MORPH_ERR_INPUT` |
| | a place, a plane's point or normal that is not finite; $h$ not finite and positive | `MORPH_ERR_INPUT` |
| `Morph_LS_Checks_Fins` | runs not both `(2, np)`, gaps or half-angles not `np`, chain starts not `nch + 1`, displacements not one per side | `MORPH_ERR_SHAPE` |
| | no chain; chains that do not start at node 1; an open chain of fewer than 2 nodes or a closed one of fewer than 3 | `MORPH_ERR_INPUT` |
| | a run that is not one of the chains' sides | `MORPH_ERR_INPUT` |
| | a gap, a half-angle or a displacement negative or not finite; `fin_angle` below 0, above $\pi/4$ or not finite; $h$ not finite and positive; a stroke that is not finite | `MORPH_ERR_INPUT` |

The status codes are listed in [Status Codes and Events](../../user/reference/status-codes.md).

## Public routines

| Routine | What it does |
|---|---|
| `Morph_LS_Checks_Fluid` | $n_\text{touch}$, $n_\text{gone}$, $\Delta V$ and $n_\text{back}$ of a sub-step from $\psi_\text{prev}$ and $\psi$, planar or in the meridian plane; a collective |
| `Morph_LS_Checks_Swept` | the volume the burning wall faces swept in a sub-step |
| `Morph_LS_Checks_Spans` | one `SPAN_BLOCKEDGE` for the spans next to held anchors that collapsed |
| `Morph_LS_Checks_Inert` | one `FACE_INERT` for the sides whose two wall nodes became inert |
| `Morph_LS_Checks_Fin_Pairs` | the fin pairs of a wall: two runs that face each other across the propellant, or a run and a symmetry plane, each with its gap and half-angle |
| `Morph_LS_Checks_Fins` | one `FIN_CONSUMED` for the fin pairs within `fin_angle` whose stroke has reached half a cell before their begin |
| `Morph_LS_Checks_Contacts` | the groups of the fluid that are contacts, read on the wall of the start: their touches and islands, and the others' number |
| `Morph_LS_Checks_Events` | `FRONTS_MERGE` and `PATCH_CONSUMED` from the counts and the ends of the open chains |

Verification: [Checks of a Sub-Step](../../vv/regression/checks.md).
