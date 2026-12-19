# Front and Distance

The front is the zero level of the level-set field $\phi$, held as a set of oriented segments with the fluid
($\phi > 0$) on their left. The other pieces of the regression start from it: the speed reaches each node of the band
from the node's nearest point on the front, a block that joins the band is filled from it, the band keeps the blocks
near it, and the inert field and the start-up measure from fronts of the same kind. `Morph_LS_Distance`
(`src/lib/levelset/Morph_LS_Distance.f90`) holds the front, takes it as the zero level of $\phi$ on the active blocks,
and gives the nearest point on it and the signed distance from it; `Morph_AABB` (`src/lib/levelset/Morph_AABB.f90`)
finds the same nearest point, bit for bit, with a tree of boxes.

**Terms.** The *whole grid* is a 2-D grid of nodes of spacing $h$: node $(i, j)$ lies at
$\mathbf x_0 + (i-1, j-1)\,h$. It is cut into *blocks* of $n_b \times n_b$ nodes (`nbn` in the code). Only the
*active* blocks hold $\phi$: together they are the narrow *band*. Each block lives on one *rank* (one process of a parallel run), which
keeps its active blocks, in block order, in its *slots*, `phi(nbn, nbn, slot)`. A *collective* is a call that every
rank makes, in the same order, and that exchanges data with the others. The grid is described in
[Grid of Blocks](blocks.md), the exchanges in [Ranks and Threads](../../development/parallel.md).

## The front

A front has $n_v$ vertices and $n_s$ segments (`morph_ls_front_t`). Segment $s$ runs from its first vertex
$\mathbf a_s$ to its second $\mathbf b_s$, with $\phi > 0$ on its left. From them the front derives

$$
L_s = \lvert \mathbf b_s - \mathbf a_s \rvert, \qquad
\mathbf t_s = \frac{\mathbf b_s - \mathbf a_s}{L_s}, \qquad
\mathbf n_s = (-t_{s,y},\ t_{s,x}),
$$

the length, the unit tangent and the unit left normal of each segment ($\mathbf n_s$ points into the fluid), and at
each vertex $v$ the *pseudo-normal*

$$
\mathbf N_v = \sum_{s\ \text{starts or ends at}\ v} \mathbf n_s ,
$$

summed in segment order, so that its bits are fixed. No segment has length zero.

| Field | Shape | Meaning |
|---|---|---|
| `x` | (2, nv) | the vertices |
| `seg` | (2, ns) | the first and the second vertex of each segment |
| `prev`, `next` | (ns) | the segment before and after along the front; 0 where the shared vertex has not exactly one segment in and one out |
| `brk` | (nv) | the break vertices: a quantity carried by the segments has no slope across them ([Speed in the Band](velocity.md)) |
| `slen`, `tu` | (ns), (2, ns) | $L_s$ and $\mathbf t_s$ |
| `pn` | (2, nv) | $\mathbf N_v$ |

A front is made in one of two ways. Both refuse with the front left empty.

| Routine | From | Refused |
|---|---|---|
| `Morph_LS_Front_Init` | the vertices, the segments and, optionally, the break flags (none when absent) | vertices or segments that are not (2, n) arrays, break flags that are not one per vertex (`MORPH_ERR_SHAPE`); a vertex that is not finite, a vertex index outside 1 .. nv, a segment from a vertex to itself or between two vertices at the same point (`MORPH_ERR_INPUT`) |
| `Morph_LS_Front_From_Points` | the two end points of each segment | end points that are not two (2, n) arrays of the same size (`MORPH_ERR_SHAPE`), a point that is not finite (`MORPH_ERR_INPUT`) |

From end points, the segments whose two ends coincide are dropped, and the vertices are the distinct end points,
numbered in order of first appearance. Points with equal coordinates are one vertex, $-0.0$ and $+0.0$ alike, and the
vertex keeps the bits of the first appearance. Such a front has no break vertex. The equal points are found by a
stable merge sort of the pairs $(x, y)$ (`Morph_LS_Sort_Pairs`): equal pairs keep their order, so the first
appearance comes first in its group.

## The zero level on the blocks

`Morph_LS_Contour` takes the front as the zero level of $\phi$ on the active blocks: in each cell of the grid, the
segments that join the points where the zero level crosses the cell's edges, $\phi$ taken as linear along each edge.

### Cells and signs

The cell $(i, j)$ of the whole grid has the corners $a = (i, j)$, $b = (i+1, j)$, $c = (i+1, j+1)$ and
$d = (i, j+1)$, and its edges, counter-clockwise, are $e_0 = a \to b$, $e_1 = b \to c$, $e_2 = c \to d$ and
$e_3 = d \to a$:

```text
  d ----- e2 ----- c
  |                |
  e3              e1
  |                |
  a ----- e0 ----- b      a = (i, j): the cell belongs to the block of a
```

A cell belongs to the block of its first node $a$, and enters the contour when its four corners are in active
blocks. A node is fluid where $\phi > 0$ and solid where $\phi \le 0$, $-0.0$ included.

### The point on a grid edge

An edge from a node $p$ to the next node $q$ along an axis ($p$ the lower) whose ends differ in sign holds one point
of the zero level, at the coordinate $\xi$ along the edge (`Morph_LS_Edge_Cross`), with $\xi_p$ and
$\xi_q = \xi_p + h$ the coordinates of the two nodes:

$$
\xi = \begin{cases}
\xi_p & \text{if } \phi_p = 0, \\
\xi_q & \text{if } \phi_q = 0, \\
\xi_p + \dfrac{h\,\phi_p}{\phi_p - \phi_q} & \text{otherwise}.
\end{cases}
$$

The two cells that share the edge compute the point from the same lower node with the same formula, so they give
it the same bits, and the segments they make meet at one vertex. Where $\phi$ is 0 at a node, the point is that
node's own coordinate, which the formula would not always give bit for bit.

### The segments of a cell

Going round the cell counter-clockwise, a segment starts on the edge where the corners go from $\phi > 0$ to
$\phi \le 0$ and ends on the edge where they come back, so the fluid is on its left. A cell that the zero level
crosses gives one segment, unless it is a *saddle*, $a$ and $c$ of one sign and $b$ and $d$ of the other, which gives
two. The value at the centre of the cell, the mean of its four corners summed in a fixed order, decides whether the
saddle's two fluid corners are joined through the cell:

$$
\phi_\text{centre} = \frac{((\phi_a + \phi_b) + \phi_c) + \phi_d}{4}
$$

| Fluid corners | Centre | Segments | The two fluid corners |
|---|---|---|---|
| $a$, $c$ | $> 0$ | $e_0 \to e_1$, $e_2 \to e_3$ | joined through the cell |
| $a$, $c$ | $\le 0$ | $e_0 \to e_3$, $e_2 \to e_1$ | apart |
| $b$, $d$ | $\le 0$ | $e_1 \to e_0$, $e_3 \to e_2$ | apart |
| $b$, $d$ | $> 0$ | $e_1 \to e_2$, $e_3 \to e_0$ | joined through the cell |

The sum is taken in this order: in another order its rounding may change the sign of a centre near 0.

### The order of the segments

The segments come in the order of the block, then of the cell within the block ($i$ fastest), then the two of a
saddle in the order of the table. A segment whose two ends coincide (at a node where $\phi = 0$) is dropped, and the
vertices are the distinct end points in order of first appearance (`Morph_LS_Front_From_Points`). The numbering of
the segments and of the vertices therefore depends on $\phi$ and on the active blocks only.

### The edge of the band

A cell with a corner in an inactive block does not enter. When its other corners, those in active blocks, differ in
sign, the zero level has reached the edge of the band, and the contour is refused on every rank
(`MORPH_ERR_INPUT`, the message names the first such cell of the whole grid). Only those corners decide: a zero level
that lies wholly between the last active nodes and the next is not seen. The band's margin keeps the front away from
its edge ([Narrow Band](narrow-band.md), [Band That Follows the Front](band-follow.md)).

### On several ranks

The contour is a collective. Each rank scans its own blocks. The corners it needs beyond a block come from the ghosts
that `Morph_LS_Halo_Fill` fills along the block's sides and, for the cell at the corner of four blocks, from the first
node of every active block, gathered once on every rank (the corners of the ghost layers are neither filled nor read).
Each segment travels with its block number; the segments of all the ranks are gathered on every rank and put in block
order. A block lives on one rank, so its segments arrive in the order that rank made them: every rank holds the same
front, bit for bit, for any split of the blocks.

| Call | Exchange | What it carries |
|---|---|---|
| 1 | allgather | each rank's verdict on its arguments |
| 2 | swap (`Morph_LS_Halo_Fill`) | the ghosts toward the active neighbours |
| 3 | allgather | the first node of every active block |
| 4 | allgather | each rank's verdict on its scan (the edge of the band) and its number of segments |
| 5 | allgather | the segments: the block and the two end points of each |

Refused on every rank, the front empty, when one rank refuses:

| Status | Cause |
|---|---|
| `MORPH_ERR_SHAPE` | a grid not initialised; a `phi` that is not `(nbn, nbn, slots)` of the grid on this rank |
| `MORPH_ERR_EXCHANGE` | an exchange that is not the grid's (another rank, another number of ranks) |
| `MORPH_ERR_INPUT` | a value of $\phi$ that is not finite on an active block; the zero level at the edge of the band |

An exchange that fails returns its status, the front empty.

**The first node.** The grid holds the position of its first node, `x0`, an optional argument of
`Morph_LS_Grid_Init`: the origin when absent, refused when not finite (`MORPH_ERR_INPUT`, the grid left not
initialised).

## The nearest point {#nearest}

The nearest point to $\mathbf q$ on the segment $\mathbf a \to \mathbf b$ (`Morph_LS_Seg_Closest`), with
$\mathbf e = \mathbf b - \mathbf a$:

$$
\tau = \frac{(\mathbf q - \mathbf a)\cdot\mathbf e}{\mathbf e\cdot\mathbf e},
\qquad
(t,\ \mathbf p) = \begin{cases}
(0,\ \mathbf a) & \tau \le 0, \\
(1,\ \mathbf b) & \tau \ge 1, \\
(\tau,\ \mathbf a + \tau\,\mathbf e) & \text{otherwise},
\end{cases}
\qquad
d^2 = \lvert \mathbf q - \mathbf p \rvert^2 .
$$

At either end the kernel returns the stored vertex itself, not $\mathbf a + 1\,\mathbf e$, whose bits may differ
from $\mathbf b$. Two segments that meet at a vertex therefore give there the same point and the same $d^2$, bit for
bit, and a tie between them is a true tie.

On a front (`Morph_LS_Nearest_Brute`) every segment is tried in index order, and a later one replaces the best only
when its $d^2$ is strictly smaller: the result is the least $d^2$, and among equal ones the least segment index. An
empty front gives the segment 0, $t = 0$, the query itself as the point and $d^2$ = `huge(1.0_R8)`.

## The signed distance

The signed distance of $\mathbf q$ (`Morph_LS_Signed_Value`) is $\sqrt{d^2}$, negative when the side test is
negative. With $s$ and $t$ the segment and the parameter of the nearest point $\mathbf p$, and
$\mathbf e = \mathbf b_s - \mathbf a_s$:

$$
\text{test} = \begin{cases}
(\mathbf q - \mathbf p)\cdot(-e_y,\ e_x) & 0 < t < 1 \ \text{(inside segment } s\text{)}, \\
(\mathbf q - \mathbf x_v)\cdot\mathbf N_v & t = 0 \text{ or } 1 \ (v \text{ the vertex there}).
\end{cases}
$$

It is positive in the fluid, $+0.0$ on the front (the test is then 0, not negative), and `huge(1.0_R8)` for an
empty front.

**Why a pseudo-normal.** Inside a segment, the side of $\mathbf q$ is the side of the segment's line. At a vertex,
one segment's normal is not enough: on the line of that segment, beyond the vertex, its test is 0 in exact
arithmetic and left to rounding in floating point, and past a corner that turns by more than 90 degrees it can even
give the wrong side. Take a vertex where one segment comes in and another goes out, not folded back onto the first
($\mathbf n_1 \ne -\mathbf n_2$). The points whose nearest point is the vertex lie in the wedge between the two
segments' normals there, on one side of the front or the other: $\mathbf q - \mathbf x_v = \pm(\alpha\,\mathbf n_1 +
\beta\,\mathbf n_2)$ with $\alpha, \beta \ge 0$. Their test against the sum is
$\pm(\alpha + \beta)\,(1 + \mathbf n_1\cdot\mathbf n_2)$, which has the sign of the side and is zero only at the
vertex itself: the sum gives the side everywhere in the wedge.

## The tree of boxes {#tree}

The brute force tries every segment for every query, and the band has many nodes. The tree of boxes
(`Morph_AABB_Build`, `Morph_AABB_Nearest`) groups neighbouring segments in boxes, boxes in larger boxes, and skips
every box that cannot hold a segment nearer than the best found so far. It returns the brute force's segment,
parameter, point and $d^2$, bit for bit, ties included.

**Building.** The tree keeps the front's segments in one permuted list, and each box holds a contiguous run of it.
A box of more than 4 segments sorts them by their centres along the longer side of the bounding box of those
centres (ties by segment index) and splits them at the middle; a box of 4 or fewer is a leaf. The tree therefore
depends on the front only. Each box is the bounding box of its segments' ends, widened on every side by
$8\,\varepsilon \max\lvert x\rvert$, with $\varepsilon$ = `epsilon(1.0_R8)` and $\max\lvert x\rvert$ over the
front's vertices. The nearest point that the kernel computes on a segment is within
$2.5\,\varepsilon\max\lvert x\rvert$ of the segment, so inside its box, and the kernel's differences
$\mathbf q - \mathbf p$ are then, in absolute value, not below the box's (rounding keeps the order of its
arguments). An empty front gives an empty tree.

<figure>
  --8<-- "docs/theory/regression/images/front-tree.svg"
  <figcaption>The zero level of φ (φ0 at the start) on a grain in its casing (M = 4, h = 1/32 m), taken on the active blocks by Morph_LS_Contour: 126 segments, and the tree Morph_AABB_Build makes of them, 63 boxes in 6 levels whose 32 leaves hold 3 or 4 segments each. Right, round the end of the slot: the segments run with the fluid (φ above 0, red) on their left, and the colour is the signed distance from them, Morph_LS_Signed_Value at every node, in units of h. The contour, the tree and the distances are chained for this figure in the order their contracts fix; MORPH has no regression loop yet.</figcaption>
</figure>

**Searching.** Depth first, the nearer child first. The squared distance of a box
$[x_\text{lo}, x_\text{hi}]\times[y_\text{lo}, y_\text{hi}]$ from $\mathbf q$ is

$$
d_b^2 = \max(x_\text{lo} - q_x,\ 0,\ q_x - x_\text{hi})^2 + \max(y_\text{lo} - q_y,\ 0,\ q_y - y_\text{hi})^2 ,
$$

and the box is skipped when $d_b^2 - 8\,\varepsilon\,d_b^2 > d^2_\text{best}$. Within a leaf a segment wins with a
smaller $d^2$, or with the same $d^2$ and a lower index: the least $d^2$, then the least index, as the brute force.

**The margins.** Each squared distance is the sum of two squares within $(1 \pm u)^2$ of its exact value
($u = \varepsilon/2$), whether or not the compiler fuses a multiply and an add there. A segment in the box then has
$d^2 \ge d_b^2\,(1 - 4u)$ at first order: when the box is skipped, its segments are above the best and can neither
win nor tie, in any build. A box at exactly the best distance is searched, since it may hold a segment of lower
index at that distance. The widened boxes and the slack of the pruning are margins against a multiply-add fused in
one of the two computations and not in the other.

## Contract

The contract that the level-set modules share is on [Surface Regression](index.md). What is specific here:

- **Order of operations.** The parentheses of the formulas are part of the contract, as in `Morph_LS_HJ`: a build
  without fused multiply-adds (`-ffp-contract=off`) gives the bits of any implementation of the same formulas in
  the same order.
- **The other ranks.** `Morph_LS_Contour` is a collective: every rank calls it, in the same order, outside any
  OpenMP region. The ranks share their verdicts (`Morph_LS_Share_Verdict`, an allgather of each rank's code), so
  either every rank refuses or none does: the refusing rank keeps its own message, the others report "refused on
  rank $p$" with that rank's code. Every rank ends with the same front. The rest talks to no other rank.
- **Never stops, no I/O.** Refused arguments return `MORPH_ERR_SHAPE`, `MORPH_ERR_INPUT` or `MORPH_ERR_EXCHANGE` in
  the status ([Status Codes and Events](../../user/reference/status-codes.md)).
- **Left to the caller.** Keeping the zero level away from the edge of the band, and building the tree again from
  each new front: `Morph_LS_Velocity_Extend` and `Morph_LS_Fill_Blocks` refuse a tree of another size, but cannot
  see one built from another front of the same size ([Speed in the Band](velocity.md),
  [Fill of New Blocks](fill.md)).

## Public routines

| Routine | What it does |
|---|---|
| `Morph_LS_Front_Init` | a front from its vertices, segments and break flags |
| `Morph_LS_Front_From_Points` | a front from the end points of its segments |
| `Morph_LS_Contour` | the zero level of $\phi$ on the active blocks, the same on every rank (a collective) |
| `Morph_LS_Edge_Cross` | the point of the zero level on a grid edge |
| `Morph_LS_Seg_Closest` | the nearest point on one segment, its parameter and $d^2$ |
| `Morph_LS_Nearest_Brute` | the nearest point on a front, segment by segment |
| `Morph_LS_Signed_Value` | the signed distance, from the nearest point |
| `Morph_LS_Sort_Pairs` | a stable merge sort by pairs of keys |
| `Morph_LS_Share_Verdict` | one rank's verdict shared with all the ranks (a collective) |
| `Morph_AABB_Build` | the tree of boxes over a front's segments |
| `Morph_AABB_Nearest` | the nearest point by the tree: the brute force's bits |

Verification: [Front and Distance](../../vv/regression/front.md).
