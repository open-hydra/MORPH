# Fill of New Blocks

When the band follows the front, the blocks it activates have no $\phi$ yet. `Morph_LS_Fill`
(`src/lib/levelset/Morph_LS_Fill.f90`) gives each of their nodes its signed distance from the zero level of the
Catmull-Rom bicubic interpolant of $\phi$ as it was before the band's update, rather than from the piecewise-linear
front.

**Terms.** The *band* is the set of active blocks of the grid of blocks; only they hold $\phi$. Each *rank* keeps its
own active blocks in its *slots*. The band's *update* (`Morph_LS_Grid_Update`) makes a new set of active blocks, and
`Morph_LS_Grid_Remap` moves $\phi$ to the new slots, leaving a NaN in the slot of a block just activated
([Grid of Blocks](blocks.md)). A *cut cell* is a cell of the grid that the zero level crosses. A *collective* is a call
that every rank makes, in the same order ([Ranks and Threads](../../development/parallel.md)).

## Why the bicubic

The values a block starts from when it joins the band are one of the two errors by which the band differs from the
whole grid; the other is the extrapolated ghosts at its edge ([Grid of Blocks](blocks.md)). The front of
`Morph_LS_Contour` is piecewise linear: it joins, by straight segments, the points where the zero level crosses the
grid edges, so a curved level lies off its chords between those points ([Front and Distance](front.md)). The bicubic
of $\phi$ reproduces any polynomial of degree 2 or less along each axis, and its zero level follows the field between
the crossings. The fill therefore measures from the bicubic's level: it starts from the node's nearest point on the
piecewise-linear front, which lies close to that level, and moves it onto the level.

## The bicubic

`Morph_LS_Bicubic` takes the values $f_{ab}$ of a 4 × 4 block of nodes ($a$ along $x$, $b$ along $y$) and a place
$(s_x, s_y)$, in units of $h$ from the node $(2, 2)$. Along each axis, with $s_2 = s\,s$ and $s_3 = s_2\,s$, the
weights of the value and of the derivative are

| $k$ | $w_k(s)$ | $d_k(s) = w_k'(s)$ |
|---|---|---|
| 1 | $((-0.5\,s_3) + s_2) - 0.5\,s$ | $((-1.5\,s_2) + 2\,s) - 0.5$ |
| 2 | $((1.5\,s_3) - 2.5\,s_2) + 1$ | $(4.5\,s_2) - 5\,s$ |
| 3 | $((-1.5\,s_3) + 2\,s_2) + 0.5\,s$ | $((-4.5\,s_2) + 4\,s) + 0.5$ |
| 4 | $(0.5\,s_3) - 0.5\,s_2$ | $(1.5\,s_2) - s$ |

and the value and its derivatives along $s_x$ and $s_y$ are the sums, from 0, with $a$ in the outer loop and $b$ in
the inner one,

$$
v = \sum_{a}\sum_{b} \bigl(f_{ab}\,w_a(s_x)\bigr)\,w_b(s_y), \qquad
\frac{\partial v}{\partial s_x} = \sum_{a}\sum_{b} \bigl(f_{ab}\,d_a(s_x)\bigr)\,w_b(s_y), \qquad
\frac{\partial v}{\partial s_y} = \sum_{a}\sum_{b} \bigl(f_{ab}\,w_a(s_x)\bigr)\,d_b(s_y).
$$

These are the weights of the Catmull-Rom cubic along each axis. The bicubic reproduces any polynomial of degree 2 or
less along each axis ($x^p y^q$, $p, q \le 2$), inside the cell and out.

## The cell of a point

`Morph_LS_Fill_Eval` evaluates the bicubic of the gathered $\phi$ at a point $\mathbf p$. Along each axis, with $n$
the nodes of the whole grid along it and node $i$ at $x_0 + (i-1)\,h$,

$$
c = \min\bigl(\max(\lfloor (p - x_0)/h \rfloor,\ 1),\ n - 3\bigr), \qquad s = (p - x_0)/h - c .
$$

The bicubic reads the nodes $c, \dots, c+3$, and $s$ is the place of $p$ from the node $c + 1$. Inside the grid
$s \in [0, 1)$: the point lies in the cell between the nodes $c + 1$ and $c + 2$. In the first and the last cell of an
axis, and beyond the grid, the cell is limited so that the 4 nodes stay in the grid: the 4 × 4 nodes are shifted
inward by one and $s$ lies outside $[0, 1)$. A point on a grid line, as a vertex of the zero level is, falls in one
cell. The gradient is the derivatives over $h$.

## The distance from the bicubic's level

`Morph_LS_Fill_Value` takes a node $\mathbf q$, its nearest point $\mathbf p_0$ on the piecewise-linear front, and
its signed distance $\text{sd}$ from that front. With $v$ and $\mathbf g$ the bicubic's value and gradient at the
current point:

**1. Onto the level.** Four Newton steps along the gradient move $\mathbf p_0$ onto the bicubic's zero level,

$$
\mathbf p \leftarrow \mathbf p - \frac{v}{g^2}\,\mathbf g, \qquad g^2 = g_x g_x + g_y g_y ,
$$

to a point $\mathbf p_a$.

**2. The residual.** At a point $\mathbf p$ of the level, the unit normal is $\mathbf n = \mathbf g/\sqrt{g^2}$,
the unit tangent $\mathbf t = (-n_y,\ n_x)$, and the tangential residual

$$
r = (q_x - p_x)\,t_x + (q_y - p_y)\,t_y
$$

is zero where $\mathbf q - \mathbf p$ is normal to the level: there $\mathbf p$ is the foot of $\mathbf q$ on the
level.

**3. Along the level.** With $\mathbf t_0$ the tangent at $\mathbf p_a$, $\mathbf p(s)$ is the projection of
$\mathbf p_a + s\,\mathbf t_0$ onto the level (four Newton steps again) and $r(s)$ its residual. The secant method
solves $r(s) = 0$ from $s = 0$ and $s = r(\mathbf p_a)$, in 8 steps:

$$
s_{k+1} = s_k - \frac{r_k\,(s_k - s_{k-1})}{r_k - r_{k-1}}, \qquad \text{or } s_{k+1} = s_k \text{ when } r_k = r_{k-1} .
$$

**4. The value** is the node's distance from the last point, $\sqrt{e_x e_x + e_y e_y}$ with
$\mathbf e = \mathbf q - \mathbf p$, with the sign of $\text{sd}$: $+$ when $\text{sd} > 0$ (the fluid), $-$
otherwise (the solid, $\text{sd} = \pm 0.0$ included).

Newton along the gradient reaches the level near the start; the nearest point of $\mathbf q$ on the level is where
$\mathbf q - \mathbf p$ is normal to it, a root along the level that the secant finds without a derivative of $r$.
The first guess, $s = r(\mathbf p_a)$, is the tangential offset of $\mathbf q$ from $\mathbf p_a$. There is no
tolerance: the numbers of steps are fixed and every rank reads the same gather, so the bits of a node do not depend
on the rank or the thread that fills it.

## Fallbacks

A node whose iterations cannot go on takes $\text{sd}$, its signed distance from the piecewise-linear front, and is
counted. The cause is returned:

| Cause | Constant | When |
|---|---|---|
| 1 | `MORPH_LS_FILL_MISSING` | a node of the 4 × 4 block is not gathered (or no gather was made) |
| 2 | `MORPH_LS_FILL_FLAT` | $g^2 = 0$ in a Newton step or a tangent: the gradient zero, or its squares below the least number |
| 3 | `MORPH_LS_FILL_FAR` | a point that is not finite, or more than $10^9$ cells from the grid's first node along an axis: $\lvert (p - x_0)/h \rvert > 10^9$ |

On a fallback, `Morph_LS_Fill_Eval` returns the value and the gradient zero.

!!! warning "Builds that trap floating-point exceptions"
    A fallback compares the NaN that marks a node not gathered, or divides by a zero gradient (the value then
    computed is not used). A build that traps invalid operations or divisions by zero (`-ffpe-trap`) stops there.
    No build of this repository traps them.

## The gather

The fill reads $\phi$ only from a gather made before the update (`Morph_LS_Fill_Gather`): the active nodes within
`MORPH_LS_FILL_RADIUS` = 3 nodes, along each axis, of a corner of a cut cell, collected on every rank with their
$\phi$.

- **The cut cells** are those of `Morph_LS_Contour`: the four corners in active blocks, $\phi > 0$ at some and
  $\phi \le 0$ at others. A cell with a corner in an inactive block is not cut, and nothing here refuses it: the
  contour has refused a zero level at the edge of the band first ([Front and Distance](front.md)).
- **The radius.** The iterations read within 1 node of those corners on the fronts measured; a cell limited at the
  edge of the grid reads one node further (its 4 × 4 nodes shifted inward by one), and the radius leaves one to spare.
  A node beyond the gather is a fallback, *missing*.
- **Before the update.** A filled block reads $\phi$ of before only, never another block filled in the same update.
  The gather can be made before the update because `Morph_LS_Grid_Update` keeps the blocks, the spacing and the first
  node: `Morph_LS_Fill_Gather` on the grid and $\phi$ of before, then `Morph_LS_Grid_Update`,
  `Morph_LS_Grid_Remap` and `Morph_LS_Fill_Blocks` on the new grid.
- **The same on every rank.** Each rank finds the cut cells of its own blocks (with the ghosts of
  `Morph_LS_Halo_Fill` and the first node of every active block, as the contour), the cut cells of all the ranks are
  shared, each rank marks its own active nodes near any of them, and the marked nodes are gathered on every rank. For
  any split of the blocks every rank holds the same nodes and values (the places of the blocks in the gather follow
  the order of the ranks), so the fill of a node has the same bits on any rank and thread.

The gather (`morph_ls_fill_gather_t`) keeps the grid's `nbn`, `nblk`, `h` and `x0`, a table `tab(b)` of the place of
block $b$ (0 when none of its nodes is gathered), and `v(nbn, nbn, place)`: $\phi$ at the gathered nodes, a NaN at
the others. A gathered value is finite, since the gather refuses the others. The routines that read a gather check
its grid, not its arrays. The wall nodes use the same gather and its bicubic ([Wall Nodes](wall-nodes.md)).

The gather also holds `exact`, a pointer to a field given at any point (`morph_ls_field_t`: its `at` gives the value
and the gradient at a point), null after every gather. Where the caller sets it, the wall nodes read that field in
place of the bicubic: the sub-steps of the start do ([Regression Sub-Steps](substep.md)).

## The fill of the blocks

`Morph_LS_Fill_Blocks` fills the rank's slots $s$ with `which(s)` true, after `Morph_LS_Grid_Update` and
`Morph_LS_Grid_Remap`; the other slots are untouched. At each node: the nearest point on the front by the tree of
boxes (`Morph_AABB_Nearest`), $\text{sd}$ (`Morph_LS_Signed_Value`) and the value (`Morph_LS_Fill_Value`). The
loop over the rows of a block is an OpenMP loop, the count of fallbacks a reduction. The routine returns
`nfall`, the fallbacks of all the ranks.

<figure>
  --8<-- "docs/theory/regression/images/fill-update.svg"
  <figcaption>One update of the band in the burn-back of Band That Follows the Front, after step 2 (t = 0.0083): it switches on 7 blocks (amber; 209 active blocks before, 216 after), and the fill gives each of their 448 nodes its signed distance from the zero level of the bicubic of φ as gathered before the update, at the 6286 nodes within 3 nodes of a cut cell (dots, right). The 106 nodes marked × fell back to their distance from the piecewise-linear front: 6.2 h to 14.3 h from it, their nearest point at a tip of the bore that had just begun to round off, their iterations left the gather. The step and the band's update are chained for this figure in the order their contracts fix; MORPH has no regression loop yet.</figcaption>
</figure>

## Contract

The contract that the level-set modules share is on [Surface Regression](index.md). What is specific here:

- **Order of operations.** The parentheses of the formulas are part of the contract, as in `Morph_LS_HJ`: a build
  without fused multiply-adds gives the bits of any implementation of the same formulas in the same order.
- **The other ranks.** `Morph_LS_Fill_Gather` and `Morph_LS_Fill_Blocks` are collectives: every rank calls them, in
  the same order, outside any OpenMP region. Every rank checks its own arguments and all share their verdicts, so
  either every rank refuses or none does. The rest talks to no other rank.
- **Left to the caller.** The order of the calls: the gather on the grid and $\phi$ of before, then the update, the
  remap, and the fill of the slots of the blocks just activated (`Morph_LS_Band_Follow` makes them in this order,
  [Band That Follows the Front](band-follow.md)).

| Collective | Exchanges, in order |
|---|---|
| `Morph_LS_Fill_Gather` | 6 allgathers and 1 swap: the verdicts; the ghosts (swap); the first node of every active block; the number of cut cells of each rank; the cut cells; the number of nodes each rank gathers; the nodes, with $\phi$ |
| `Morph_LS_Fill_Blocks` | 2 allgathers: the verdicts; the count of fallbacks |

Refused on every rank when one rank refuses; nothing stops, nothing is written:

| Routine | Status | Refused |
|---|---|---|
| `Morph_LS_Fill_Gather` (the gather left empty) | `MORPH_ERR_SHAPE` | a grid not initialised; a `phi` that is not the grid's; fewer than 4 nodes along an axis of the grid |
| | `MORPH_ERR_EXCHANGE` | an exchange that is not the grid's |
| | `MORPH_ERR_INPUT` | a value of $\phi$ that is not finite on an active block |
| `Morph_LS_Fill_Blocks` ($\phi$ untouched, `nfall` 0) | `MORPH_ERR_SHAPE` | a grid not initialised; a `phi` or a `which` that is not the grid's on this rank |
| | `MORPH_ERR_EXCHANGE` | an exchange that is not the grid's |
| | `MORPH_ERR_INPUT` | a gather not made or of another grid; an empty front; a tree not built or of another size |

An exchange that fails returns its status: in the gather, the gather empty; in the count of the fallbacks, the slots
filled and `nfall` 0.

## Public routines

| Routine or constant | What it does |
|---|---|
| `Morph_LS_Bicubic` | the value and the derivatives of the Catmull-Rom bicubic of a 4 × 4 block at a place |
| `Morph_LS_Fill_Eval` | the bicubic of the gathered $\phi$ at a point: the value, the gradient and a fallback's cause |
| `Morph_LS_Fill_Value` | the signed distance of a node from the bicubic's zero level, or the fallback to $\text{sd}$ |
| `Morph_LS_Fill_Gather` | the gather of $\phi$ around the cut cells, the same on every rank (a collective) |
| `Morph_LS_Fill_Blocks` | the fill of the slots given, and the count of the fallbacks of all the ranks (a collective) |
| `MORPH_LS_FILL_RADIUS` | 3: the nodes gathered around the corners of the cut cells |
| `MORPH_LS_FILL_MISSING`, `_FLAT`, `_FAR` | 1, 2, 3: the causes of a fallback |

Verification: [Fill of New Blocks](../../vv/regression/fill.md).
