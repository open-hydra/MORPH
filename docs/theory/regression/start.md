# Regression Start

The regression starts from a 2-D wall: a polyline of faces with the fluid on their left, each burning or inhibited.
`Morph_Regression_Init`
([`src/lib/regression/Morph_Regression.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/regression/Morph_Regression.f90))
builds from it what the regression starts from: the chains of the wall, the burning front extended beyond the grid,
the band of blocks, the initial fields and the wall nodes. `Morph_Regression_Wall_Build`
([`src/lib/regression/Morph_Regression_Wall.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/regression/Morph_Regression_Wall.f90))
makes that wall from the wall faces of a mesh one cell thick.

## The wall

The caller gives the wall as a `morph_wall2d_t`; its vertices are the wall nodes.

| Component | What it holds |
|---|---|
| `x(2, nv)` | the vertices |
| `seg(2, ns)` | the segments: first and second vertex, the fluid on the left |
| `kind(ns)` | `MORPH_FACE_BURNING` (1) or `MORPH_FACE_INHIBITED` (2) |
| `mat(ns)` | the material of the segment, above 0 |

The parameters (`morph_reg_params_t`):

| Parameter | Default | Meaning |
|---|---|---|
| `M` | 4 | the band's half width at the start, in $h$ |
| `t0` | 0 m | the start's stroke |
| `m_off` | 0 m | the band's off margin |
| `anchor_angle` | 30 degrees (0.5235987755982988 rad) | the least turn of the wall at an anchor |

`Morph_Regression_Init` also takes the grid (`nblk` blocks of `nbn` $\times$ `nbn` nodes, spacing $h$, first node
$x_0$, `owner(b)` the rank of block $b$; [Grid of Blocks](blocks.md)), the caller's `material_at`, a pure function
that gives the material at a point $(x, y)$, the exchange, and the casing and the planes as `Morph_LS_Inert_Field`
takes them ([Inert Bodies and Start-Up](startup.md)). Two optional sets of flags go with them: `plane_mirror(n)`,
true at a plane that is a symmetry plane (without it every plane is inert, as the casing), and `hold_vertex(nv)`,
true at the wall vertices an anchor stays on once there ([Wall Nodes](wall-nodes.md)).

## The start

The start runs in eight steps, in this order. A regression already started, or left by a refused start, is freed
first: a start needs no `Morph_Regression_Free` before it.

1. **Kinds and materials.** Refused: a kind that is not `BURNING` or `INHIBITED`, a material $\le 0$; `plane_mirror`
   without planes or not one flag per plane, `hold_vertex` not one flag per wall vertex.

2. **The chains.** The segments are joined at shared vertices into chains; a vertex with more than one segment in or
   out is refused. The segments are taken in their order: a segment not yet in a chain starts one, walked back to its
   open start (an open chain); a closed chain starts at its least segment. Refused: `hold_vertex` set at an open
   end of a chain, as the wall nodes' step refuses a held node there.

3. **The extension.** At each open end of a chain whose end segment is `BURNING`, a segment from the end $p$ along
   the unit vector $\mathbf e$ ([The direction of the extension](#the-direction-of-the-extension)), of length

    $$
    L_\text{ext} = \bigl(\lvert p - c\rvert + R\bigr) + \bigl(m_\text{off} + t_0\bigr),
    $$

    with $p$ the end, $c$ the centre and $R$ the half diagonal of the grid's box: it ends beyond the box by more than
    $m_\text{off} + t_0$, so the burning front has no end inside the grid. Three fronts follow:
    `front0`, the `BURNING` segments in segment order; the extended front, `front0` then the extensions in chain
    order (a chain's start before its end); and the wall front, every segment. A vertex between two segments of
    different materials breaks the slope ([Speed in the Band](velocity.md)).

4. **The vertices in the grid.** Refused: a wall vertex outside $[x_0 + 3h,\ x_0 + (N - 4)h]$ along an axis, $N$ the
   nodes of the grid along it (the code makes this check before it builds the extensions of step 3).

5. **The band.** Block $b$ is active when `Morph_LS_Band_Block` on the extended front with the threshold
   $M h + t_0$ wants it ([Band That Follows the Front](band-follow.md)); every rank decides every block.

6. **The fields**, at each node of this rank's active blocks:
    - $\phi_0$, the signed distance from the extended front ([Front and Distance](front.md)). No node has an
      extension's open end as its nearest point: its projection on the extension's line lies within
      $\lvert p - c\rvert + R < L_\text{ext}$ of $p$;
    - `cp0` = (`cps`, `cpt`), its nearest point on `front0`, segment and parameter, with the vertex rule
      (`Morph_LS_Velocity_Vertex`);
    - $\phi_{P0}$ (`phiP0`), the signed distance from the wall front: the initial propellant on its negative side;
    - $\phi_I$, by `Morph_LS_Inert_Field`, its verdict shared over the ranks (`huge(1.0_R8)` where the caller gives
      no casing and no planes);
    - `nmat`, the material of the node: `material_at` at its place, a pure function of the caller.

7. **The anchors**: an inner vertex of a chain (every vertex of a closed one) where the wall makes a convex edge of the
   solid sharper than `anchor_angle`. With $\mathbf t_\text{in}$ and $\mathbf t_\text{out}$ the unit tangents of the
   segments in and out of the vertex and $\mathbf a\times\mathbf b = a_x b_y - a_y b_x$:

    $$
    \mathbf t_\text{in} \times \mathbf t_\text{out} < 0
    \quad\text{and}\quad
    \operatorname{atan2}\bigl(\lvert \mathbf t_\text{in} \times \mathbf t_\text{out}\rvert,\ \mathbf t_\text{in}\cdot\mathbf t_\text{out}\bigr) > \alpha_\text{anchor}.
    $$

8. **The nodes**: the wall's vertices in chain order, with the anchors of step 7, started by `Morph_LS_Nodes_Init`
   with $h$ ($u$, $r_0$, the crests' bends, $d_0$ and $k_p$: [Wall Nodes](wall-nodes.md)). They lie on the front by
   construction and are not moved.

9. **The fin pairs**: `Morph_LS_Checks_Fin_Pairs` on `x_ref`, the chains and the planes with their mirror flags
   ([Checks of a Sub-Step](checks.md#the-fins-that-vanish-all-at-once)). The pairs do not depend on `fin_angle`,
   which the sub-steps read.

Then $\phi = \phi_0$, the accumulated displacement `D` of every wall segment is 0, and the regression is ready.

Beside the fields of step 6 and the nodes, the regression keeps what the steps that follow read:

| Component | What it holds |
|---|---|
| `nch`, `cfirst`, `cseg`, `cclosed` | the chains: chain $c$ is the wall segments `cseg(cfirst(c) .. cfirst(c+1) - 1)`, `cclosed(c)` true where it closes |
| `vmap(nn)` | the wall vertex each node starts on |
| `end_face(2, nch)` | the wall segment at the start and at the end of an open chain, 0 on a closed one |
| `x_ref(2, nn)` | the nodes' places at the start |
| `fin_a(2, np)`, `fin_b(2, np)`, `fin_gap(np)`, `fin_half(np)` | the fin pairs of step 9: each run's first side and number of sides (`fin_b` 0 for a plane), the gap and the half-angle; made again by the start of a restart, not kept in its state |
| `tree0`, `treeW` | the trees of `front0` and of the wall front |
| `casing`, `has_casing` | the casing as given |
| `plane_p`, `plane_n`, `plane_mirror` | the planes as given, and which of them are symmetry planes (none without the argument) |
| `hold(nn)` | true at the nodes of the wall vertices marked in `hold_vertex` (none without the argument) |
| `par0`, `wall_x(2, nv)`, `wall_seg(2, ns)` | the parameters, the wall's vertices and its segments as given: what a restart starts again from ([Restart State](state.md)) |

Every segment of a started regression is `BURNING` (step 8), so segment $s$ of `front0` is the wall's segment $s$.

<figure>
  --8<-- "docs/theory/regression/images/start-extension.svg"
  <figcaption>The start on a grain in its casing (M = 4, m_off = 6 h, h = 1/32 m; every segment burning, as the start refuses a chain with an INHIBITED segment for now). Left: the wall, one open chain of 49 segments from the casing to the head-end plane, and the extensions of its end segments, each (|p − c| + R) + (m_off + t0) long, which end beyond the grid's box (c its centre, R its half diagonal). Right: φ0, the signed distance from that extended front, on the 25 active blocks, with arrows along the wall (the fluid on its left), the 50 wall nodes and the 3 anchors, where the wall turns by 68 and 90 degrees at a convex edge of the solid.</figcaption>
</figure>

!!! warning "Inhibited faces"
    A chain with an `INHIBITED` segment is refused (`MORPH_ERR_INPUT`, "no rule yet for its nodes"): the rule for
    the nodes of inhibited faces is still to come. The refusal comes at step 8, after the band, the fields and the
    anchors are built.

The start builds a `morph_regression_t`:

| Component | What it holds |
|---|---|
| `grid` | the grid of blocks, its active blocks the band of step 5 |
| `front0`, `frontE`, `frontW` | the burning front, the extended front, the wall front |
| `treeE` | the tree of the extended front |
| `nodes` | the wall nodes |
| `phi0`, `phi` | the signed distance from the extended front; $\phi = \phi_0$ at the start |
| `phiP0`, `phiI` | the initial propellant's level set, the inert field |
| `cps`, `cpt` | `cp0`, the nearest point on `front0` |
| `nmat` | the material of each node |
| `face_kind`, `face_mat` | the kind and the material of each wall segment |
| `D` | the accumulated displacement per wall segment, 0 at the start |
| `par`, `ready` | the parameters; true once the start has succeeded |

## The direction of the extension

The extension of step 3 leaves the end $p$ along the end segment's unit tangent $\mathbf d$, outward: it lies on the
segment's line. One case needs another direction. Where the end sits on an inert body (the casing, a plane) and the
propellant's wedge between the wall and the body is wider than 90 degrees, the segment's line passes nearer to the
propellant beside the body than the end itself: a point of the body at the distance $\rho$ from the end, with the
wedge's angle $\theta$, is $\rho\sin\theta$ from that line, so $\phi_0$ would let the front run along the body
$1/\sin\theta$ times too fast (a quarter too fast at 126.87 degrees, where $\sin\theta = 4/5$). There $\mathbf e$
is the body's unit normal out of the region the propellant may occupy: every point on the propellant's side of the
body there (of the plane; of the casing segment's line) then has the end as its nearest point of the extension, and
$\phi_0$ in the propellant is the distance from the wall alone, an arc round the end that meets the body at 90
degrees. At 90 degrees the two directions are the same; under it the segment's line
is exact too, and it is kept, so that $\phi_0$ stays smooth across the body.

<figure>
  --8<-- "docs/theory/regression/images/start-obtuse.svg"
  <figcaption>The start on a notch in the propellant above the plane y = 0 (M = 16, h = 1/32 m; the gas inside the notch, every segment burning): at both ends the propellant's wedge between the flank and the plane is 126.87 degrees. Left: φ0 above the plane on the active blocks, the wall and its two extensions, straight down along the plane's normal out; the frame is the right panel. Right: the right end, its wedge (the arc) and the line of its end segment. The start's lines φ0 = −4 h, −8 h and −12 h are arcs round the end that meet the plane at 90 degrees; the same distances from the wall extended on the line of its end segment reach the plane farther out, the line of 8 h at 10 h from the end instead of 8 h (the two dots): the factor 1/sin θ = 5/4.</figcaption>
</figure>

With $\mathbf r_p$ the unit normal of the end segment toward the propellant (the right of the segment's own
direction), a body on the end gives directions $\mathbf w$ from $p$ along its surface, and its unit normal out:

| Body | On the end when | Directions $\mathbf w$ | Normal out |
|---|---|---|---|
| a casing segment $a \to b$, the propellant on its left, unit tangent $\mathbf t_u$ | its nearest point to $p$ (`Morph_LS_Seg_Closest`) has $d^2 \le (10^{-3} h)^2$ | $\mathbf t_u$ where $\lvert p - b\rvert^2 > (10^{-3} h)^2$, then $-\mathbf t_u$ where $\lvert p - a\rvert^2 > (10^{-3} h)^2$: not toward a vertex the end sits on | $(t_{u,y},\ -t_{u,x})$ |
| a plane $k$, point $p_k$, unit normal $\mathbf u_k$ toward the propellant (`Morph_LS_Inert_Unit`) | $\lvert (p - p_k)\cdot\mathbf u_k\rvert \le 10^{-3} h$ | $(-u_y,\ u_x)$, then $(u_y,\ -u_x)$ | $-\mathbf u_k$ |

A direction is on the propellant's side when $\mathbf w\cdot\mathbf r_p > 2^{-26}$, or when
$\lvert\mathbf w\cdot\mathbf r_p\rvert \le 2^{-26}$ and $\mathbf w\cdot\mathbf d > 0$: the body goes on along
the wall's line, a burning face flush with an inert one, a wedge of 180 degrees. Of the directions on the propellant's
side, taken in the order casing segments then planes, the one of least $\mathbf w\cdot\mathbf d$ bounds the wedge
(the first among equal ones): $\cos\theta = -\mathbf w\cdot\mathbf d$, so it is the one nearest to the wall. Then

$$
\mathbf e =
\begin{cases}
\text{the normal out of that body} & \text{if } \mathbf w\cdot\mathbf d > 2^{-26},\\
\mathbf d & \text{otherwise, and where no body is on the end.}
\end{cases}
$$

Under the threshold $2^{-26}$ the segment's line is wrong by less than a rounding: $1 - \cos 2^{-26} < 2^{-53}$. The
distance $10^{-3} h$ is the one within which the wall nodes take a point to be on a body
([Wall Nodes](wall-nodes.md)). At the corner of two bodies the one nearer to the wall decides, whichever comes first.
Planes whose shapes step 6 will refuse are not read, and a plane without a unit normal gives no direction; the
refusal comes at step 6 as before.

## The contract of the start

- **Order of operations.** The parentheses are part of the contract, as in `Morph_LS_HJ`: an implementation in the
  same order of operations gives the same bits.
- **A collective.** `Morph_Regression_Init` is a collective: it builds the grid through the exchange, and the ranks
  share the verdict of the inert field. Every rank builds the same chains, fronts, band and nodes, and the fields at
  the nodes of its own active blocks.
- **Refusals.** It never stops and writes nothing. A refused call returns `MORPH_ERR_SHAPE` or `MORPH_ERR_INPUT`
  (an exchange that fails, its own status) and leaves the regression not ready. The refusals, in the order they are
  tried:

| Refused | Status |
|---|---|
| a wall that is not `x(2, nv)`, `seg(2, ns)`, `kind(ns)`, `mat(ns)`, or has no segment | `MORPH_ERR_SHAPE` |
| a segment to a vertex that does not exist | `MORPH_ERR_INPUT` |
| `plane_mirror` without planes, or not one flag per plane | `MORPH_ERR_SHAPE` |
| `hold_vertex` not one flag per wall vertex | `MORPH_ERR_SHAPE` |
| a kind that is not `BURNING` or `INHIBITED` (step 1) | `MORPH_ERR_INPUT` |
| a material $\le 0$ (step 1) | `MORPH_ERR_INPUT` |
| a vertex with more than one segment in or out (step 2) | `MORPH_ERR_INPUT` |
| `hold_vertex` set at an open end of a chain (step 2) | `MORPH_ERR_INPUT` |
| a wall vertex within 3 nodes of the grid's edge or beyond (step 4) | `MORPH_ERR_INPUT` |
| a front, the grid, the inert field, the nodes or the fin pairs (step 9) refused by the routine that builds them | its status; the fin pairs' refusals each repeat one made before on the same values (the nodes' shapes, chains, places and $h$, the inert field's planes): no input the earlier steps accept reaches them |
| a chain with an `INHIBITED` segment (step 8) | `MORPH_ERR_INPUT` |

`Morph_Regression_Free` frees every allocatable component, the nested ones first.

## The wall from a mesh one cell thick

`Morph_Regression_Wall_Build` turns the wall faces of a domain one cell thick in $k$, its surface built by
`Morph_Surface_Build` ([The Wall Across the Blocks](../surface.md)), into the 2-D wall the start takes. Every block
is one cell in $k$, and its two layers $k = 0$ and $k = 1$ are side 0 and side 1:

- **a wedge** about the $x$ axis (`axisym`): the layer $k = 1$ is the layer $k = 0$ turned about $x$, and the 2-D
  place of a node is $(x, r) = (x, \sqrt{y\,y + z\,z})$;
- **a slab** thick along $z$: the layer $k = 1$ is the layer $k = 0$ moved along $z$, and the 2-D place is $(x, y)$.

The wall is built in this order.

1. The refusals below, in their order.
2. The side of each wall node: the $k$ of its copies, the same in all of them.
3. Each wall face lies on a block face 1 to 4, across the $k$ layer: its face-local corners $(0,0)$ and $(1,0)$
   (`Morph_Corner_IJK`) are on side 0, $(0,1)$ and $(1,1)$ on side 1.
4. The 2-D place of a node: that of its owner copy.
5. The companion of a node on side 0: the corner on side 1 above it in a wall face ($(0,1)$ above $(0,0)$, $(1,1)$
   above $(1,0)$). A 101 record joins the four corners of a cell face, so every wall face of the node gives the same
   companion. Its 2-D place must lie within the tolerance `tol` of the node's, in each coordinate.
6. The vertices: the wall nodes on side 0, in the order of the surface's global nodes.
7. Segment $s$ is wall face $s$, between its corners $(0,0)$ and $(1,0)$, with the fluid on its left: the side of
   the block's node one layer inside from the corner $(0,0)$, on side 0 (the node `Morph_Surface_Build` orients the
   face with). The segment runs from $(0,0)$ to $(1,0)$ where that node is on its left (a 2-D cross product above 0),
   the other way where it is on its right; a node on the line of the segment is refused. The segment is `BURNING`
   where the caller's rate is above 0 and `INHIBITED` where it is 0, and its material is the face's.
8. The ends: a vertex whose edge across the $k$ layer (to its companion) is a boundary edge of the wall (one wall
   face has it) is an end of the wall. That edge says what the end touches: a plane, a fixed surface (703) or another
   boundary. Each plane met at an end is taken once, in vertex order: its point is the end's 2-D place, and its normal
   is the plane's taken in the meridian plane of the end, $(n_x,\ (n_y\,y + n_z\,z)/r)$ in the wedge and
   $(n_x, n_y)$ in the slab, made unit and turned toward the other vertex of the end's segment (the side of the
   propellant, as `Morph_LS_Inert_Field` takes a plane). The plane holds the end's edge across the $k$ layer, so off
   the axis its normal has a part in the meridian plane.
9. The block vertices: a vertex is one where a copy of its node is at a corner of its block's $(i, j)$ range,
   $i = 0$ or the block's cells in $i$, and $j = 0$ or its cells in $j$. A corner of one block in the middle of
   another block's wall face counts.

A map (`morph_wall_map_t`) leads back to the mesh. Segment $s$ is wall face $s$ of the surface (its cell in
`face_cell(:, s)`), and the map holds:

| Component | What it holds |
|---|---|
| `node0(nv)` | the global wall node of each vertex, on side 0 |
| `node1(nv)` | its companion on side 1 |
| `end_edge(nv)` | at an end of the wall, its boundary edge across the $k$ layer; 0 elsewhere |
| `plane(np)` | the planes of the domain met at the ends |
| `plane_p(2, np)` | a point of each, in 2-D |
| `plane_n(2, np)` | its unit normal in 2-D, toward the wall |
| `block_vertex(nv)` | true at the vertices that are vertices of a block |

The casing and the fixed planes still come from the caller. The block vertices are the ones a caller holds: the
start takes them as `hold_vertex`, less the wall's ends (`block_vertex .and. end_edge == 0`), where it refuses a
held vertex.

It never stops and writes nothing. A refused call leaves the wall and the map unallocated. The refusals, in their
order (`MORPH_ERR_SHAPE` for the rates, `MORPH_ERR_INPUT` for the others):

| Refused | Status |
|---|---|
| no wall face (the surface not built, or no 701 or 702 face) | `MORPH_ERR_INPUT` |
| a block not one cell in $k$ | `MORPH_ERR_INPUT` |
| rates not one per wall face | `MORPH_ERR_SHAPE` |
| a rate negative or not finite | `MORPH_ERR_INPUT` |
| a tolerance negative or not finite | `MORPH_ERR_INPUT` |
| a wall node with copies on both sides of the $k$ layer (a block turned over in $k$) | `MORPH_ERR_INPUT` |
| a wall face on block face 5 or 6, not across the $k$ layer | `MORPH_ERR_INPUT` |
| a node and its companion farther apart in 2-D than the tolerance | `MORPH_ERR_INPUT` |
| the node one layer inside on the line of the segment | `MORPH_ERR_INPUT` |
| in the wedge, a plane met at an end on the axis ($r = 0$) | `MORPH_ERR_INPUT` |
| a plane that holds the segment at an end | `MORPH_ERR_INPUT` |

A wall face of rate 0 gives an `INHIBITED` segment, which the start refuses for now (the warning above).

## Public routines

| Routine | What it does |
|---|---|
| `Morph_Regression_Init` | the start on a wall given by the caller: chains, fronts, band, $\phi_0$, `cp0`, $\phi_{P0}$, $\phi_I$, `nmat`, anchors and wall nodes, and what the steps that follow read; frees the regression first; a collective |
| `Morph_Regression_Free` | frees every component of the regression |
| `Morph_Regression_Wall_Build` | the 2-D wall and its map from the wall faces of a mesh one cell thick, with its block vertices |

The types are `morph_wall2d_t`, `morph_reg_params_t`, `morph_regression_t` and `morph_wall_map_t`, with the
interface `morph_material_at_i` of `material_at`. The status codes are listed in
[Status Codes and Events](../../user/reference/status-codes.md).

Verification: [Regression Start](../../vv/regression/start.md).
