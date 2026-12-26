# Inert Bodies and Start-Up

The propellant of the regression is bounded by inert bodies, and its level set starts from the initial burning wall.
`Morph_LS_Inert`
([`src/lib/levelset/Morph_LS_Inert.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_Inert.f90))
gives $\phi_I$, the level set of the inert bodies (the casing and the planes), and composes $\psi$, the level set of
the fluid region; `Morph_LS_Startup`
([`src/lib/levelset/Morph_LS_Startup.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_Startup.f90))
gives $\phi$ at the start of the regression, the initial distance $\phi_0$ moved by the displacement $D$ of each
node's own material.

## The fields

The regression is 2-D: planar, or axisymmetric in the meridian plane $(x, r)$. Every field here is a level set held
at the nodes of the active blocks of a grid of blocks ([Grid of Blocks](blocks.md), [Narrow Band](narrow-band.md)):
its zero level is a curve, and its sign tells the two sides of the curve apart.

| Field | Its positive side | Made by |
|---|---|---|
| $\phi$ | the fluid: the propellant is burnt (zero and $-0.0$ are solid) | `Morph_LS_Startup_Field` at the start ($\phi_0 + D$), then the [level-set step](level-set.md) |
| $\phi_{P0}$ (`phiP0`) | the fluid at the start; its other side is the initial propellant | `Morph_Regression_Init` ([Regression Start](start.md)) |
| $\phi_I$ | the region the propellant may occupy; $\phi_I < 0$ beyond an inert body | `Morph_LS_Inert_Field` |
| $\psi$ | the fluid region | `Morph_LS_Psi` |

## The inert field

`Morph_LS_Inert_Field` gives $\phi_I$ at each node of this rank's active blocks, node $(i, j)$ of block $b$ at
$x_0 + (i_0 + i - 1,\ j_0 + j - 1)\,h$, with $(i_0, j_0)$ the offset of the block in the whole grid and $h$ the
spacing. Two kinds of inert body bound the propellant:

- **the casing**, an open or closed front (`morph_ls_front_t`, [Front and Distance](front.md)) with the propellant
  on its left. Its value at a node $q$ is the signed distance from it: the nearest point by the brute force over its
  segments (`Morph_LS_Nearest_Brute`), the sign by `Morph_LS_Signed_Value`, from the left normal of the segment
  where the nearest point lies inside a segment, and from the pseudo-normal of the vertex (the sum of the unit left
  normals of the segments that meet there) where it is a vertex;
- **the planes**, each a point $p_k$ and a normal $n_k$ toward the propellant, of any length. The normal is made
  unit, $u_k = n_k / \sqrt{n_{k,x} n_{k,x} + n_{k,y} n_{k,y}}$ (`Morph_LS_Inert_Unit`), and the value is the signed
  distance $(q_x - p_{k,x})\,u_{k,x} + (q_y - p_{k,y})\,u_{k,y}$.

The inert field is the least of these values,

$$
\phi_I(q) = \min\Bigl(d_\text{casing}(q),\ \min_k\,(q - p_k)\cdot u_k\Bigr),
$$

taken in this order: the casing, then the planes in their order, a value replacing the least so far only when it is
strictly smaller. Without casing and planes, $\phi_I$ is `huge(1.0_R8)` everywhere.

The casing must cover the grid. A node whose nearest point on the casing is an open end of it ($t = 0$ on a segment
with no segment before it, or $t = 1$ on one with no segment after it) lies beyond that end, where the signed
distance means nothing. Such nodes are counted, whatever the planes give there, and the field is refused.

`Morph_LS_Inert_Value` computes the same value at one point, and returns with it the body that gives it (0 none, 1
the casing, $1 + k$ plane $k$), the nearest point on that body (on plane $k$, $q - z\,u_k$ with $z$ the plane's
value; the point itself where no body gives a value) and whether the nearest casing point is an open end.
`Morph_LS_Inert_Field` calls it at every node, and the [Wall Nodes](wall-nodes.md) share it: they slide their
open ends along the body it names and put a node that went behind a body back onto its nearest point.

## The fluid region

With $\phi$ the level set of the burning faces and $\phi_{P0}$ that of the initial propellant, `Morph_LS_Psi`, an
elemental function, composes the level set of the fluid region:

$$
\psi_P = \max(\phi_{P0},\ \phi), \qquad \psi = \min(\psi_P,\ \phi_I).
$$

$\psi_P$ is the propellant not reached yet (its side $\psi_P \le 0$: solid at the start and not burnt since), and
$\psi > 0$ the fluid inside the inert bodies.

<figure>
  --8<-- "docs/theory/regression/images/startup-inert.svg"
  <figcaption>The inert field and the fluid at the start on a grain in its casing, computed on every block (M = 64, h = 1/32 m). Left: φI, the least of the signed distances from the casing r = 1 m and from the head-end plane x = 0, in units of h with its levels every 8 h; the dashed line is where the body that gives it changes. Right: ψ > 0, the fluid, bounded by the zero level of φ inside the inert bodies and by the casing and the plane where that level goes on beyond them (at the start, max(φP0, φ) has the sign of φ at every node).</figcaption>
</figure>

## The start-up

`Morph_LS_Startup_Field` sets $\phi$ at the start of the regression from $\phi_0$, the signed distance from the
initial burning front, and from the displacement $D$ already burnt, carried by the segments of that front. A node
takes the displacement of its own material: where its nearest point on the front belongs to another material, the
displacement is extrapolated along the front from the nearest segment of its own.

### What the caller gives

- the initial burning front (`morph_ls_front_t`) and, per segment $s$ of length $\ell_s$, the accumulated
  displacement $\bar D_s$ (`dval`), its material (`smat`) and its slope $g_s$ along the arc (`dg`), from
  `Morph_LS_Velocity_Slopes` on $\bar D$ ([Speed in the Band](velocity.md)). No slope is taken across a break
  vertex, so none across an interface between materials; the sub-steps ask for the limited slopes, so a $\bar D$
  that jumps from one segment to the next within a material needs no break;
- per node: its nearest point on that front, the segment $s$ (`cps`) and the parameter $t \in [0, 1]$ along it
  (`cpt`), as `Morph_AABB_Nearest` and the vertex rule `Morph_LS_Velocity_Vertex` give them; its material $m$
  (`nmat`), 0 for a node outside every material (the fluid side, beyond the casing); and $\phi_0$.

[Regression Start](start.md) builds the initial burning front (`front0`), the nearest points (`cps`, `cpt`),
the materials (`nmat`) and `phi0` in this form.

### The displacement at a node

Along segment $s$ the displacement is its linear reconstruction, the same as the speed's (`Morph_LS_Velocity_At`),
whose mean along $s$ is $\bar D_s$:

$$
D(s, t) = \bar D_s + g_s\,\bigl((t - \tfrac12)\,\ell_s\bigr).
$$

The value $D_n$ at a node follows three rules.

1. **Its own segment.** Where $m = 0$, or the segment $s$ is of material $m$: $D_n = D(s, t)$.
2. **The walk.** Otherwise the walk goes along the front both ways from the node's point, adding the lengths of the
   segments it passes, to the first segment of material $m$:
    - backward: $a_b = t\,\ell_s$, then $a_b \leftarrow a_b + \ell_k$ for $k$ the segment before $s$, the one
      before that, and so on, while $k$ is not of material $m$;
    - forward: $a_f = (1 - t)\,\ell_s$, then likewise with the segments after $s$.

    At the first segment of material $m$, $k_b$ backward or $k_f$ forward, that segment's line is extended to the
    node's point over the arc:

    $$
    D_n = \bar D_{k_b} + g_{k_b}\,\bigl(\tfrac12\,\ell_{k_b} + a_b\bigr)
    \qquad\text{or}\qquad
    D_n = \bar D_{k_f} - g_{k_f}\,\bigl(\tfrac12\,\ell_{k_f} + a_f\bigr).
    $$

    Where both ways reach material $m$, the shorter arc wins, backward on a tie ($a_b \le a_f$). Where only one way
    reaches it, that way is taken, even when the other one meets an open end of the front after a shorter arc. Each
    way takes at most $n_s$ steps, $n_s$ the segments of the front, so the walk ends on a closed front too (at most
    one turn). The links between segments go on across break vertices: the walk crosses interfaces.

3. **The fallback.** Where neither way reaches a segment of material $m$, $D_n = D(s, t)$, as for $m = 0$, and the
   node is counted in `nfall`, the fallbacks of this rank (the caller sums them over the ranks).

Then $\phi = \phi_0 + D_n$ at every node. With a displacement uniform per material ($g = 0$), $D_n$ is the $\bar D$
of the segment chosen, to the bit: the value of the node's own material wherever the walk reaches it.

### The field at a point

`Morph_LS_Startup_Point` gives the same field and its gradient at any point $\mathbf p$, of material $m$: what the
wall nodes read in the sub-steps of the start ([Regression Sub-Steps](substep.md)). It takes the extended front and
the initial front with their trees, and $\bar D$, $g$ and the materials of the initial front's segments.

- $\phi_0$ is the signed distance of $\mathbf p$ from the extended front (`Morph_AABB_Nearest`,
  `Morph_LS_Signed_Value`), $\mathbf c$ its nearest point there and $d$ its distance. Its gradient is
  $(\mathbf p - \mathbf c)/d$, reversed where $\phi_0 < 0$. On the front ($d = 0$) it is the left normal
  $(-\tau_y, \tau_x)$ of the nearest segment, $\boldsymbol\tau$ its unit tangent; at a vertex of the front, the
  vertex's pseudo-normal over its length, or the segment's normal where that length is 0.
- $D_n$ comes from the nearest point on the initial front, segment $s$ and parameter $t$ after the vertex rule
  (`Morph_LS_Velocity_Vertex`), by the three rules above with the material $m$. With it comes the slope $g$ of the
  line that gave it: that of segment $s$, or of the segment the walk reached.
- The value is $\phi_0 + D_n$. Where $0 < t < 1$ the gradient adds $g\,\boldsymbol\tau_s$, $\boldsymbol\tau_s$ the
  unit tangent of segment $s$: along the segment the nearest point moves with $\mathbf p$. Where the nearest point is
  a vertex of the initial front no slope is added: in the fan of a vertex $D_n$ does not change with the point, and
  on the line through a vertex of a straight stretch, where the gradient is one-sided, that of $\phi_0$ alone is
  given.

$D_n$ does not change along the normals of the initial front, so a step from $\mathbf p$ of length $\phi$ against
the gradient of $\phi_0$ alone lands on the zero level of the field. The slope's term serves the nodes that move
along a body, whose step takes the derivative of the field along the body's tangent ([Wall Nodes](wall-nodes.md)).

With an empty extended front $\phi_0$ is `huge` and its gradient 0; with an empty initial front the value is
$\phi_0$.

## The contract

The contract that all the level-set modules share is on the [Surface Regression](index.md) page. For these two
modules:

- **Order of operations.** The parentheses of the formulas above are part of the contract, as in `Morph_LS_HJ`:
  built without fused multiply-adds (`-ffp-contract=off`), the code gives the bits of any implementation of the
  same formulas in the same order. The walk adds the lengths in the order it meets them.
- **Ranks and threads.** Neither routine talks to another rank. Every node is computed on its own (one OpenMP loop
  over the nodes of each block), so the bits do not depend on the split of the blocks among the ranks or on the
  threads.
- **Refusals.** The routines never stop and write nothing. A refused call returns its status and leaves $\phi_I$, or
  $\phi$ and `nfall`, untouched. The refusals, in the order they are tried:

| Routine | Refused | Status |
|---|---|---|
| `Morph_LS_Inert_Field` | a grid not initialised | `MORPH_ERR_SHAPE` |
| | $\phi_I$ not the grid's on this rank (`nbn` $\times$ `nbn` $\times$ its blocks) | `MORPH_ERR_SHAPE` |
| | plane points without normals, or normals without points | `MORPH_ERR_SHAPE` |
| | plane points and normals that are not `(2, n)` arrays of the same size | `MORPH_ERR_SHAPE` |
| | a plane point or normal that is not finite | `MORPH_ERR_INPUT` |
| | a normal of length zero | `MORPH_ERR_INPUT` |
| | an empty casing | `MORPH_ERR_INPUT` |
| | nodes beyond an open end of the casing (their number in the message) | `MORPH_ERR_INPUT` |
| `Morph_LS_Startup_Field` | a grid not initialised | `MORPH_ERR_SHAPE` |
| | `cps`, `cpt`, `nmat`, `phi0` or `phi` not `nbn` $\times$ `nbn` $\times$ the blocks of this rank | `MORPH_ERR_SHAPE` |
| | `dval`, `dg` or `smat` not as long as the front | `MORPH_ERR_SHAPE` |
| | an empty front | `MORPH_ERR_INPUT` |
| | a value or a slope that is not finite | `MORPH_ERR_INPUT` |
| | a nearest segment outside $1 \ldots n_s$ | `MORPH_ERR_INPUT` |
| | a nearest-point parameter not in $[0, 1]$ | `MORPH_ERR_INPUT` |
| | a negative material | `MORPH_ERR_INPUT` |

`Morph_LS_Inert_Value`, `Morph_LS_Startup_Value` and `Morph_LS_Startup_Point` do not check their arguments: the
field routines (and the wall nodes' step) check them first. The status codes are listed in
[Status Codes and Events](../../user/reference/status-codes.md).

## Public routines

| Routine | What it does |
|---|---|
| `Morph_LS_Inert_Field` | $\phi_I$ at the nodes of this rank's active blocks |
| `Morph_LS_Inert_Value` | $\phi_I$ at one point, the body that gives it, the nearest point on that body, and whether the nearest casing point is an open end |
| `Morph_LS_Inert_Unit` | the unit normals of the planes, and the first plane whose normal has a length that is zero or not finite |
| `Morph_LS_Psi` | $\min(\max(\phi_{P0}, \phi), \phi_I)$ at a node (elemental) |
| `Morph_LS_Startup_Field` | $\phi = \phi_0 + D_n$ at the nodes of this rank's active blocks, and the fallbacks |
| `Morph_LS_Startup_Value` | $D_n$ at one node, whether it fell back and, where asked, the slope of the line that gave it |
| `Morph_LS_Startup_Point` | $\phi_0 + D_n$ and its gradient at one point |

Verification: [Inert Field and Start-Up](../../vv/regression/startup.md).
