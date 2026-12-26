# Surface Regression

The surface regression moves a burning wall: the burn-back of a solid-propellant grain in its casing, for example, in
a plane (a slab) or about an axis (a wedge about $x$, with the coordinates $(x, r)$). The wall recedes normal to
itself at the burning rate of its material; two walls may meet and become one, an island of propellant may burn out,
the ends of an open wall slide along the inert bodies (the casing, the planes), and the sharp edges of the solid must
stay sharp. A level set carries the wall through these changes of shape; chains of wall nodes, kept on its zero level,
give the mesh its new boundary.

!!! warning "The loop after the start"
    The library holds the pieces of the regression, each tested on its own, its start (`Morph_Regression_Init`),
    the sub-steps that chain the pieces (`Morph_Regression_Advance`), through the start's stroke and after it, and
    the state of a run for a restart (`Morph_Regression_Pack`, `Morph_Regression_Unpack`). Not written yet: the law
    that moves the interior nodes of the mesh with the wall.

## The fields

All the fields live on a uniform 2-D grid of nodes $\mathbf{x}_0 + (i-1, j-1)\,h$, a background grid of its own,
split into blocks of $n_b \times n_b$ nodes that are spread over the ranks of the caller ([Grid of Blocks](blocks.md)).
Only the blocks near the wall hold values (the [Narrow Band](narrow-band.md)).

| Field | Name in the code | Sign convention | What it is |
|-------|------------------|-----------------|------------|
| $\phi$ | `phi` | $\phi > 0$ the fluid, $\phi \le 0$ the solid ($-0.0$ too) | The level set of the burning faces, moved by $\phi_t + V\lvert\nabla\phi\rvert = 0$ with $V = -(\text{regression rate}) \le 0$ |
| $\phi_0$ | `phi0` | as $\phi$ | The signed distance from the initial burning front, extended beyond the grid |
| $\phi_{P0}$ | `phiP0` | as $\phi$ | The initial propellant: the signed distance from the whole initial wall |
| $\phi_I$ | `phiI` | $> 0$ where the propellant may be, $< 0$ beyond an inert body | The inert bodies: the casing and the planes |
| $\psi$ | | $> 0$ the fluid | The fluid region: $\psi = \min(\max(\phi_{P0}, \phi), \phi_I)$ as `Morph_LS_Psi` composes it |

The front is the zero level of $\phi$, a set of oriented segments with the fluid on their left
([Front and Distance](front.md)). The wall nodes are chains of nodes on it, split into spans by anchors at the sharp
edges of the solid ([Wall Nodes](wall-nodes.md)).

<figure>
  --8<-- "docs/theory/regression/images/index-fields.svg"
  <figcaption>The fields at the start on a grain in its casing (x along the axis, r the radius; M = 4, h = 1/32 m), held on the 25 active blocks only, in units of h, each with its zero level: φ0 follows the burning front and its extensions through the casing r = 1 m and the head-end plane x = 0, φP0 the wall alone (past its ends, the distance from the end, its sign jumping across the end segment's line), φI is negative beyond the casing and the plane, and ψ (Morph_LS_Psi) is positive in the fluid inside them. On φ, the 50 wall nodes and their 3 anchors.</figcaption>
</figure>

## The pieces

| Piece | Module | What it does | Pages |
|-------|--------|--------------|-------|
| The level-set step | `Morph_LS_HJ` | One step of $\phi_t + V\lvert\nabla\phi\rvert = 0$: fifth-order WENO-Z derivatives, Godunov's upwind Hamiltonian, the three-stage SSP Runge-Kutta step | [The Level-Set Step](level-set.md) |
| Reinitialisation | `Morph_LS_Reinit` | The safety reinitialisation towards a signed distance, and its trigger, the mean eikonal error near the front | [Reinitialisation](reinitialisation.md) |
| The grid of blocks | `Morph_LS_Grid` | The grid split into blocks on ranks; the ghost fill between the stages; the step on blocks with the bits of the whole grid | [Grid of Blocks](blocks.md) |
| The narrow band | `Morph_LS_Grid` | Only the active blocks hold $\phi$; ghosts toward an inactive block taken from the speed | [Narrow Band](narrow-band.md) |
| The front | `Morph_LS_Distance`, `Morph_AABB` | The zero level as segments, the nearest point on it (a tree of boxes), the signed distance | [Front and Distance](front.md) |
| The speed | `Morph_LS_Velocity` | A speed per segment of the front, linear along it, extended to the nodes of the band | [Speed in the Band](velocity.md) |
| The fill | `Morph_LS_Fill` | The first $\phi$ of the blocks the band activates: the distance from the zero level of a bicubic of $\phi$ | [Fill of New Blocks](fill.md) |
| The band update | `Morph_LS_Band` | After a step, the blocks within a margin of the front become active, those beyond another inactive | [Band That Follows the Front](band-follow.md) |
| Inert bodies and start-up | `Morph_LS_Inert`, `Morph_LS_Startup` | $\phi_I$ and $\psi$; $\phi$ at the start from the displacement of each material | [Inert Bodies and Start-Up](startup.md) |
| The wall nodes | `Morph_LS_Nodes` | Chains of nodes kept on the zero level, slid along the bodies, spread along their spans, with anchors at the crests, followed to the end of a wall on symmetry planes and at thin tips | [Wall Nodes](wall-nodes.md) |
| The checks | `Morph_LS_Checks` | Walls that touch and islands that burn out, the volume change, the swept volume, the collapsed spans; the events | [Checks of a Sub-Step](checks.md) |
| The start | `Morph_Regression`, `Morph_Regression_Wall` | From a 2-D wall (given, or taken from a mesh one cell thick) to every field and the wall nodes at $t = 0$ | [Regression Start](start.md) |
| The sub-steps | `Morph_Regression_Substep` | A started regression moved by the displacement asked of each wall segment: the pieces chained in sub-steps, until all of it is applied or an event stops the call | [Regression Sub-Steps](substep.md) |
| The state | `Morph_Regression_State` | A regression between two calls written into two arrays, and made again from them: a run restarted gives the bits of the run that was not interrupted | [Restart State](state.md) |

## How the pieces connect

`Morph_Regression_Advance` chains them in a sub-step ([Regression Sub-Steps](substep.md)), in the order their
contracts fix:

- the [step](level-set.md) on blocks fills the ghosts of each block between its stages, from the neighbours and, toward
  an inactive block, from the speed;
- the speed of the step comes from a speed per segment of the front, extended to every node of the band from its
  nearest point ([Speed in the Band](velocity.md));
- after a step, [the band follows the front](band-follow.md): the zero level, the tree of its segments, the decision
  of each block, the gather of $\phi$ **before** the update, the new set of blocks, $\phi$ moved to its new slots, and
  the [fill](fill.md) of the blocks just activated from the gather;
- the [wall nodes](wall-nodes.md) move on the bicubic of a gather of $\phi$ as the band and the reinitialisation
  leave it, on its zero level and its tree, by the stroke since their last step;
- the [checks](checks.md) compare the field of the fluid before and after the step, on the blocks of the start of
  the sub-step, and before and after a reinitialisation, and turn what they find into events; an event that stops
  makes the regression return the fraction of the step it applied
  ([Status Codes and Events](../../user/reference/status-codes.md));
- the [reinitialisation](reinitialisation.md) runs only when the eikonal error near the front exceeds a threshold.

## The contract every piece shares

- **The order of operations.** Every sum and product is written in the order its parentheses show. A build without
  fused multiply-adds (`-ffp-contract=off`) therefore gives the same bits as any implementation of the same formulas
  in the same order: the Python emulations of the tests reproduce the Fortran results bit for bit. A build that fuses
  them differs in the last bits.
- **Bits that do not depend on the split.** The results have the same bits for any split of the blocks among the
  ranks and for any number of threads: a node is computed from data every rank shares, and every sum over blocks runs
  in block order.
- **Collectives.** The routines that talk to other ranks are collectives: every rank calls them, in the same order,
  outside any OpenMP region. They are `Morph_LS_HJ_Step`, `Morph_LS_Halo_Fill`, `Morph_LS_Grid_Update`, the
  reinitialisation and its measure on blocks, `Morph_LS_Contour`, `Morph_LS_Fill_Gather`, `Morph_LS_Fill_Blocks`,
  `Morph_LS_Band_Follow`, `Morph_LS_Checks_Fluid`, `Morph_Regression_Init`, `Morph_Regression_Advance`, `Morph_Regression_Pack` and
  `Morph_Regression_Unpack`. Every rank checks its own arguments and
  all share their verdicts in one allgather, so either every rank refuses or none does: a rank that returned alone
  would leave the others waiting in the next exchange. The library talks to the ranks only through the caller's
  exchange ([Ranks and Threads](../../development/parallel.md)).
- **Never stops, no I/O.** Refused arguments return `MORPH_ERR_SHAPE`, `MORPH_ERR_INPUT` or `MORPH_ERR_EXCHANGE`, and
  leave the outputs as they were (each page says what a failure later in a call leaves). The library writes no module
  variable and keeps no saved local.
- **NaN as a marker.** The slots of the blocks just activated hold a quiet NaN until they are filled, so that a slot
  left unfilled shows in the results. A fallback of the fill compares that NaN, or divides by a zero gradient (the
  value is then not used): a build that traps invalid operations or divisions by zero (`-ffpe-trap`) stops there; no
  build of this repository traps them.

The facade `Morph_API` exports the regression's start, sub-steps, restart state and free, with their types; the
level-set modules are not exported: a caller uses them directly
([Using MORPH as a Library](../../development/library.md)).

See [Surface Regression](../../vv/regression/index.md) in Verification & Validation for how each piece is tested.
