# Regression Sub-Steps

`Morph_Regression_Advance`
([`src/lib/regression/Morph_Regression_Substep.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/regression/Morph_Regression_Substep.f90))
moves a started regression ([Regression Start](start.md)) by the normal displacement the caller asks of each wall
segment. It cuts the displacement into sub-steps, and each sub-step chains the pieces of the regression in one fixed
order: the speed on the front, the step of the level set, the checks of the fluid, the band, the reinitialisation, the
wall nodes, the events. The call ends when the whole displacement is applied, or at the end of the sub-step in which an
event stops it.

## A call

```fortran
call Morph_Regression_Advance ( reg, disp, exch, events, fraction, status, material_at )
```

| Argument | | |
|---|---|---|
| `reg` | inout | the regression, started by `Morph_Regression_Init` |
| `disp(ns)` | in | the normal displacement asked of each wall segment, $\ge 0$ [m], in the order of the wall the start was given |
| `exch` | inout | the caller's exchange between ranks |
| `events` | inout | the list of events: those of the call are added after the ones it holds |
| `fraction` | out | the part of `disp` the call applied, between 0 and 1 |
| `status` | out | `MORPH_OK`, or why the call was refused or failed |
| `material_at` | in, optional | the caller's function that gives the material at a point, as the start takes it; needed by a call whose first sub-step is of the start ([A sub-step of the start](#a-sub-step-of-the-start)) |

Let $d_\max$ be the largest displacement asked. With $d_\max = 0$ nothing moves and the fraction is 1. Otherwise the
call makes

$$n = \left\lceil \frac{d_\max}{\texttt{ds\_sub}\; h} \right\rceil$$

equal sub-steps, so that the largest stroke of one, $d_\max / n$, is at most `ds_sub` cells (0.3 by default).
Sub-step $k$ ends with the accumulated displacements

$$D = D_0 + \texttt{disp}\,\frac{k}{n},$$

$D_0$ those at the start of the call and the quotient taken first: at $k = n$ the call has added `disp` to the bit, and
the fraction $k/n$ is exact. The displacements of several calls add in the order of the calls.

An event that stops (a code below `MORPH_EV_STOP_LIMIT`,
[Status Codes and Events](../../user/reference/status-codes.md)) ends the call at the end of the sub-step that gave it:
the fraction is then $k/n$, the status stays `MORPH_OK` and the regression stays ready, in the state of that sub-step's
end. Only the events of a sub-step stop it: a call made with a list that already holds events runs as any other. The
stroke of an event is the largest accumulated displacement at the end of its sub-step.

## A sub-step

$\psi = \min(\max(\phi_{P0}, \phi), \phi_I)$ is the level set of the fluid, as `Morph_LS_Psi` composes it
([Inert Bodies and Start-Up](startup.md)). A sub-step does, in this order:

1. **$\psi$ at the start** of the sub-step.
2. **The front**: the zero level of $\phi$ and the tree of its segments ([Front and Distance](front.md)). Within a call
   they are those step 8 of the sub-step before made.
3. **The speed.** Each segment of the front takes a value, a slope and two bounds from the wall side nearest to its
   middle ([The speed on the front](#the-speed-on-the-front), `Morph_LS_Velocity_Wall`), and
   `Morph_LS_Velocity_Extend` gives the speed $V$ at every node of the band, within those bounds
   ([Speed in the Band](velocity.md)). No displacement asked is negative, so $V \le 0$: $\phi$ never decreases, the
   wall never grows back.
4. **The step** of the level set, `Morph_LS_HJ_Step` with $\Delta t = 1/n$ ([Grid of Blocks](blocks.md)). The speed is
   the displacement of the whole call, whose time is 1.
5. **The fluid of the step**: `Morph_LS_Checks_Fluid` compares the $\psi$ of step 1 with $\psi$ now, on the blocks of
   the start of the sub-step ([Checks of a Sub-Step](checks.md)): the walls that touched, the islands burnt out, the
   volume the fluid gained, the nodes back to solid.
6. **The band**, `Morph_LS_Band_Follow` with the margins $M h$ and `m_off` ([Band That Follows the Front](band-follow.md)).
   $\phi_{P0}$ and $\phi_I$ move to the new slots (`Morph_LS_Grid_Remap`); on the blocks just activated they are computed
   as the start computes them: the signed distance from the wall, and the inert field of the casing and the planes.
7. **The reinitialisation**, where the eikonal error $E$ exceeds its threshold
   (`Morph_LS_Reinit_If_Needed_Grid`, [Reinitialisation](reinitialisation.md)). Where it ran, the fluid is compared
   again, $\psi$ before it against $\psi$ after it, and what this finds is added to step 5's.
8. **The front again**: the zero level of $\phi$ as it is now, its tree, and the gather of $\phi$
   (`Morph_LS_Fill_Gather`, [Fill of New Blocks](fill.md)). The gather inside step 6 is of $\phi$ before the new set of
   blocks and before the reinitialisation; the wall nodes need the field as the sub-step leaves it.
9. **The wall nodes**, `Morph_LS_Nodes_Step` on that gather and front ([Wall Nodes](wall-nodes.md)), with the stroke
   $d_\max / n$, the passing across the anchors on, and the casing, the planes with their mirror flags and the held
   nodes of the start. Every node must then lie at least 3 nodes inside the grid's edge, as the start asks of the wall.
10. **The checks and the events**: the volume the burning sides swept (`Morph_LS_Checks_Swept`, each side with the
    displacement of its wall segment in the sub-step), $D$, the spans next to held anchors
    (`Morph_LS_Checks_Spans`), the sides whose two wall nodes became inert (`Morph_LS_Checks_Inert`), the fin pairs of
    the start within `fin_angle` (`Morph_LS_Checks_Fins`), the groups of steps 5 and 7 that are contacts, read on
    the wall of the start with $D$ and its limited slope along the wall (`Morph_LS_Checks_Contacts`,
    [The contacts](checks.md#the-contacts)), and the events of their touches and islands and of the ends
    (`Morph_LS_Checks_Events`)
    ([The events of a sub-step](#the-events-of-a-sub-step)).
11. **The sums** of the regression ([What the regression keeps](#what-the-regression-keeps)).

The fields that only the start reads ($\phi_0$, `cp0`, `nmat`) are freed at the first sub-step that is not of the
start.

### A sub-step of the start

A regression started with a start's stroke $t_0 > 0$ ([Regression Start](start.md)) begins with sub-steps of the
start. Sub-step $k$ is one while the start's fields are there and the largest accumulated displacement at its end,
$\max_s D_s$, is within $t_0$ (equal to it included). In it steps 2 to 7 give way to the start's field
([Inert Bodies and Start-Up](startup.md)):

- $\phi = \phi_0 + D_n$ at every node (`Morph_LS_Startup_Field`), with the $D$ of the end of the sub-step on the
  segments of the initial front (segment $s$ of `front0` is wall segment $s$), their limited slopes
  (`Morph_LS_Velocity_Slopes`, [Speed in the Band](velocity.md): a $D$ that jumps from one side to the next, a side
  that does not burn beside one that does, needs no break) and the materials of the wall. A rank that refuses the
  field is taken by all;
- the fluid: `Morph_LS_Checks_Fluid` on the $\psi$ of step 1 and $\psi$ now;
- no step, no band and no reinitialisation: the band of the start covers $M h + t_0$ from the initial front.
  `nreinit`, `nfall` and `e_last` stay as they are, and `nfell` adds the fallbacks of the field.

Steps 8 to 11 follow as in any sub-step, but for the field the wall nodes read. At their places they take the
start's field itself and its gradient (`Morph_LS_Startup_Point`, with the material that `material_at` gives at the
point), not the bicubic of its values at the grid's nodes: the gather carries the field to them
([Fill of New Blocks](fill.md)). The nodes are then on the zero level of the start's field to the rounding, wherever
the grid's nodes fall: where the wall moves by one displacement, at that distance from the initial wall.

The first sub-step that ends beyond $t_0$ is an ordinary one, from the $\phi$ of the start. It frees the start's
fields, and no sub-step of the start follows it: $D$ only grows. From there on the nodes read the bicubic of the
grid's values ([Regression Sub-Steps](../../vv/regression/substep.md) measures the difference on a round port). A
call whose first sub-step is of the start needs `material_at`; one that begins beyond $t_0$ does not.

`t0` is read at every call, as the other parameters. The band of the start was made for the $t_0$ given to it: a
larger one set later may take the front to the edge of the band, where the contour refuses.

### The speed on the front

The level set moves by $\phi_t + V \lvert\nabla\phi\rvert = 0$ over a time of 1 per call, so the speed of a point of
the front is minus the displacement asked where it is. The displacements are given per wall segment; the wall nodes
carry them to the front as it is now. Side $s$ of a chain of wall nodes, in chain order (node $k$ to node $k+1$, and
in a closed chain also the last node to the first), is the wall segment of the same place in the chain at the start,
wherever its nodes are now, and carries the displacement asked of it as the speed at its middle. A segment of the
front reads the line of the side nearest to its middle ([The speed from a wall](velocity.md#the-speed-from-a-wall)):
the side's value, with a slope along the wall taken from the two sides beside it and limited, flat at an extremum and
on the end sides of an open chain; a side whose two nodes coincide carries nothing.

The speed read at a node stays between the least and the largest of the displacements asked of that side and of
the two beside it. A displacement that jumps from one wall segment to the next, between two materials or beside a
segment that does not burn, therefore makes no overshoot and needs no flag, and the speed never changes sign.

### The events of a sub-step

Step 10 appends them in this order, each with the stroke: `SPAN_BLOCKEDGE`, `FACE_INERT`, `FIN_CONSUMED`, then
`FRONTS_MERGE` and `PATCH_CONSUMED` ([Checks of a Sub-Step](checks.md#the-events)). The face of an event is a wall
segment, in the order of the wall the start was given, or 0 where the event has none (`FRONTS_MERGE`, an island
burnt out). After a `FIN_CONSUMED` the caller gives the wall anew (a new start on a new mesh); a call made without
it advances one sub-step and returns the event again. The first three
give a side of the chains of wall nodes, which the sub-step makes the wall segment of that side; the ends of
`PATCH_CONSUMED` are wall segments already. `FACE_INERT` gives the first face that became inert and their number;
all of them are read from the regression: side $s$ of the chains, both of whose nodes have `reg%nodes%inert` set,
is wall segment `reg%cseg(s)`.

### Why the fluid is compared before the band

The checks compare $\psi$ at the two ends of a change, node by node. An island of propellant that burns out leaves its
blocks far from every front, and the band switches them off in the same sub-step: after the band, the nodes that
changed side are no longer held, and the island would go without an event. The fluid is therefore compared right
after the step, on the blocks of the start of the sub-step, and once more across the reinitialisation, which can also
move the zero level over a node.

### The two volumes

Each sub-step adds the volume the fluid gained (the cut cells of $\psi$) to `vol_fluid` and the volume the burning
sides swept to `vol_swept`. Their balance is read on the totals, never on one sub-step: the fluid's volume changes
when the zero level crosses a node, the swept volume with every move of the wall nodes. The two totals also differ
where the wall meets a body, by at most half a cell at each contact: in the cell that holds the contact point the
polygon of the cut cell is a triangle where the fluid is a rectangle. On a flat wall of width $W$ between two planes
on grid lines the fluid gained is $D\,W + (1 - f)\,h^2$, $f$ the part of a cell by which the front lies below a row of
nodes; the difference does not accumulate.

## Parameters

`reg%par` (`morph_reg_params_t`), given to the start and read by every call:

| Parameter | Default | |
|---|---|---|
| `M` | 4 | the band's half width, in cells: blocks within $M h$ of the front are active |
| `m_off` | 0 | [m] the band's off margin: blocks farther than this from the front are switched off; at least $M h$ |
| `ds_sub` | 0.3 | the largest stroke of a sub-step, in cells |
| `reinit_band` | 2 | the reinitialisation's measure $E$ runs over $\lvert\phi\rvert \le$ this many cells |
| `reinit_thr` | 0.03 | $E$ above this reinitialises |
| `reinit_iters` | 4 | the iterations of a reinitialisation; $4\,\texttt{reinit\_iters} \le M - 2$ |
| `reinit_beta` | 0.5 | its $\beta$ |
| `fin_angle` | 2 degrees (0.03490658503988659 rad) | the largest half-angle of a fin pair that gives `FIN_CONSUMED` ([Checks of a Sub-Step](checks.md#the-fins-that-vanish-all-at-once)); at most $\pi/4$ |
| `axisym` | false | the volumes in the meridian plane $(x, r)$, about the axis $r = 0$ |
| `t0` | 0 | [m] the start's stroke: the sub-steps are of the start while the largest accumulated displacement is within it |

The defaults of `M` and `m_off` are those of the start: a caller sets `m_off`, and with 4 iterations of the
reinitialisation an `M` of at least 18. The bound on `reinit_iters` keeps the reinitialisation, whose every iteration
reaches 4 nodes farther from the edge of the band, away from the nodes within 2 cells of the front.

## What the regression keeps

Beside the fields and the wall nodes, each sub-step updates in `reg`:

| Component | |
|---|---|
| `D(ns)` | the accumulated displacement of each wall segment |
| `vol_fluid`, `vol_swept` | the volume the fluid gained and the volume the burning sides swept, since the start |
| `nsub`, `nreinit` | the sub-steps made, and those that reinitialised |
| `nfall` | the nodes the band's fill gave by its fallback |
| `nfell` | the nodes the start's field gave by its fallback, in the sub-steps of the start |
| `nback` | the nodes that went back from fluid to solid |
| `nfalse` | the groups of the fluid that were no contact ([The contacts](checks.md#the-contacts)): no event |
| `e_last` | the eikonal error $E$ of the last sub-step |
| `cnt` | what fired in the wall nodes' steps (`morph_ls_nodes_count_t`) |

All are 0 at the start. Between two calls `Morph_Regression_Pack` writes them, with the fields and the wall nodes, into
the state of a restart ([Restart State](state.md)).

## The contract

The contract that all the level-set modules share is on the [Surface Regression](index.md) page. For this module:

- **Order of operations.** The parentheses of the formulas are part of the contract, as in `Morph_LS_HJ`: an
  implementation of the same formulas in the same order gives the same bits.
- **A collective.** `Morph_Regression_Advance` is a collective: every rank calls it with the same `disp`, outside any
  OpenMP region. The front, the wall nodes, the events and the sums are the same on every rank, with the same bits for
  any split of the blocks among the ranks and any number of threads.
- **Refusals.** It never stops and writes nothing. A refused call returns before the first sub-step, on every rank when
  one rank refuses, with the fraction 0 and the regression untouched. The refusals, in the order they are tried:

| Refused | Status |
|---|---|
| a regression not started | `MORPH_ERR_SHAPE` |
| `disp` not one value per wall segment | `MORPH_ERR_SHAPE` |
| a displacement negative or not finite | `MORPH_ERR_INPUT` |
| `ds_sub` not finite and positive | `MORPH_ERR_INPUT` |
| $M h$ not finite and positive | `MORPH_ERR_INPUT` |
| `m_off` not finite, or below $M h$ | `MORPH_ERR_INPUT` |
| `reinit_iters` below 0 | `MORPH_ERR_INPUT` |
| `reinit_beta` below 0 or not finite | `MORPH_ERR_INPUT` |
| `reinit_band` not finite and positive | `MORPH_ERR_INPUT` |
| a `reinit_thr` that is a NaN | `MORPH_ERR_INPUT` |
| $4\,\texttt{reinit\_iters} > M - 2$ | `MORPH_ERR_INPUT` |
| an open chain of wall nodes with neither a casing nor a plane for its ends | `MORPH_ERR_INPUT` |
| a start's stroke `t0` negative or not finite | `MORPH_ERR_INPUT` |
| `fin_angle` below 0, above $\pi/4$ or not finite | `MORPH_ERR_INPUT` |
| more sub-steps than half the largest integer | `MORPH_ERR_INPUT` |
| `material_at` not given, where the first sub-step of the call is of the start | `MORPH_ERR_INPUT` |
| ranks that ask different largest displacements | `MORPH_ERR_INPUT` |
| an exchange that fails | its status |

- **A failure in a sub-step.** A status that is not `MORPH_OK` from a piece of a sub-step returns at once: an exchange
  that fails, a zero level at the edge of the band or none left, a block just activated beyond an open end of the
  casing, a wall node within 3 nodes of the grid's edge, a start's field refused. The fraction is the part the
  sub-steps before it applied. Once the step of that sub-step, or the start's field, has changed $\phi$ the regression
  is left not ready, its fields those of a sub-step half done: the caller frees it, and a further call is refused. A
  failure before that (the first front of a call) leaves it ready and untouched.

## Public routines

| Routine | What it does |
|---|---|
| `Morph_Regression_Advance` | moves a started regression by the displacement asked of each wall segment, in sub-steps, until all of it is applied or an event stops the call; a collective |

Verification: [Regression Sub-Steps](../../vv/regression/substep.md).
