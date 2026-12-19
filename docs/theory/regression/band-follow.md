# Band That Follows the Front

The level set holds $\phi$ only on a narrow band of blocks around the front, and the front moves. After each step,
`Morph_LS_Band` (`src/lib/levelset/Morph_LS_Band.f90`) decides which blocks hold $\phi$: those near the front become
active, those far from it inactive, and the blocks just activated are filled.

**Terms.** The grid of blocks cuts the whole grid into blocks of $n_b \times n_b$ nodes (`nbn` in the code); the
*active* blocks are the *band* and hold $\phi$. Each block lives on one *rank*, its *owner*, which keeps its active
blocks in its *slots*. A new set of active blocks is made by `Morph_LS_Grid_Update`, a *collective* (a call that every rank makes, in the
same order) in which a block is active when at least one rank asks for it ([Grid of Blocks](blocks.md),
[Narrow Band](narrow-band.md)). The *front* is the piecewise-linear zero level of $\phi$
([Front and Distance](front.md)).

## The decision of a block

A block $b$ is wanted when the least distance of its nodes from the front is at most a threshold:

$$
d_b = \sqrt{\min_{k \in b} d_k^2} \;\le\; \text{thr},
$$

with $d_k^2$ the squared distance of node $k$ from its nearest point on the front (`Morph_AABB_Nearest`). The least
is taken over the squared distances, then one square root: the same bits as the least of the roots, since the root
is monotone and correctly rounded.

**Two thresholds.** The threshold is `m_on` for an inactive block and `m_off` for an active one, with
`m_on` ≤ `m_off`: a block switches on within `m_on` of the front, and off only beyond `m_off`.

| Block before the update | Least distance $d_b$ | After the update |
|---|---|---|
| inactive | $\le$ `m_on` | switched on, and filled |
| inactive | $>$ `m_on` | left off |
| active | $\le$ `m_off` | kept, $\phi$ untouched |
| active | $>$ `m_off` | switched off |

A single threshold would switch a block whose distance hovers about it on and off from step to step. A block switched
off loses its $\phi$, and one switched on starts from the values of the fill, one of the two errors by which the band
differs from the whole grid ([Grid of Blocks](blocks.md)). With two thresholds, a block between them keeps its state.

## Bounds that spare the nodes

Measuring a block costs a nearest point per node, $n_b^2$ of them, and most blocks are far from the front or deep in
the band. The distance to a set moves no more than the point that measures it, and every node of a block is within
the half diagonal $r$ of the centre of the box of its nodes. The distance of the centre alone therefore bounds the
least distance of the nodes:

$$
d_c - r \;\le\; d_b \;\le\; d_c + r .
$$

`Morph_LS_Band_Block` measures the centre first. With $\mathbf x_a$ and $\mathbf x_b$ the first and the last node of
the block, along each axis

$$
c = x_a + 0.5\,(x_b - x_a), \qquad d_c = \sqrt{d^2(\mathbf c)}, \qquad
r = \bigl((0.5\sqrt 2)\,(n_b - 1)\bigr)\,h, \qquad \sigma = 10^{-9}\,h ,
$$

| Test | Decision |
|---|---|
| $d_c - r > \text{thr} + \sigma$ | not wanted, no node measured |
| $d_c + r < \text{thr} - \sigma$ | wanted, no node measured |
| otherwise | every node measured: the exact decision |

The bounds hold for the exact distances. The slack $\sigma$ covers the roundings of the computed ones, some
$\varepsilon$ (`epsilon(1.0_R8)`, $2^{-52}$) times the coordinates ($\varepsilon$ times a coordinate reaches
$\sigma$ at $4.5\times10^{6}\,h$ from the origin). `Morph_LS_Band_Block` decides one block and says whether it
measured every node (`exact`). An empty front gives a block not wanted and not measured. The verification checks the bounds against every node
([Band That Follows the Front](../../vv/regression/band-follow.md)).

## The update after a step

`Morph_LS_Band_Follow` is the update after a step, a collective:

```mermaid
flowchart TD
    A["Every rank checks its arguments; the verdicts are shared"] --> B["Morph_LS_Contour: the zero level of phi after the step"]
    B --> C["Morph_AABB_Build: the tree of its segments"]
    C --> D["The decision of each block of this rank, active or not: m_off if active, m_on if not"]
    D --> E["Morph_LS_Fill_Gather: phi before the update"]
    E --> F["Morph_LS_Grid_Update: the new set, each rank asking for its own blocks"]
    F --> G["Morph_LS_Grid_Remap: phi moved to its new slots"]
    G --> H["Morph_LS_Fill_Blocks: the blocks just activated filled"]
    H --> Z["Return: the new set, phi on it, from and nfall"]
    A -.->|refused| R["Return: grid and phi untouched, from the identity, nfall 0"]
    B -.->|"refused, or an empty front"| R
    E -.->|refused| R
```

1. Every rank checks its arguments and all share their verdicts, with the number of blocks of each rank's grid.
2. The zero level of $\phi$ after the step (`Morph_LS_Contour`); an empty front is refused.
3. The tree of boxes over its segments (`Morph_AABB_Build`).
4. The decision of each block of this rank, active or not, with `m_off` for an active block and `m_on` for an
   inactive one (an OpenMP loop over the blocks).
5. The gather of $\phi$ before the update (`Morph_LS_Fill_Gather`).
6. The new set (`Morph_LS_Grid_Update`): each rank asks for the blocks it owns and wants.
7. $\phi$ moved to its new slots (`Morph_LS_Grid_Remap`): the slot of a block just activated holds a NaN.
8. The slots of the blocks just activated filled from the front and the gather of $\phi$ before the update
   (`Morph_LS_Fill_Blocks`, [Fill of New Blocks](fill.md)).

The routine returns the grid and $\phi$ on the new set, `from` and `nfall`. For each new slot $s$, `from(s)` is the
slot its block had before, 0 for a block just activated: the other fields that the caller keeps by slot (the speed)
move with it (`Morph_LS_Grid_Remap`), or are made again on the new set. `nfall` counts the nodes of all the ranks
whose fill fell back. A call makes 15 allgathers and 2 swaps: 1 for the verdicts, 4 and a swap in the contour, 6
and a swap in the gather, 2 in the update and 2 in the fill.

Every rank has the same front, so a block's decision does not depend on the rank that makes it, nor the new set on
how the blocks are split. The thresholds are arguments: the caller chooses the margin between the front and the
inactive blocks.

<figure>
  --8<-- "docs/theory/regression/images/band-follow-burnback.svg"
  <figcaption>The active blocks (grey) and the zero level of φ (magenta) at four times of the burn-back of The Level-Set Step, on 20 × 20 blocks of 8 × 8 nodes: after each step on the blocks (V = −1), Morph_LS_Band_Follow switches a block on within 6.5h of the front and off beyond 14.5h; amber, the blocks switched on since the panel before. The band widens across the propellant as the two walls close in, then shrinks round the five islands, and its zero level stays within 0.032 h of that of the same steps on the whole grid. The step and the update are chained for this figure in the order their contracts fix; MORPH has no regression loop yet.</figcaption>
</figure>

## Refusals

Every refusal comes before the new set: the grid and $\phi$ untouched, `nfall` 0 and `from(s)` = $s$ (no slot for a
grid not initialised). The refusals are taken by every rank.

| Stage | Status | Refused |
|---|---|---|
| the arguments, every rank's verdicts shared | `MORPH_ERR_SHAPE` | a grid not initialised; `phi` not allocated, or not the grid's |
| | `MORPH_ERR_EXCHANGE` | an exchange that is not the grid's; grids of different sizes on different ranks |
| | `MORPH_ERR_INPUT` | `m_on` not finite or not positive; `m_off` not finite or below `m_on` |
| the zero level (`Morph_LS_Contour`) | `MORPH_ERR_INPUT` | a value of $\phi$ that is not finite; the zero level at the edge of the band |
| the front | `MORPH_ERR_INPUT` | an empty front (no zero level on the active blocks) |
| the gather (`Morph_LS_Fill_Gather`) | `MORPH_ERR_SHAPE` | fewer than 4 nodes along an axis of the grid |

An exchange that fails returns its status. Before the new set, everything is untouched. In the fill, after the new
set, the status comes with the new set and `from`, and the new blocks are either not filled (a NaN) or filled with
`nfall` 0: the caller stops.

## Contract

The contract that the level-set modules share is on [Surface Regression](index.md). What is specific here:

- **Order of operations.** The parentheses of the formulas are part of the contract, as in `Morph_LS_HJ`: a build
  without fused multiply-adds gives the bits of any implementation of the same formulas in the same order.
- **The other ranks.** `Morph_LS_Band_Follow` is a collective: every rank calls it, in the same order, outside any
  OpenMP region; the ranks share their verdicts, so either every rank refuses or none does. `Morph_LS_Band_Block`
  talks to no other rank.
- **Never stops, no I/O.** Refused arguments return `MORPH_ERR_SHAPE`, `MORPH_ERR_INPUT` or `MORPH_ERR_EXCHANGE`
  in the status; the fill's fallbacks are counted, not refused.
- **Left to the caller.** The thresholds `m_on` and `m_off`; the other fields kept by slot, moved with `from` or
  made again on the new set; stopping when an exchange fails in the fill.

## Public routines

| Routine | What it does |
|---|---|
| `Morph_LS_Band_Block` | the decision of one block against a threshold, and whether every node was measured |
| `Morph_LS_Band_Follow` | the update of the band after a step: the new set, $\phi$ on it, the new blocks filled (a collective) |

Verification: [Band That Follows the Front](../../vv/regression/band-follow.md).
