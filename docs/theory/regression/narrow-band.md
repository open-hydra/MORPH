# Narrow Band

The narrow band keeps only some blocks of the [grid of blocks](blocks.md) active: they hold $\phi$ and
move, and the others hold nothing. Near the front, the field of the band is the field of the whole grid
up to two errors that come from far from it, and both fall as the margin between the front and the
inactive blocks grows. The band is part of `Morph_LS_Grid`
([`src/lib/levelset/Morph_LS_Grid.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_Grid.f90):
the active set, `Morph_LS_Grid_Update`, `Morph_LS_Grid_Remap`); its ghosts toward an inactive block are
built by `Morph_LS_Ghosts_Upwind` in `Morph_LS_HJ`
([`src/lib/levelset/Morph_LS_HJ.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_HJ.f90)).

## The active set

The **band** is the set of active blocks; the **margin** is how far from the front the inactive
blocks stay. The active set is the same on every rank: all the blocks, or the set given to
`Morph_LS_Grid_Init` (`active`, one flag per block), then the set of each `Morph_LS_Grid_Update`.

<figure>
  --8<-- "docs/theory/regression/images/narrow-band-start.svg"
  <figcaption>The band of the regression's start on a grain in its casing (M = 4, h = 1/32 m): the 25 active blocks of 55, shaded, are those with a node within M h of the extended front (dashed line); the number in each block is the least distance of its nodes from that front, in units of h. The inactive blocks hold nothing and stay at least 4.3 h from the front: the margin of this band.</figcaption>
</figure>

`Morph_LS_Grid_Update(grid, exch, want, from, status)` is a collective in which a block is active when
at least one rank asks for it (`want(b)` true there), and inactive when none does. The rank whose block
the front approaches asks for the blocks beyond it, whoever owns them. The update then rebuilds the
slots and the strips of each rank from the new set: the schedule that an Init with that set would
give. A set with no block at all is allowed; the step, the scatter and the gather then have no slot
and do nothing.

The update takes two allgathers:

1. Every rank checks its own arguments and shares its verdict, the number of blocks of its grid and
   the number of its requests. When one rank refuses, every rank refuses, the grid untouched and
   `from(s) = s`: the refusing rank with its own message, the others with the code of the first
   refusing rank. The refusals are `want` without one value per block or a grid not initialised
   (`MORPH_ERR_SHAPE`), an exchange that is not the grid's, and grids of different sizes on different
   ranks (`MORPH_ERR_EXCHANGE`, on every rank).
2. The requests of every rank are gathered: the new set is what any rank asks for.

An exchange that fails returns its status with the grid untouched.

## Slots after an update

For each new slot `s` of this rank, the update returns `from(s)`, the slot its block had before, or 0
for a block just activated. `Morph_LS_Grid_Remap(from, a, status)` moves any field of slots,
`a(:, :, slot)` ($\phi$, $V$ or any other), with it: the new slot `s` takes the old slot `from(s)` bit
for bit, or a quiet NaN (the bits `0x7FF8000000000000`) where `from(s)` = 0. The caller fills the new
slots ([Fill of New Blocks](fill.md)), and a slot left unfilled shows in the results. The remap talks to
no other rank. It refuses, the field untouched, a field not allocated or a `from` that names a slot the
field does not have (`MORPH_ERR_SHAPE`).

## The ghosts at the edge of the band

The ghosts toward an inactive neighbour come from the block's own nodes, and no message carries them.
At every stage of a step, `Morph_LS_Ghosts_Upwind` takes them line by line from the speed: linear where
the characteristics enter the block, and quadratic where they leave it. The **characteristics** are
the paths along which the level-set equation carries the values of $\phi$; they run along
$V\,\nabla\phi/\lvert\nabla\phi\rvert$. At the edge of the grid the ghosts stay linear, as on the whole
grid.

On a line of interior nodes $u_1, \dots, u_n$ across the block, $u_1$ at the low side and $u_n$ at
the high side, with $v$ the speed at the node at the side:

- the characteristics enter across the low side when $v_1\,(u_2 - u_1) > 0$, and across the high side
  when $v_n\,(u_n - u_{n-1}) < 0$. The inequalities are strict: $v = 0$ and a flat line do not enter;
- every line first takes the linear ghosts of `Morph_LS_Ghosts_Extrap`;
- where the characteristics do not enter, the quadratic term through the last three nodes is added.
  On the low side, for $k = 1, 2, 3$,

$$
u_{1-k} = \bigl[u_1 - k\,(u_2 - u_1)\bigr] + \frac{k(k+1)}{2}\,\bigl(u_1 - 2u_2 + u_3\bigr),
$$

and on the high side

$$
u_{n+k} = \bigl[u_n + k\,(u_n - u_{n-1})\bigr] + \frac{k(k+1)}{2}\,\bigl(u_n - 2u_{n-1} + u_{n-2}\bigr).
$$

The bracket is the linear ghost as stored, so the lines that enter keep the bits of the linear
extrapolation in any build. Only the lines across the interior are filled; the corner ghosts are left
as they are. The rule needs three nodes along the axis, and a block has at least three.

`Morph_LS_Halo_Fill(grid, exch, w, status, vls)` uses `Morph_LS_Ghosts_Upwind` toward an inactive block
when it is given the speed `vls`, as every stage of the step gives it. Without the speed, as in the
[reinitialisation](reinitialisation.md) and its measure, the ghosts toward an inactive block are
linear.

## Every active node at its full speed

Every active node moves at its full speed. MORPH puts no window on the speed, no factor that slows the
nodes far from the front: a node whose speed is zero never changes, so it never comes back into the
window, and the levels ahead of a moving front pile up against it.

The band then differs from the whole grid only by two errors that come from far from the front: the
extrapolated ghosts at the edge of the band, and the values a block starts from when it becomes active.
Both fall as the margin grows. The caller chooses how far from the front the inactive blocks stay, asks
for the blocks and fills the new ones ([Band That Follows the Front](band-follow.md),
[Fill of New Blocks](fill.md)).

## Why two kinds of ghosts

What the ghosts carry moves into the band where the characteristics enter it, behind the front, and
out of the band where they leave it, ahead of the front. Where they leave, a quadratic follows the
curvature of the level sets and brings the band's front closer to the whole grid's. Where they enter,
what a quadratic puts in the ghosts moves into the band, and with a quadratic there the band drifted
away from the whole grid.

The numbers below come from a Python emulation of this scheme: 240 × 240 nodes, blocks of 8 × 8, a
block active when the front comes within 9.5 $h$ of its nodes, $h$ the node spacing. Times are the
distance the front has moved, in $h$.

On an expanding circle after 39.9 $h$, the distance between the band's front and the whole grid's
was:

| Ghosts where the characteristics enter | Ghosts where they leave | Band's front from the whole grid's |
|---|---|---|
| linear | linear | $8.70 \times 10^{-5}\,h$ |
| linear | exact | $1.61 \times 10^{-6}\,h$ |
| exact | linear | $8.70 \times 10^{-5}\,h$ |
| quadratic | quadratic | $5.34 \times 10^{-7}\,h$, but elsewhere the band drifted $8100\,h$ away from the whole grid ($1330\,h$ after $60\,h$ on two merging circles) |

The **switched ghosts**, linear where the characteristics enter and quadratic where they leave, are
the ones the code builds. In the same emulation:

- they brought the front 30.4 to 109.5 times closer to the whole grid's than linear ones on an
  expanding and a shrinking circle after 39.9 $h$ and 75 $h$, and on an expanding circle with a speed
  from −1 to 1/2 after 39.9 $h$; and 2.8 times closer on the merging circles after 60 $h$, where the
  side behind the front matters too;
- the largest distance elsewhere was the same as with linear ghosts, to three digits;
- with blocks activated within 18.5 $h$ of the front, filled with the exact solution and dropped
  beyond 26.5 $h$, the band's front stayed within 4.3 % of the whole grid's own error against the exact
  solution, every 6 $h$ and at the end, on the expanding and the shrinking circle (to 39.9 $h$) and on
  the merging circles (to 54 $h$). With linear ghosts no margin up to 24.5 $h$ did (24.6 % on the
  merging circles at 24.5 $h$).

## What the band guarantees

- **The same set on every rank.** The update is a collective, and every rank derives its slots and
  strips from the same set.
- **No message for the edge of the band.** Only strips between two active blocks travel.
- **The step on a band is the step on blocks.** `Morph_LS_HJ_Step` gives the speed to each of its fills,
  so `Morph_LS_Ghosts_Upwind` builds the ghosts toward the inactive blocks at every stage. With every
  block active, no side faces an inactive block, and the band gives the bits of the whole grid.
- **New slots marked.** The new slots hold NaN until the caller fills them, so a slot left unfilled
  shows in the results.

## Public routines

| Routine | What it does |
|---|---|
| `Morph_LS_Grid_Init(grid, nbn, nblk, h, owner, exch, status, active, x0)` | a grid with its active set, one flag per block (every block when absent) |
| `Morph_LS_Grid_Update(grid, exch, want, from, status)` | the new active set, what at least one rank asks for, and `from(s)` for each new slot; a collective |
| `Morph_LS_Grid_Remap(from, a, status)` | a field of slots moved with an update, NaN in the new slots; talks to no other rank |
| `Morph_LS_Ghosts_Upwind(u, v, axis, side)` | the ghosts of one side toward an inactive block: linear where the characteristics enter, quadratic where they leave |
| `Morph_LS_Halo_Fill(grid, exch, w, status, vls)` | the ghosts of every side of this rank's blocks; toward an inactive block from the speed when `vls` is given, else linear; a collective |

The verification is on [Narrow Band](../../vv/regression/narrow-band.md) in the V&V.
