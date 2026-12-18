# Grid of Blocks

The grid of blocks splits the level-set grid into square blocks of `nbn` × `nbn` nodes, each on the
rank its caller chooses, and runs the [level-set step](level-set.md) on the blocks so that it gives
the bits of the step on the whole grid, for any split. This is how the level-set field of the
regression is shared among the processes of a parallel run. Module `Morph_LS_Grid`
([`src/lib/levelset/Morph_LS_Grid.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_Grid.f90));
the ranks talk through `morph_exchange_t`
([`src/lib/parallel/Morph_Exchange.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/parallel/Morph_Exchange.f90)),
whose contract is on [Ranks and Threads](../../development/parallel.md).

## Blocks, ranks and slots

- A **rank** is one process of the caller's parallel run, numbered from 0 to `nranks` − 1. MORPH
  uses no MPI: it learns its rank and the number of ranks from the exchange, and talks to the other
  ranks only through it.
- The grid has `nblk(1)` × `nblk(2)` **blocks** of `nbn` × `nbn` nodes and spacing $h$, with
  `nbn` ≥ 3, the depth of the ghosts. Node $(i, j)$ of the whole grid lies at
  $\mathbf x_0 + (i-1,\ j-1)\,h$, with $\mathbf x_0$ given to `Morph_LS_Grid_Init` (the origin when
  absent; the step does not use it).
- Block `b = ib + (jb-1)*nblk(1)` holds the nodes `i = (ib-1)*nbn+1 .. ib*nbn` and
  `j = (jb-1)*nbn+1 .. jb*nbn` of the whole grid, and lives on rank `owner(b)`, which the caller
  chooses. Its sides W, E, S, N face low $i$, high $i$, low $j$ and high $j$.
- A block is **active** when it holds $\phi$ and moves. Every block is active unless the caller gives
  an active set: that is the [narrow band](narrow-band.md).
- A rank keeps its own active blocks in block order, each in a **slot**: its field is
  `phi(nbn, nbn, slot)`. `blk(s)` is the block of slot `s`, and `slot(b)` the slot of block `b` on its
  rank, 0 when the block is inactive or on another rank.

`Morph_LS_Grid_Scatter` copies this rank's active blocks out of an array of the whole grid.
`Morph_LS_Grid_Gather` copies them back and writes only the nodes of this rank's active blocks, so that
every rank can gather into one array shared in memory.

## The ghosts between the stages

The kernels of the step work on each block with three ghost layers,
`w(1-NG:nbn+NG, 1-NG:nbn+NG, slot)`. Before each stage, `Morph_LS_Halo_Fill` fills the three layers
along each side of each block:

| The side faces | Its ghosts are |
|---|---|
| an active block on the same rank | copied from that block's nodes |
| an active block on another rank | swapped through the exchange |
| the edge of the grid | the linear extrapolation of the block's own nodes, as on the whole grid |
| an inactive block | built by `Morph_LS_Ghosts_Upwind` from the speed, or extrapolated linearly without it ([Narrow Band](narrow-band.md)) |

A block has at least three nodes per side, so the block beyond a side holds all the ghosts of that
side. The corners of `w` are neither filled nor read.

<figure>
  --8<-- "docs/theory/regression/images/blocks-ranks.svg"
  <figcaption>The grid of the regression's start on a grain in its casing, 11 × 5 blocks of 8 × 8 nodes split by columns over 3 simulated ranks, a colour each: the active blocks are the darker ones, numbered by their slot on their rank (11, 11 and 3 of them), the magenta line is the zero level of φ0, and a circle marks each side across which a strip travels each way between two ranks (12 strips). Right: block 54 of rank 2 and its three ghost layers as Morph_LS_Halo_Fill fills them, received from rank 1 through the exchange, copied from block 43 of its own rank, built from the speed toward the inactive block 55 (linear without it) and extrapolated at the edge of the grid; the corners are not filled.</figcaption>
</figure>

With every block active, no side faces an inactive block, and every value a stencil reads is the one
it reads on the whole grid: inside the grid the ghosts are the nodes themselves, and at its edge they
are extrapolated from the same two nodes. So `Morph_LS_HJ_Step` gives the bits of
`Morph_LS_HJ_Step_Full`, for any blocks, any split among ranks and any number of threads.

## The messages

A **strip** is the 3 × `nbn` ghost values along one side of one block, in the order of that block's
array ($i$ fastest). Each rank lists the strips it sends and receives from the grid and its active set
alone, in one order: by rank, then by the block that receives, then by its side (W, E, S, N). Every
rank holds the same owners and the same active set, so the lists of a sender and of its receiver agree
without a message. Only strips between two active blocks travel, and those between two blocks of one
rank are copied. A fill packs the strips for the other ranks in that order, swaps them in one call of
the exchange, and unpacks them into the ghosts.

## How the grid uses the exchange

The library talks to the other ranks only through `morph_exchange_t`: a swap of packed buffers with the
contract of `MPI_Alltoallv`, an allgather, and a sum of one partial per block taken in block order, which
has the same bits for any number of ranks. The caller implements it with its own MPI;
`morph_exchange_serial_t` is one rank's, and the tests run several ranks in one process with
`morph_exchange_sim_t` ([Grid of Blocks](../../vv/regression/blocks.md) in the V&V). The contract in full,
and how to implement it with MPI, is on [Ranks and Threads](../../development/parallel.md). The grid of
blocks and the reinitialisation use the calls as follows:

| Call | What it is used for |
|---|---|
| `rank()`, `nranks()` | `Morph_LS_Grid_Init` takes this rank and the number of ranks; the step, the update and the routines of the reinitialisation check that the exchange is the grid's |
| `swap` | the strips of a ghost fill, one call per fill, with the counts of this rank's lists |
| `allgather` | the verdicts of every collective (in the step, with whether $V$ moves anything); the sizes and the requests of an update |
| `ordered_sum` | the sums and the counts of the measure of the [reinitialisation](reinitialisation.md), block by block |

## Collectives

A **collective** is a call that exchanges data with the other ranks. Every rank makes it, in the same
order, outside any OpenMP region: a rank that skips one leaves the others waiting.

| Routine | Collective | Exchanges |
|---|---|---|
| `Morph_LS_Grid_Init`, `Morph_LS_Grid_Scatter`, `Morph_LS_Grid_Gather`, `Morph_LS_Grid_Remap` | no | none |
| `Morph_LS_Halo_Fill` | yes | one swap |
| `Morph_LS_HJ_Step` | yes | one allgather, then one fill per stage |
| `Morph_LS_Grid_Update` | yes | two allgathers ([Narrow Band](narrow-band.md)) |

The step is a collective that decides with all the ranks. Every rank checks its own arguments, then
all share their verdicts, and whether $V$ moves anything, in one allgather, so that either every rank
leaves early or none does: a rank that left alone would leave the others waiting in the next exchange.
When one rank refuses, every rank refuses with $\phi$ untouched, the refusing rank with its own message
and the others with the code of the first refusing rank. When $V = 0$ on every block of every rank,
every rank leaves with $\phi$ untouched, bit for bit, as on the whole grid.

`Morph_LS_Halo_Fill` on its own refuses a `w` (or a speed) of another shape on that rank only, before
the exchange, and the other ranks then wait in it. The step therefore checks the shapes first,
together. The rules shared by all the level-set modules are on [Surface Regression](index.md).

## One step on blocks

`Morph_LS_HJ_Step(grid, exch, phi, vls, dt, status)` takes `phi` and the speed `vls` on this rank's
slots, both `(nbn, nbn, slots)`:

1. the verdicts, and whether $V \ne 0$ somewhere, shared in one allgather; every rank leaves when one
   refuses or when $V = 0$ everywhere;
2. at each of the three stages: the stage's state copied into `w`, the ghosts filled by
   `Morph_LS_Halo_Fill` with the speed, then on each slot `Morph_LS_Rate` and `Morph_LS_RK3_Combine`
   (an OpenMP loop over the slots);
3. $\phi$ assigned after the third stage only, so an exchange that fails during the step returns its
   status with $\phi$ untouched.

## Refusals

| Routine | `MORPH_ERR_SHAPE` | `MORPH_ERR_INPUT` | `MORPH_ERR_EXCHANGE` |
|---|---|---|---|
| `Morph_LS_Grid_Init` | `nbn` < 3, fewer than one block along an axis, `owner` or `active` without one value per block | $h \le 0$ or NaN, an $\mathbf x_0$ that is not finite, a block on a rank that does not exist | an exchange that is not rank 0 .. n − 1 of n ≥ 1 |
| `Morph_LS_HJ_Step` | `phi` or `vls` not of the grid's shape (a grid not initialised has no shape) | $\Delta t < 0$ or NaN | an exchange that is not the grid's |
| `Morph_LS_Halo_Fill` | `w` or `vls` not of the grid's shape, on that rank only | | |
| `Morph_LS_Grid_Scatter`, `Morph_LS_Grid_Gather` | arrays not of the grid's shape | | |

A refused Init leaves the grid not initialised, and the calls that take it refuse it. Nothing stops and
nothing is written; the codes are on [Status Codes and Events](../../user/reference/status-codes.md).

## What is left to the caller

- **The split.** `owner(b)` for every block. Every rank derives its strips from the owners and the
  active set, so both must be the same on every rank.
- **The exchange.** A `morph_exchange_t` over its own ranks, or `morph_exchange_serial_t` on one rank.
- **The order of the calls.** Every rank makes the same collectives in the same order, outside any
  OpenMP region.
- **The fields.** `phi` and the speed on this rank's slots; `Morph_LS_Grid_Scatter` and
  `Morph_LS_Grid_Gather` move them from and to an array of the whole grid.

## Public routines

| Routine | What it does |
|---|---|
| `morph_ls_grid_t` | the grid: `nbn`, `nblk`, `h`, `x0`, this rank `me` of `nranks`, `owner`, `active`, the slots (`blk`, `slot`) and this rank's strips |
| `Morph_LS_Grid_Init(grid, nbn, nblk, h, owner, exch, status, active, x0)` | the grid, its split among the ranks, its active set (every block when absent), the position of its first node, and the strips this rank sends and receives; talks to no other rank |
| `Morph_LS_Grid_Update(grid, exch, want, from, status)` | a new active set ([Narrow Band](narrow-band.md)); a collective |
| `Morph_LS_Grid_Remap(from, a, status)` | a field of slots moved to the slots of an update ([Narrow Band](narrow-band.md)) |
| `Morph_LS_Grid_Scatter(grid, full, phi, status)` | this rank's active blocks out of the whole grid |
| `Morph_LS_Grid_Gather(grid, phi, full, status)` | this rank's active blocks into the whole grid, its nodes only |
| `Morph_LS_Halo_Fill(grid, exch, w, status, vls)` | the ghosts of this rank's blocks; a collective |
| `Morph_LS_HJ_Step(grid, exch, phi, vls, dt, status)` | one step of the level-set equation on this rank's blocks; a collective |

The verification is on [Grid of Blocks](../../vv/regression/blocks.md) in the V&V.
