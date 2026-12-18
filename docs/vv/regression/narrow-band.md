# Narrow Band

`test_morph_ls_band` verifies the narrow band of the level-set grid of blocks: the active set,
`Morph_LS_Grid_Update` and `Morph_LS_Grid_Remap`, the ghosts toward an inactive block
(`Morph_LS_Ghosts_Upwind`), and the step on the active blocks only. The unit program is
`test/unit/test_morph_ls_band.f90`. ctest runs it at 1 and 8 threads (`unit_test_morph_ls_band_omp1`,
`unit_test_morph_ls_band_omp8`) and compares the two outputs byte for byte
(`unit_test_morph_ls_band_threads_identical`), all three with the label `unit`. Like the grid of blocks,
it asks ctest for 4 processors at 1 thread and is stopped after 300 s.

```bash
ctest --test-dir build -R 'unit_test_morph_ls_band_(omp|threads)'
```

The method is on [Narrow Band](../../theory/regression/narrow-band.md), with the emulation study behind
the two kinds of ghosts ([Why two kinds of ghosts](../../theory/regression/narrow-band.md#why-two-kinds-of-ghosts)).

## Setup

**The oracle.** The reference is an oracle written in the test on the whole grid. For each active
block, the ghosts of a side are the whole grid's nodes beyond it when the block there is active; at the
edge of the grid, the linear extrapolation of the block's own nodes; toward an inactive block,
`Morph_LS_Ghosts_Upwind` when the fill has the speed (and every stage of a step has it), else the linear
extrapolation. The oracle then applies the rate and the stage of `Morph_LS_HJ`; the inactive blocks keep
their values. With every block active the oracle is itself the step on the whole grid,
`Morph_LS_HJ_Step_Full`, and the test checks that too. Every comparison is bit for bit, the 64 bits of
each value, NaN included.

**The ghosts alone.** `Morph_LS_Ghosts_Upwind` is checked on its own on lines of integers, whose ghosts
are exact in any build, with or without fused multiply-adds. On a block of 4 × 4 nodes the lines are
$(i-1)^2$ and a line 5, 5, 7, 12 that starts flat; the speed at the two edge nodes of the four lines
is −1, +1, 0 and −1, with the opposite sign at the nodes next to them (the speed is read at the edge
node only). The expected ghosts are written by hand: linear where the line enters, quadratic where it
leaves, quadratic for $V = 0$ and for the flat line, the other ghosts and the corners untouched; on
both sides of both axes.

**The fields** are those of [Grid of Blocks](blocks.md): the distance to a circle, $V$ from −1 to 1/2
across $x$, $h = 1/32$, 4 steps of $0.4\,h$. The active sets are all the blocks, none, one block, a
checkerboard, a ring and scattered blocks, on blocks of 3, 5 and 8 nodes and 1 to 4 ranks.

**A band that follows a circle.** On 8 × 7 blocks of 5 nodes, a circle grows by 0.6 block per step from
a quarter of the grid's smaller side, and the blocks within 1.5 blocks of it are wanted. Over 6 steps,
each preceded by an update and a remap, the blocks that join take the distance to the circle of their
step, and those that leave become NaN in the oracle. The requests are split among the ranks in two
ways: on 1 and 3 ranks each rank asks for the wanted blocks it owns and the wanted neighbours of its
active blocks; on 4 ranks the wanted blocks are dealt among the ranks, whoever owns them.

**The checks**, 62, by group (the test's output names each one):

| Group | Checks | What is checked |
|---|---|---|
| Init with an active set | 5 | without a set every block is active; with a set, the slots and the strips of an Init followed by an update to that set; 11 flags for 12 blocks refused, no grid; with no active block, no slot, and the scatter, the step and the gather accept no slot and write nothing |
| update, one rank | 12 | the set asked for and `from(s)`; blocks kept (their old slots), added (0) and dropped; the schedule of Init with that set; the same set again; refusals (19 requests for 20 blocks, a grid not initialised, the exchange of another rank or of another number of ranks), the grid untouched and `from(s) = s`; nothing asked, then from no block to some; an exchange that fails in the first or in the second allgather |
| remap | 6 | the kept slots bit for bit in their new places, a −0 too; a NaN in every node of the new slots; refusals (slot 5 of a field of 4, slot −1, a field not allocated), the field untouched; a remap to no slot |
| ghosts toward an inactive block | 7 | the lines of integers on each side of each axis (4); on reals with every line entering, the bits of the linear extrapolation; a speed of another shape refused by the fill, `w` untouched; the band edges of two of the step cases hold lines of both kinds |
| band, one rank | 8 | the ghosts of a scattered band after a fill without the speed and one with it, and the strips counted from the active pairs alone; every block active (the oracle's bits and the whole grid's), no block, one block, a checkerboard of blocks of 3, a ring of blocks of 8, scattered blocks of 5; the band following the circle |
| update, simulated ranks | 14 | on 2, 3 and 4 ranks: the union of the requests on every rank with the schedule of Init, `from(s)` the old slot on every rank, nothing asked anywhere; a refusal on one rank taken by both, the grids untouched; rank 0 with rank 1's grid; grids of 12 and 9 blocks on two ranks; a grid not initialised on one rank; ranks 0 and 2 of 3 refusing with different codes, rank 1 reporting rank 0's |
| band, simulated ranks | 10 | the ghosts on 3 ranks, with strips of active pairs only; on 2 to 4 ranks a scattered band, a checkerboard band on checkerboard owners (no strip), a ring, a rank without blocks, one active block, no active block, blocks of 3 with scattered owners and band; the band following the circle on 3 and 4 ranks |

## Results

Measured with gfortran 13.3 on aarch64, with the release flags (fused multiply-adds allowed) and with
`-ffp-contract=off`, and in the run of the suite made for these pages:

| Build | Threads | Result |
|---|---|---|
| release flags | 1 and 8 | in every case of the test the band gives the oracle's bits, and the oracle with every block active gives the bits of the step on the whole grid |
| `-ffp-contract=off` | 1 and 8 | the same |
| the run for these pages: gfortran 13.3, x86_64, `-O3 -march=native -flto` | 1 and 8 | 62 of 62 checks pass; the two outputs are identical |

## Strength of the test

The test was tried against deliberate changes of the band's code, each a small edit that a good test
should notice: 25 of them in `Morph_LS_Ghosts_Upwind`, and 9 in the ghost fill that the band shares with
the grid of blocks.

| Checks | Deliberate changes | Fail the test | By a failed check | By a crash | By the time limit |
|---|---|---|---|---|---|
| 62 | 72 | 72 | 69 | 2 | 1 |

- Each of the test's 62 checks but one fails under at least one of the 72 changes, and all 72 fail the
  test.
- The 2 crashes: an allocation not released before the next, and a field read before it is allocated.
- The time limit: a rank that does not take another rank's refusal leaves the others waiting.
- The other check is about the test's own fields: that the edges of two of its bands hold lines where
  the characteristics enter and lines where they leave. It fails, alone, when their speed is zero. It
  makes sure that the step cases exercise both kinds of ghosts.

## Assessment

The band gives the oracle's bits in every case: active sets of every kind, three block sizes, 1 to 4
ranks, and a band that follows a moving front with blocks added and dropped, with and without fused
multiply-adds, at 1 and 8 threads. With every block active it gives the bits of the whole grid. Every
deliberate change fails the test. The oracle calls the public kernels (`Morph_LS_Ghosts_Upwind`,
`Morph_LS_Rate`, `Morph_LS_RK3_Combine`): it checks the choice of the ghosts, the messages and the
bookkeeping of the band, while `Morph_LS_Ghosts_Upwind` itself is checked on lines of integers and the
other kernels by [`test_morph_ls`](level-set.md). The test shows that the band computes what it is
designed to compute. How close the band's front stays to the whole grid's is the subject of the
emulation study on the theory page, not of this test.
