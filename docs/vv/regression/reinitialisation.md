# Reinitialisation on Blocks

`test_morph_ls_reinit_blocks` verifies the reinitialisation and the measure $E$ of `Morph_LS_Reinit` on
the grid of blocks of `Morph_LS_Grid`, every block active or a band. The unit program is
`test/unit/test_morph_ls_reinit_blocks.f90`. ctest runs it at 1 and 8 threads
(`unit_test_morph_ls_reinit_blocks_omp1`, `unit_test_morph_ls_reinit_blocks_omp8`) and compares the two
outputs byte for byte (`unit_test_morph_ls_reinit_blocks_threads_identical`), all three with the label
`unit`. Like the grid of blocks, it asks ctest for 4 processors at 1 thread and is stopped after 300 s.

```bash
ctest --test-dir build -R 'unit_test_morph_ls_reinit_blocks_(omp|threads)'
```

The method is on [Reinitialisation](../../theory/regression/reinitialisation.md). The reinitialisation
on a whole grid, against the theory, is verified on [Level-Set Kernels](level-set.md).

## Setup

**The field.** $\phi$ is the distance to a circle away from the grid's centre times
$1.5 + 0.5\,x/l_x$, so that $\lvert\nabla\phi\rvert$ runs from about 1.2 to 1.8 and the
reinitialisation has work to do; its zero level crosses blocks. The spacing is $h = 1/32$, the band
width of $E$ is $2h$, and $\beta = 0.5$ for the correction.

**The references.** The test checks, bit for bit:

- every block active against `Morph_LS_Reinit_Full` on the whole grid: blocks of 3, 5 and 8 nodes;
  4 steps with the correction, 3 without, and 0;
- bands (one block alone, a checkerboard, a frame, scattered blocks, a ring) against an oracle written
  in the test on the whole grid, which gives each active block the ghosts the band reads (the whole
  grid's nodes beyond a side whose block is active, else the linear extrapolation of the block's own
  nodes) and calls the public kernels of `Morph_LS_Reinit`; the inactive blocks untouched;
- the reach, after 2 and 4 steps on a ring of blocks of 8 from the same $\phi$: every node farther
  than 4 `iters` (L1, in nodes) from all the inactive nodes has the bits of the whole grid, and there
  are such nodes; the test computes the L1 distance itself, by relaxation;
- the measure against the oracle's sum and the whole grid: on one block covering the grid, the bits of
  `Morph_LS_Eikonal_Error`; on blocks, the bits of the oracle's sum of `Morph_LS_Eikonal_Terms` in block
  order, and within $2\,(n+1)\,u\,E$ of the whole grid's ($u = 2^{-53}$, $n$ the nodes in the band);
  +0 with no node in the band, and with no active block;
- 2 to 4 simulated ranks (as in [Grid of Blocks](blocks.md)), blocks of 3, 5 and 8, one rank with no
  active block, against one rank: the same bits, and $E$ with the same bits on every rank;
- the trigger below, at and above its threshold;
- the refusals, $\phi$ untouched: a grid whose Init was refused (on one rank, and on one of two),
  shapes, `iters` < 0, $\beta < 0$ or NaN, a shape and `iters` both wrong (the shape reported), an
  exchange that is not the grid's, one rank's refusal taken by every rank (with two refusing, rank 0
  takes the first one's code), `iters`, $\beta$ or a threshold that differ between ranks;
- an exchange that fails at each of its collectives, and the number of collectives of each kind: each
  allgather, swap and ordered sum that the calls make is made to fail in turn, then one call past the
  last of each kind, which must succeed, so that the counts are those of the calls (also at 0 steps and
  without the correction).

**One node in the band.** One check has a single node in the band, at a corner of the grid, so that $E$
is that node's term alone. Across a linearly extrapolated ghost the central difference is the
one-sided one in exact arithmetic, and in the other checks the sums absorb the rounding by which the
two differ. With this field the two round differently along $x$ at that node, so a gradient that
ignored the edge would show.

**The checks**, 50, by group (the test's output names each one):

| Group | Checks | What is checked |
|---|---|---|
| the measure, one rank | 6 | one block covering a 23 × 23 grid; one node in the band at a corner; every block of 3, 5 and 8 nodes, against the oracle's sum and within $2(n+1)uE$ of the whole grid; +0 with no node in the band, then with no active block; the reinitialisation with no active block |
| every block active | 3 | blocks of 3, 5 and 8 nodes: 4 steps with the correction, 3 without, 0 |
| bands | 6 | one block of 5 alone, a checkerboard of blocks of 3, the frame of blocks of 5, scattered blocks of 5 with and without the correction, a ring of blocks of 8: the oracle's bits, and $E$'s |
| reach | 1 | the ring of blocks of 8 after 2 and 4 steps |
| trigger, one rank | 3 | $E$ below, equal to and above the threshold |
| refusals, one rank | 11 | shapes, `iters` = −1, $\beta$ = −0.5 or NaN, an exchange of another rank or of another number of ranks, a grid whose Init was refused |
| failing exchange | 7 | each collective of the reinitialisation, of the measure and of the trigger failing in turn; their counts |
| simulated ranks | 13 | every block or scattered blocks of 5 on 2 ranks; scattered blocks of 5 on 4 ranks; a checkerboard of blocks of 3 on 3 ranks; a ring of blocks of 8 on 4 ranks; rank 2 of 3 with no active block; the trigger on 2 ranks; refusals across ranks (`iters` = −1 on one rank; 3 and 4 steps; other $\beta$; other thresholds; two refusing ranks of 3; the Init of one rank refused) |

## Results

**A Python emulation** of these kernels ran on the cases of the narrow band
(240 × 240 nodes, blocks of 8 × 8 active within 18.5 $h$ of the front), with $\phi$ the exact distance
times a factor from 1 to 2, so that the reinitialisation has work to do:

| Case | Active blocks |
|---|---|
| an expanding circle after 39.9 $h$ | 304 of 900 |
| a shrinking circle after 39.9 $h$ | 180 |
| two merging circles after 36 $h$ | 364 |

With 4 and 6 iterations, on the band and on the whole grid from the same $\phi$:

- no node farther than 4 `iters` from the inactive nodes differed in its bits, and the farthest that
  differed was at L1 distance 8 and 12;
- none of the 676 to 1370 nodes with $\lvert\phi\rvert \le 2h$ differed;
- $E$ on the band had the bits of $E$ on every block.

Built with `-ffp-contract=off`, the Fortran code gives the emulation's bits in four cases (scattered
blocks of 5 with and without the correction, every block of 4, a checkerboard of blocks of 3), at 1 and
8 threads.

**The unit test**, measured with gfortran 13.3 on aarch64, and in the run of the suite made for these pages:

| Build | Threads | Result |
|---|---|---|
| release flags | 1 and 8 | 50 checks pass, with the same output |
| `-ffp-contract=off` | 1 and 8 | the same |
| without OpenMP | 1 | 37 checks pass, the simulated ranks skipped |
| the run for these pages: gfortran 13.3, x86_64, `-O3 -march=native -flto` | 1 and 8 | 50 of 50 checks pass; the two outputs are identical |

**The collectives counted** by the failing exchange, on one rank, a band of scattered blocks of 5:

| Call | Allgathers | Swaps | Ordered sums |
|---|---|---|---|
| `Morph_LS_Reinit_Grid`, 2 steps, $\beta = 0.5$ | 1 | 5 | 0 |
| `Morph_LS_Reinit_Grid`, 2 steps, $\beta = 0$ | 1 | 3 | 0 |
| `Morph_LS_Reinit_Grid`, 0 steps | 1 | 0 | 0 |
| `Morph_LS_Eikonal_Error_Grid` | 1 | 1 | 2 |
| `Morph_LS_Reinit_If_Needed_Grid`, $E$ above the threshold, 2 steps | 3 | 6 | 2 |

## Strength of the test

The test was tried against 128 deliberate changes of `Morph_LS_Reinit`, each a small edit of the code
that a good test should notice. Each of the 50 checks fails under at least one of them.

| Deliberate changes of `Morph_LS_Reinit` | 128 |
|---|---|
| caught by this test | 84: 77 by a failed check, 4 by a crash, 3 by the time limit |
| among them, not caught by `test_morph_ls` | 67 |
| caught by the two programs together | 124 |
| cannot change any result | 4 |

- **The time limit.** Ranks that do not compare their `iters`, or a rank that ignores the others'
  refusals, make different numbers of exchanges and wait for each other.
- **The two programs together.** This test catches 67 changes that `test_morph_ls` does not; the two
  together catch 124 of the 128.
- **The other 4 cannot change any result.** Each drops the setting of values that nothing reads: the
  ghosts of the measure and of $\phi^0$ on the whole grid, whose sides are all edges; the ghost corners
  of $\phi^0$ on blocks; the distance of the subcell fix on edge nodes, which are never cut. Each passes
  the whole suite.

## Assessment

On blocks the reinitialisation and the measure give the whole grid's bits with every block active, and
the oracle's bits on bands of every shape tried, for any split among 1 to 4 ranks and at 1 and 8
threads. The reach that bounds the number of iterations holds after 2 and 4 steps, and the emulation
shows the same on the bands of expanding, shrinking and merging circles, where no node near the front
changed its bits. $E$ has the same bits on every rank; on several blocks it differs from the whole
grid's in the last bits only, within the stated bound. The test catches 84 of the 128 deliberate changes alone; the others that
change a result are caught by `test_morph_ls`, so the two programs form one net. The ranks are
simulated, as for the [grid of blocks](blocks.md).
