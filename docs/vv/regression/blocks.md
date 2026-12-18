# Grid of Blocks

`test_morph_ls_blocks` verifies the level-set grid of blocks (`Morph_LS_Grid`: the grid, its scatter
and gather, the ghosts and the step on blocks) and the exchanges it uses: the serial exchange of
`Morph_Exchange` and the simulated ranks of `Morph_Exchange_Sim`. The unit program is
`test/unit/test_morph_ls_blocks.f90`. ctest runs it at 1 and 8 threads
(`unit_test_morph_ls_blocks_omp1`, `unit_test_morph_ls_blocks_omp8`) and compares the two outputs byte
for byte (`unit_test_morph_ls_blocks_threads_identical`), all three with the label `unit`. Its
simulated ranks are threads, so the 1-thread run asks ctest for 4 processors, and each run is stopped
after 300 s: the time limit catches a rank left waiting.

```bash
ctest --test-dir build -R 'unit_test_morph_ls_blocks_(omp|threads)'
```

The method is on [Grid of Blocks](../../theory/regression/blocks.md); how the regression is verified in
general is on [Surface Regression](index.md).

## Setup

**The reference** is the step on the whole grid, `Morph_LS_HJ_Step_Full`, which
[`test_morph_ls`](level-set.md) checks against the theory. Every comparison is bit for bit: the 64 bits
of each value.

**The fields.** On a grid of spacing $h = 1/32$, $\phi$ is the distance to a circle away from the
grid's centre, and $V$ rises from −1 to 1/2 across $x$, so that both Godunov branches occur. Each case
makes 4 steps of $\Delta t = 0.4\,h$. After one fill, the ghosts of every block must hold the values of
the whole grid at the same nodes (the whole grid's own ghosts extrapolated), and the corners the value
they were given before the fill, −7, which no field takes.

**The simulated ranks.** The test runs N ranks in one process with `morph_exchange_sim_t`: each rank is
a thread of an OpenMP parallel region of N threads. The blocks are split among the ranks as a run on N
processes would split them, and the values pass by copy through mailboxes the ranks share, so one
machine shows that the bits do not depend on the number of ranks. A collective is: each rank writes its
own mailbox, barrier, each reads all of them, barrier. Every refusal of the simulated exchange is taken
by all the ranks together, so that no rank is left waiting at a barrier: a team without one thread per
rank (`OMP_THREAD_LIMIT`, a call outside the region), a rank that is not its thread, counts or owners
that two ranks do not agree on. The library's own OpenMP loops, inside a rank's thread, are nested
regions, inactive by default. What MORPH runs between two exchanges then runs on N threads at once,
which the library allows: it writes no module variable and keeps no saved local. Built without OpenMP,
the test skips the simulated ranks and says so. The simulated exchange is described in full on
[Ranks and Threads](../../development/parallel.md).

**The checks**, 50, by group (the test's output names each one):

| Group | Checks | What is checked |
|---|---|---|
| serial exchange | 6 | rank 0 of 1; the swap and the allgather copy the counted values; the sum in block order ($10^{16}$, 1, $-10^{16}$, 1 gives 1, where other orders give 2 or 0); each refusal of the swap, the allgather and the ordered sum |
| Init refusals | 3 | blocks of 2 nodes, no block along an axis, owners not one per block (`MORPH_ERR_SHAPE`); $h = 0$ or NaN, a block on rank 1 of 1 or on rank −1 (`MORPH_ERR_INPUT`); an exchange without a world, rank 2 or −1 of 2, a world of 0 ranks (`MORPH_ERR_EXCHANGE`) |
| slots, scatter, gather, ghosts | 7 | 4 × 3 blocks of 3 on one rank: scatter then gather gives the grid back, and the ghosts after one fill are the whole grid's; on 2 ranks, a gather writes the nodes of its own blocks only, the slot of each block is its place on its rank and 0 on the other, and the strips one rank sends are those the other expects; arrays of other shapes refused, axis by axis |
| step, one rank | 7 | 1 × 1, 3 × 2 and 5 × 4 blocks of 8, 4 × 3 blocks of 3, 2 × 3 blocks of 5 and 1 × 1 block of 3: the whole grid's bits; $V = 0$ everywhere, a −0 among the speeds, leaves $\phi$ untouched, a −0 of $\phi$ too |
| step refusals | 3 | $\phi$ or $V$ of other shapes (each axis), $\Delta t < 0$, $\Delta t$ = NaN, a grid not made, an exchange that is not the grid's (with $V = 0$ too); $\phi$ untouched |
| simulated exchange | 13 | the swap, the allgather and the ordered sum on 1 to 4 ranks against the serial exchange, with partials whose sum in block order, 2.5, differs from their sums in the other orders tried; 3000 rounds of the three on 4 ranks, the counts changing every round; each refusal taken by every rank |
| step, simulated ranks | 8 | 5 × 4 blocks of 8 on 1 rank; on 2 ranks as a checkerboard, and in halves with $V = 0$ on rank 0's blocks; on 3 ranks dealt in turn, and with rank 1 without blocks; on 4 ranks one row each; 4 × 3 blocks of 3 scattered on 4 ranks: the whole grid's bits; $V = 0$ everywhere on 2 ranks |
| refusals across ranks | 3 | a refusal on one rank taken by both, $\phi$ untouched on both; each rank with the other's grid; on 3 ranks, two refusing: each its own code, the third the first refusing rank's |

## Results

Measured with gfortran 13.3 on aarch64, with the release flags (fused multiply-adds allowed) and with
`-ffp-contract=off`, and in the run of the suite made for these pages:

| Build or run | Threads | Result |
|---|---|---|
| release flags | 1 and 8 | in every case of the test, the step on blocks gives the bits of the step on the whole grid |
| `-ffp-contract=off` | 1 and 8 | the same |
| a run under `OMP_THREAD_LIMIT=2` | | the 9 checks that need 3 or 4 ranks fail, refused by the team check, and no rank is left waiting |
| the run for these pages: gfortran 13.3, x86_64, `-O3 -march=native -flto` | 1 and 8 | 50 of 50 checks pass; the two outputs are identical |

The cases cover blocks of 3, 5 and 8 nodes, 1 to 20 blocks, and 1 to 4 ranks, split as a checkerboard,
in halves, dealt in turn, with a rank that has no block, by rows, and scattered.

## Strength of the test

The test was tried against deliberate changes of the three new files, `Morph_LS_Grid.f90`,
`Morph_Exchange.f90` and `Morph_Exchange_Sim.f90`, each a small edit of the code that a good test should
notice:

| Checks | Deliberate changes | Fail the test | Cannot change any result |
|---|---|---|---|
| 50 | 120 | 119 | 1 |

- Each of the test's 50 checks fails under at least one of the 120 changes, and 119 of the 120 fail the
  test.
- Among them, the 6 changes that remove a barrier of the simulated exchange fail it in 20 runs out of
  20. A missing barrier is a race; the 3000 rounds of exchanges on 4 ranks, whose counts change from one
  round to the next, are there to show it.
- The other change cannot change any result: the zeroing of the step's work array, whose corners no
  stencil reads.

## Assessment

The step on blocks reproduces the step on the whole grid bit for bit in every case tried: blocks of 3
(the smallest allowed), 5 and 8 nodes, 1 to 20 blocks, 1 to 4 ranks in six kinds of split, one with a
rank that has no block, with and without fused multiply-adds, at 1 and 8 threads. With no tolerance,
a wrong ghost would have to leave every bit of every node unchanged to pass. The refusals leave $\phi$
untouched on every rank, and no rank is left waiting, even when the team lacks a thread for a rank.
The ranks are simulated: the test shows MORPH's side of the exchange and the rules every rank follows,
not an MPI implementation of `morph_exchange_t`, which is the caller's. With every block active no side
faces an inactive block; the band is verified on [Narrow Band](narrow-band.md).
