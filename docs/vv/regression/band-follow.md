# Band That Follows the Front

The band's update after a step ([theory](../../theory/regression/band-follow.md)): the decision of each block with its
two thresholds and its bounds, and the update itself, from the zero level to the fill of the new blocks. The unit
program is `test/unit/test_morph_ls_band_follow.f90`. ctest runs it at 1 and 8 threads
(`unit_test_morph_ls_band_follow_omp1`, `unit_test_morph_ls_band_follow_omp8`) and compares the two outputs byte for
byte (`unit_test_morph_ls_band_follow_threads_identical`), all with the label `unit`
([Testing](../../development/testing.md)):

```bash
ctest --test-dir build -R test_morph_ls_band_follow
```

The simulated ranks are threads, so the 1-thread run asks ctest for 4 processors (the 8-thread run for 8), and each
run is stopped after 300 s if a rank is left waiting. Built without OpenMP, the program skips the simulated ranks
and says so.

## Setup

**The grid.** 80 × 72 nodes in blocks of 8 × 8 (10 × 9 blocks), $h = 1/32$, $\mathbf x_0 = (-1.25, -0.625)$: the two
coordinates of the first node differ, and every node coordinate is exact.

**The decision of a block.** `Morph_LS_Band_Block` against the brute force, the least distance of the block's 64 nodes
by `Morph_LS_Nearest_Brute`, block by block, on the front of the whole grid:

- the fronts: a circle inside the grid; circles across the low-$x$ edge, across the low corner and across the high
  corner (the corner block wanted at $6.5h$); a zero level at 45 degrees, where the bound below is tight at the node
  across the diagonal;
- the thresholds: 0, $1.5h$, $4h$, $6.5h$, $12.5h$ and $24.5h$; and, for each block, its own least distance (wanted,
  every node measured) and the number just below it (not wanted, every node measured);
- the bounds: a block whose least distance lies beyond $\text{thr} + 2r$ must be settled by the bound below, one
  within $\text{thr} - 2r$ by the bound above ($r$ the half diagonal), and both bounds must be met in each case;
- an empty front: no block wanted, none measured.

**The update against an oracle.** The oracle is made of the public kernels: `Morph_LS_Contour`, `Morph_AABB_Build`,
the brute force with `m_off` for an active block and `m_on` for the others, `Morph_LS_Fill_Gather`,
`Morph_LS_Grid_Update`, `Morph_LS_Grid_Remap` and `Morph_LS_Fill_Blocks`. `Morph_LS_Band_Follow` must give its set,
`from`, count and bits, with no NaN left:

| Case | Band before | Thresholds | Also checked |
|---|---|---|---|
| the four circles | the blocks within $3.5h$ of the front, and every third block beyond `m_off` | `m_on` $6.5h$, `m_off` $14.5h$ | blocks switched on and off; a second call with nothing to change: the same set, $\phi$ untouched, `from` the identity |
| a zero level along the row of nodes $j = 37$ | as in the table below | `m_on` $12h$, `m_off` $20h$ | the set written by hand; the new blocks hold the exact distance |
| a growing circle, $V = -1$, $\Delta t = 0.3h$ | every block active, then one update with `m_off` = `m_on` = $6.5h$ | `m_on` $6.5h$, `m_off` $14.5h$ | 60 steps of `Morph_LS_HJ_Step`, each followed by the update, against the oracle at every step |

The zero level along a row of nodes puts the rows of blocks at exact distances from it and takes the four cases of
the two thresholds, with the ties at both:

| Row of blocks | Least distance | Before | After |
|---:|---:|---|---|
| 0 | $29h$ | inactive | left off |
| 1 | $21h$ | active | switched off |
| 2 | $13h$ | active at even columns | kept at even columns; left off at odd ones |
| 3 | $5h$ | inactive | switched on |
| 4 | 0 | active | kept |
| 5 | $4h$ | active | kept |
| 6 | $12h$ (`m_on`) | inactive | switched on |
| 7 | $20h$ (`m_off`) | active at even columns | kept at even columns; left off at odd ones |
| 8 | $28h$ | active | switched off |

**Refusals and exchanges.** Each refusal with an input that no later refusal rejects, and its message: a grid whose
initialisation was refused; $\phi$ not allocated; a $\phi$ of one slot too many, or one node too many along $y$ or $x$;
an exchange of another number of ranks or another rank; `m_on` 0, $-h$, NaN or infinite; `m_off` one number below
`m_on`, NaN or infinite; then a NaN in $\phi$ (refused by the contour), no zero level (the front empty), the zero level
at the edge of the band (the contour), and a grid of 3 × 3 nodes with a zero level (the gather). Each leaves the grid
and $\phi$ untouched, `from` the identity (no slot for a grid not initialised) and the count 0. An exchange fails at
each of its calls in turn, on the case of the row of nodes: before the new set everything must be untouched; in the
fill, the new set and `from` must be there and the new blocks hold a NaN (the fill's first call) or be filled with the
count 0 (its second); one call past the last of each kind gives the same result.

**Simulated ranks** (threads exchanging through `Morph_Exchange_Sim`): 2 to 4 ranks on the circles, among them every
2 × 2 blocks on four ranks and a rank without active blocks, and the growing circle on 2 and 4 ranks: each rank's
blocks must have the bits of one rank, with the same set and count (at every step of the growing circle), and the new
blocks of all the ranks must be those of one. A refusal on one rank is taken by all, and grids of different sizes on
two ranks are refused.

## Results

With gfortran 13.3 on aarch64, the release flags, `-ffp-contract=off` and the bounds checked, the 38 checks pass at 1
and 8 threads, with the same output, apart from the build's run-time notices of array temporaries in the step, whose
number varies; built without OpenMP, 28 pass and the simulated ranks are skipped. In the run made for this
documentation (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, OpenMP) the 38 checks pass at 1 and 8 threads,
with the same output; the program prints the counts below.

**The decisions**: on each front, every one of the 720 decisions (90 blocks at 8 thresholds) is the brute force's.

| Front | Beyond $\text{thr} + 2r$ (the bound below must settle them) | Within $\text{thr} - 2r$ (the bound above must) | Measured node by node |
|---|---:|---:|---:|
| a circle inside the grid | 215 | 60 | 309 |
| a circle across the low-$x$ edge | 341 | 39 | 255 |
| a circle across the low corner | 439 | 16 | 217 |
| a circle across the high corner | 444 | 17 | 214 |
| a zero level at 45 degrees | 196 | 80 | 313 |

The three columns do not overlap; the other decisions of each front were settled by a bound where the test does not
require it. On the test's grids, checked block by block against every node, the bounds change no decision.

**The update** gives the oracle's set, `from`, count and bits, with no NaN:

| Case | Blocks switched on | Blocks switched off |
|---|---:|---:|
| a circle inside the grid | 8 | 15 |
| a circle across the low-$x$ edge | 3 | 21 |
| a circle across the low corner | 4 | 27 |
| a circle across the high corner | 4 | 25 |
| the growing circle: a band of 17 blocks at the start, then 60 steps | 50 | 2 |

On the row of nodes the set is the one written by hand, the oracle's, and the new blocks hold the exact distance. A
call makes 15 allgathers and 2 swaps; the refusals, the failing exchanges and the simulated ranks behave as set out
above.

**Against a Python emulation** of the band in a loop of steps, the Fortran code built with `-ffp-contract=off` gives
the emulation's bits at every step, on a 240 × 240 grid of blocks of 8 ($h = 1.2/239$), $\Delta t = 0.3h$, $V = -1$,
the thresholds $24.5h$ to switch on and $32.5h$ to switch off, the band at the start every block within $24.5h$ of the
zero level: a growing circle and a shrinking disk over 133 steps ($39.9h$), two merging circles over 180 ($54h$). The
emulation steps as the step on blocks does, bit for bit, takes the zero level, decides by the rule of the theory page
and fills as the fill's emulation does. After the start, 172 to 560 of the 900 blocks were active, 912 were switched
on and 476 off, and no node fell back. The comparison covers, after each step and each update, the active blocks and
two sums of the bits of $\phi$ over them, the count of fallbacks and the blocks switched on and off, and every 20 steps
$\phi$ on the whole grid. In this cross-check too the bounds changed no decision. The emulation is not part of the
repository; its results are recorded here.

## Strength of the test

A deliberate change of the code (a "mutant") shows whether the test can see it ([Surface Regression](index.md)).
Each of the 38 checks fails under at least one of 72 deliberate changes of `Morph_LS_Band`.

| | Count |
|---|---:|
| Checks | 38 |
| Deliberate changes | 72 |
| Caught by a failed check | 68 |
| Caught by a crash | 1 |
| Not caught | 3 |

Among those caught by a failed check, the threshold shared by the threads of the loop over the blocks (a race) is
caught in 20 runs of 20 at 4 threads. The crash: $\phi$'s allocation not checked, so that its shape is then read.

The 3 not caught change no result, and each passes the whole suite and the cross-check against the emulation:

- the sign of the slack of the bound above: by the geometry of the box, that bound lies at least
  $(n - 2)\,h/\sqrt 2$ above the least distance of the nodes, $n$ nodes along a side: $4.2h$ for blocks of 8, so no
  decision can move;
- every rank deciding every block rather than its own: the front is the same on every rank, and so is the union of the
  requests;
- the return after a refused zero level removed: a refused zero level leaves the front empty, and the refusal of an
  empty front keeps the first failure's status.

## Assessment

Every decision of a block is the brute force's at thresholds that fall on, just below and far from each block's own
least distance, so the bounds never decide wrongly, and they do settle the blocks they must, the tight case at 45
degrees included. The update gives the oracle's set, slots, count and bits in each case and over 60 steps of a
growing circle, the four cases of the two thresholds with their ties, the same results on 2 to 4 ranks, and the
refusals before the new set with everything untouched. The emulation carries the loop further, to 180 steps on a
grid of 900 blocks. The limit: the three changes that pass are each shown, by the argument above, unable to change a
result, so the test cannot see them; and the emulation is not part of the repository.
