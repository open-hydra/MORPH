# Fill of New Blocks

The fill of the blocks that the band activates ([theory](../../theory/regression/fill.md)): the bicubic, the cell of
a point, the distance from the bicubic's zero level and its fallbacks, the gather and the fill of the blocks. The unit
program is `test/unit/test_morph_ls_fill.f90`. ctest runs it at 1 and 8 threads (`unit_test_morph_ls_fill_omp1`,
`unit_test_morph_ls_fill_omp8`) and compares the two outputs byte for byte
(`unit_test_morph_ls_fill_threads_identical`), all with the label `unit` ([Testing](../../development/testing.md)):

```bash
ctest --test-dir build -R test_morph_ls_fill
```

The simulated ranks are threads, so the 1-thread run asks ctest for 4 processors (the 8-thread run for 8), and each
run is stopped after 300 s if a rank is left waiting. Built without OpenMP, the program skips the simulated ranks
and says so.

## Setup

**The kernel.** `Morph_LS_Bicubic` on the 9 monomials $x^p y^q$ ($p, q \le 2$) and on a sum of them with dyadic
coefficients, at the places $s$ = 0, 1/4, 1/2, 3/4, 1, −1, 3/2 and 2 along each axis: inside the cell and up to 2
cells beyond it. Every operation is exact, so the value and the two derivatives must be the polynomial's, bit for bit.

**The cell of a point.** `Morph_LS_Fill_Eval` on a grid of 12 × 8 nodes (blocks of 4, $h = 1/8$,
$\mathbf x_0 = (-0.75, 0.375)$: $x_0$ differs from $y_0$), every node gathered, the values a cubic of the node
indices. The bicubic does not reproduce a cubic, so the cell chosen counts: at a point inside, on a grid line, at the
low and the high edge of each axis alone, at a corner and beyond the grid, the result must have the bits of
`Morph_LS_Bicubic` on the 4 × 4 nodes of the cell chosen in the test. The fallbacks: a point $2\times10^9$ cells away
along $x$ or $y$, or a NaN (*far*); a node not gathered, a block not gathered, a gather not made (*missing*); each with
the value and the gradient zero.

**The distance**, on a square grid of 128 × 128 nodes, $h = 1/64$, every block active; the emulation measured the
same cases.

| Case | Nodes | Reference |
|---|---|---|
| the zero levels $x = a$ and $y = b$ | those with $\phi < -2h$ | the exact distance, bit for bit: the nearest point of every node is a vertex on a grid line |
| the zero level at 45 degrees | those with $\phi < -2h$ | the exact distance, within $4\varepsilon$ |
| a circle | those $18.5h$ to $32.5h$ from it, on the solid side | the exact distance, within $7.45\times10^{-5}\,h$, where the bicubic's level lies; no fallback |
| starts far from the foot | 36 starts | the exact distance, within $16\,\varepsilon R$; no fallback |

A start from the node's nearest point on the front is never far from the foot (the node's nearest point on the
bicubic's level), so the last case makes Newton and the secant work from far:
$\phi = (x - c_x)^2 + (y - c_y)^2 - R^2$ is gathered whole, which the bicubic reproduces, so that its zero level is the
circle and its gradient there $2R$ long, not 1 as a distance's. The nodes lie inside and outside the circle, and the
starts on the circle and $0.3R$ beyond it, 0.4 to 0.6 radians off the foot on either side.

**The fallbacks**, each with its cause and the value $\text{sd}$: a start on a saddle (a zero gradient, *flat*); a node
of the start's cell removed from the gather (*missing*); a node missing on the secant's path only (*missing*); a start
$2^{-40}$ cells from the minimum of a parabola without zero, whose first Newton step goes $5.5\times10^{11}$ cells away
(*far*). **The sign**: $+$ where $\text{sd} > 0$, $-$ where $\text{sd}$ is $+0.0$ or $-0.0$.

**The gather and the fill**, on a grid of 80 × 72 nodes in blocks of 8, $h = 1/32$, $\mathbf x_0 = (-1.25, -0.625)$
(every node coordinate exact, $x_0 \ne y_0$). Five fields: a circle inside the grid; circles across its low-$x$, high-$y$
and high-$x$ edges; a zero level on a row of nodes ($\phi = 0$ there, the solid side). The band before the update is
the blocks with a node within $10h$ of the zero level; after it, also those with a node of the solid side within
$26h$. For each field:

| Check | Reference |
|---|---|
| the gather | an oracle on the whole grid (the cut cells, the radius 3), node by node |
| Gather, Update, Remap and Fill_Blocks | an oracle that calls the public kernels at each node of the new blocks (`Morph_LS_Nearest_Brute`, `Morph_LS_Signed_Value`, `Morph_LS_Fill_Value` with the oracle's gather): the same bits, the other slots untouched, no fallback |
| the gather emptied | every node falls back to $\text{sd}$ and is counted |
| the block with the most gathered nodes removed from the gather | the oracle's values and count, every fallback at $\text{sd}$ |

Two more gathers against the oracle: a zero level along the edge of an inactive block (between two rows of nodes, then
two columns): no cell with a corner in it is cut; and a circle of radius $0.75h$ round the first node of a block, so
that the cell at the corner of four blocks is cut by that node alone, across the corner: the node that only that cell
reaches is gathered.

**Refusals and exchanges.** Each refusal of `Morph_LS_Fill_Gather` and of `Morph_LS_Fill_Blocks`, with an input that
no later refusal rejects: the gather empty, $\phi$ untouched, the count 0. An exchange that fails at each call of the
gather (6 allgathers and 1 swap: the status, the gather empty) and of the fill (2 allgathers: the status, the count 0,
$\phi$ untouched before the work); one call past the last of each kind gives the same results.

**Simulated ranks** (threads exchanging through `Morph_Exchange_Sim`): 2 to 4 ranks, with cut cells at the corner of
four blocks of four ranks, one of them cut by a node of another rank alone; a rank with no active block; the gather
emptied on 3 ranks (the fallbacks of all the ranks counted on each). Every rank must hold the gather of one rank, its
filled blocks the bits of one rank, and the same count. A refusal on one rank is taken by all.

## Results

With gfortran 13.3 on aarch64, the release flags, `-ffp-contract=off` and the bounds checked, the 62 checks pass at 1
and 8 threads, with the same output; built without OpenMP, 53 pass and the simulated ranks are skipped. In the run made
for this documentation (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, OpenMP) the 62 checks pass at 1 and 8
threads, with the same output; the program prints:

| Case | Nodes | Result |
|---|---:|---|
| the zero level $x = a$ | 7168 | the exact distance, bit for bit |
| the zero level $y = b$ | 8576 | the exact distance, bit for bit |
| the zero level at 45 degrees | 7750 | within $4\varepsilon$ (the emulation: $1.00\,\varepsilon$, the rounding of the projected point and of the distance) |
| the circle, $18.5h$ to $32.5h$ | 3944 | largest error $7.4402\times10^{-5}\,h$, as in the emulation; no fallback |
| starts far from the foot | 36 starts | largest error $2.50\,\varepsilon R$; no fallback |

| Field | Nodes gathered | Nodes filled | Fallbacks with the block removed |
|---|---:|---:|---:|
| a circle inside the grid | 724 | 2944 | 560 |
| a circle across the low-$x$ edge | 453 | 1536 | 526 |
| a circle across the high-$y$ edge | 421 | 1728 | 603 |
| a circle across the high-$x$ edge | 453 | 1536 | 526 |
| a row of zeros | 640 | 1280 | 144 |

In each case the gather is the oracle's node by node, the new blocks have the oracle's bits with no fallback, and
with the gather emptied every node falls back to $\text{sd}$ and is counted. On the simulated ranks every rank holds the
gather of one rank and the filled blocks have the bits and the count of one rank, the 4-rank case of the cell cut
across the corner of four blocks included (some nodes fall back there).

**Against a Python emulation.** Built with `-ffp-contract=off`, the Fortran code gives the emulation's bits in 13
cases on a 240 × 240 grid of blocks of 8 ($h = 1.2/239$), the band before the update the blocks with a node within
$16h$ of the zero level, after it also those with a node of the solid within $34h$:

- a growing circle, two merging circles and a shrinking disk, each after 1 to 180 steps of the level-set equation
  (10 cases);
- a circle across the two low edges of the grid and one across the two high edges (87 to 111 nodes per edge whose
  start lies in a limited cell);
- a case with two blocks crossed by the zero level taken out of the gather (535 fallbacks, as in the emulation).

The comparison covers the zero level, the gather node by node (43705 nodes around 5480 cut cells in all) and the
values of the 1388 new blocks (88832 nodes), with the count of fallbacks. The emulation is not part of the
repository; its results are recorded here.

## Strength of the test

A deliberate change of the code (a "mutant") shows whether the test can see it ([Surface Regression](index.md)).
Each of the 62 checks fails under at least one of 209 deliberate changes of `Morph_LS_Fill`.

| | Count |
|---|---:|
| Checks | 62 |
| Deliberate changes | 209 |
| Caught by a failed check | 197 |
| Caught by a crash | 6 |
| Not caught | 6 |

Among those caught by a failed check are three that change the OpenMP clauses of the loop over the nodes: the count
not reduced, the cause shared, the distance and the value shared; each is caught in 20 runs of 20 at 4 threads. The 6
crashes are reads or writes outside an array: the first nodes of the blocks not collected, the table of places not
cleared or its places not counted, the list of cut cells not grown, a mark not limited to the grid along $y$ or to the
rank's active blocks.

The 6 not caught stay within the test's tolerances: three change only the order of the operations (in a weight, in a
term of the bicubic, in the secant's step), one multiplies by the reciprocal where the unit tangent divides, one
stops the secant a step early, and one keeps the older point where the secant's last two residuals are equal. The
test cannot pin those bits: a release build may fuse a multiply and an add, so the test compares the kernels with
themselves, or with a tolerance. Each passes the whole suite, and the cross-check against the emulation, built with
`-ffp-contract=off`, fails on each.

## Assessment

The bicubic is exact on the polynomials it must reproduce, the cell of a point is the one the theory names at every
edge and corner, and the fill reaches the exact distance where it is known: bit for bit for straight levels along the
axes, within $4\varepsilon$ at 45 degrees, within $16\,\varepsilon R$ from starts far from the foot. On a circle the
error, $7.4402\times10^{-5}\,h$, is where the bicubic's level lies, not the iterations'. The gather, the fill and the
count of fallbacks are the oracles' on every rank and for every split tried, and every cause of a fallback is seen.
The limit: the last bits of the iterations (the order of the operations, the number of secant steps) are pinned only
by the emulation, which is not part of the repository, because a release build may fuse a multiply and an add.
