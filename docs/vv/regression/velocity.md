# Speed in the Band

The speed carried by the segments of the front and its extension to the nodes of the band
([theory](../../theory/regression/velocity.md)) are verified by the unit program
`test/unit/test_morph_ls_velocity.f90`, bit for bit. ctest runs it at 1 and 8 threads
(`unit_test_morph_ls_velocity_omp1`, `unit_test_morph_ls_velocity_omp8`) and compares the two outputs byte for byte
(`unit_test_morph_ls_velocity_threads_identical`), all with the label `unit`
([Testing](../../development/testing.md)):

```bash
ctest --test-dir build -R test_morph_ls_velocity
```

The simulated ranks are threads, so the 1-thread run asks ctest for 4 processors (the 8-thread run for 8), and each
run is stopped after 300 s if a rank is left waiting. Built without OpenMP, the program skips the simulated ranks
and says so.

## Setup

**Exact arithmetic.** A straight front along $x$ has its vertices at $x$ = 0, 0.25, 0.5, 1, 1.125 and 1.625, and each
segment the value of the line $3 + 2x$ at its centre. The vertices, the lengths and the values are dyadic,
so every operation is exact with or without fused multiply-adds, and the results are known: every slope is the
line's, 2; the speed at $t$ = 0, 1/4, 1/2, 3/4 and 1 of each segment is the line's value there; its mean along a
segment is the segment's value, $u_s(t) + u_s(1-t) = 2\bar u_s$; the two segments at an inner vertex give the same speed.

**The slopes and the vertex rule**, on fronts written by hand:

| Case | Expected |
|---|---|
| a front of one segment; two separate segments | slope 0 |
| four segments in a row with values 1, 1, 5, 5 and a break at the middle vertex | every slope 0; the speeds 1 and 5 at the break |
| the same without the break | slopes 0, 8, 8, 0 |
| a right-angled corner, $(0,0) \to (1,0) \to (1,1)$, speeds 1 and 3, a break at the corner | slopes 0; beyond the bisector 3, before it 1, on it the lower index's speed, 1, also when the nearest point comes from the other segment |
| the same corner with the outgoing segment listed first | the same sides; on the bisector the lower index, now the outgoing segment: 3 |
| the corner without the break | slopes 2: the speed 2 on either side and on the bisector (the speed continuous) |
| an open end; a vertex with two segments in and two out | the point kept |
| a segment index of 0 and of $n_s + 1$, at $t$ = 0 and 1 | the point kept; the speed a NaN |

**The extension.** A grid of 5 × 4 blocks of 8 nodes (40 × 32 nodes), $h = 1/32$, $\mathbf x_0 = (-1.25, -0.625)$,
blocks 1, 5 and 20 inactive: 17 active blocks, 1088 nodes. The reference is an oracle that calls the public kernels
at every node (`Morph_LS_Nearest_Brute`, `Morph_LS_Velocity_Vertex`, `Morph_LS_Velocity_At`); $V$ must have its
bits at every node, ties included. Three fronts:

| Front | Values | What it exercises |
|---|---|---|
| an ellipse of 37 segments, breaks at three vertices | $1 + 0.5 \sin 3\theta$, $\theta$ the ellipse's parameter at the middle of the segment | the vertex rule moves points |
| a square with its corners on nodes and a break at each | 1, 2, 3, 4 | nodes on the diagonals out of the corners lie on the bisectors: the lower index's speed there |
| an open polyline of 5 segments along the row of nodes $y = -1/8$ | 0.25, 1, 2.25, 4, 6.25 (not linear) | one speed in each column of nodes: the speed is constant along the normals |

**Refusals.** The 4 refusals of `Morph_LS_Velocity_Slopes` and the 11 of `Morph_LS_Velocity_Extend`, each with its
code and message, the results untouched; then the same arguments, unchanged, fill $V$. A rank with no active block has
nothing to do.

**Simulated ranks.** 2, 3 and 4 ranks (threads exchanging through `Morph_Exchange_Sim`), block $b$ on rank
$3b \bmod n$, and 3 ranks with one rank owning only inactive blocks: each rank's blocks must have the bits of one rank,
for the ellipse.

## Results

With gfortran 13.3 on aarch64, the release flags, `-ffp-contract=off` and the bounds checked, the 47 checks pass at 1
and 8 threads, with the same output; built without OpenMP, 39 pass and the simulated ranks are skipped. In the run made
for this documentation (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, OpenMP) the 47 checks pass at 1 and 8
threads, with the same output; the program prints:

| Front | Nodes against the oracle | Nodes moved by the vertex rule | Further check |
|---|---:|---:|---|
| the ellipse with breaks | 1088 | 129 | the rule moved points |
| the square with breaks | 1088 | 222 | the 12 nodes on the diagonals out of the corners have the lower index's speed |
| the open polyline | 1088 | 0 | every one of the 1088 nodes has the speed of the node of its column in the row $j = 9$ |

On 2, 3 and 4 simulated ranks, and on 3 with one rank without active blocks, each rank's blocks have the bits of one
rank (the check of the ellipse on one rank is repeated before each).

**Against a Python emulation.** Built with `-ffp-contract=off`, the Fortran code gives the emulation's bits in five
cases: a circle with three breaks and the zero level of two merging circles (520 segments) on a 240 × 240 grid of
blocks of 8 ($h = 1.2/239$) with inactive blocks; three open polylines with five breaks on the same grid; a square with
a break at each corner, on the nodes of a grid of spacing 1/32, with queries on the diagonals out of its corners (ties
of the vertex rule); a vertex with two segments in and two out. The comparison covers the slopes; at 1557 to 2580
queries per case (8966 in all: at random, at every vertex and midpoint, far away), the segment, the parameter and the
speed after the vertex rule; and $V$ at every node of the active blocks (163456 in all). The emulation is not part of
the repository; its results are recorded here.

## Strength of the test

A deliberate change of the code (a "mutant") shows whether the test can see it ([Surface Regression](index.md)).
Each of the 47 checks fails under at least one of 86 deliberate changes of `Morph_LS_Velocity`.

| | Count |
|---|---:|
| Checks | 47 |
| Deliberate changes | 86 |
| Caught by a failed check | 83 |
| Caught by a crash | 1 |
| Not caught | 2 |

Among those caught by a failed check, $s$ and $t$ shared by the threads of the loop over the nodes (a race) is caught
in 20 runs of 20 at 4 threads. The crash comes from the guard against a segment index outside the front, removed: a
read outside the front's arrays.

The 2 not caught change only the order of the operations, in the slope's denominator and in the speed's product,
which the test cannot see: a release build may fuse a multiply and an add, so the test compares the kernels with
themselves. Each passes the whole suite, and the cross-check against the emulation, built with
`-ffp-contract=off`, fails on both.

## Assessment

On a straight front with dyadic data the slopes and the speed are exact, so the formulas are pinned without a
tolerance. Breaks stop the slopes, and the vertex rule gives each side of a corner its own segment's speed, the lower
index on the bisector, whichever segment is listed first. At every node of the band $V$ is the oracle's, built from
the public kernels with the brute force, so the tree, the vertex rule and the sign of $V$ are checked together, and
the bits do not depend on the number of ranks. The limit: the order of the operations inside the kernels is pinned
only by the emulation, which is not part of the repository, because a release build may fuse a multiply and an add.
