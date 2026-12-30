# Speed in the Band

The speed carried by the segments of the front, the speed read from the sides of a wall and the extension to the
nodes of the band ([theory](../../theory/regression/velocity.md)) are verified by the unit program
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

**The limited slopes** (`limited`), on open fronts along $x$ written by hand, every number dyadic, so that every
result is known to the bit:

| Case | Expected |
|---|---|
| values linear along segments of unequal lengths, of either sign | the line's slope on every segment, the two last ones too |
| values 1, 1, 5, 5 and 5, 5, 1, 1 with no break | every slope 0, with the bits of 0: nothing is smeared across the jump (without the limit the two middle segments slope) |
| a maximum and a minimum, the larger difference before them or after | slope 0 there, and on the last segments beside them |
| values 0, 1, 8 and 0, 7, 8 on segments of 1, 2 and 1, and their mirror images | the middle segment slopes by 1, or by $-1$: its line ends on the value of the nearer neighbour and stays within the two |
| the last segment of a chain, at either end: the values of $x^2 + 8x + 8$ on three equal segments, and of $x^2 + 16x + 8$ on segments of 1, 1 and 5 | the slope of the parabola through the three values |
| a jump beside the last segment; a parabola that turns before the end | slope 0 |
| a slope that steepens toward the end | cut to twice the slope before it |
| a last segment whose line would pass the value 0 at its outer end | cut so that it ends on 0 |
| a last segment 16 times as long as the one before it | cut so that its inner end stops at the value of the segment before it; where the last segment's value is 0 the slope has the bits of 0, at either end |
| values of two signs | the last segment's inner end stops at 0 |
| a break vertex three segments from an end; two segments from it | the three keep their line; the two are flat, where without the limit they slope |
| `limited` given as false | the slopes without the limit |

**The extension.** A grid of 5 × 4 blocks of 8 nodes (40 × 32 nodes), $h = 1/32$, $\mathbf x_0 = (-1.25, -0.625)$,
blocks 1, 5 and 20 inactive: 17 active blocks, 1088 nodes. The reference is an oracle that calls the public kernels
at every node (`Morph_LS_Nearest_Brute`, `Morph_LS_Velocity_Vertex`, `Morph_LS_Velocity_At`); $V$ must have its
bits at every node, ties included. Three fronts:

| Front | Values | What it exercises |
|---|---|---|
| an ellipse of 37 segments, breaks at three vertices | $1 + 0.5 \sin 3\theta$, $\theta$ the ellipse's parameter at the middle of the segment | the vertex rule moves points |
| a square with its corners on nodes and a break at each | 1, 2, 3, 4 | nodes on the diagonals out of the corners lie on the bisectors: the lower index's speed there |
| an open polyline of 5 segments along the row of nodes $y = -1/8$ | 0.25, 1, 2.25, 4, 6.25 (not linear) | one speed in each column of nodes: the speed is constant along the normals |

**The bounds.** `Morph_LS_Velocity_At` with a lower bound alone, with an upper bound alone and with both: the speed
raised to the one, lowered to the other, untouched between them; a bound that is a NaN does not bind; a lower bound
above the upper one: the upper one wins; a segment index outside the front still gives a NaN. The extension of the
ellipse is made again with bounds, with the lower ones alone and with the upper ones alone, against the same oracle
given the bounds.

**The speed from a wall**, on fronts of separate segments placed by hand, every number dyadic, so that every
operation is exact and every result known to the bit:

| Case | Expected |
|---|---|
| a straight wall with unequal sides and a speed linear along it | at the foot of each segment's middle the line's value; the line's slope along the side, with the other sign against it, 0 across it, times the cosine at an angle; the bounds the values of the two sides beside it |
| a foot at a node of the wall; a middle beyond an end of the wall; the end sides | the first of the two sides, at its end, slope 0; the end side's value, slope 0; the end sides flat, their value all along |
| eleven chains at once | a jump between two sides: both flat, each its own value, the bounds across the jump; a maximum and a minimum: flat; end sides beside a larger value: flat; the limited slope in each of its three cases (the difference across the two neighbours, twice the difference from the side before, twice that to the side after), with either sign; with unequal sides the line raised to the least and lowered to the largest of the three values |
| a closed chain | its last node joined to its first: the first side's neighbour before is the last side, the last side's neighbour after is the first; a foot at a vertex takes the first of the two sides, at the wrap too |
| walls with less | a side of length zero is left out, the sides beside it neighbours; chains without a side are passed over; a closed chain of two nodes has two sides, each the other's neighbour; a chain of one side is flat; an empty front has nothing to do |
| a wall around the ellipse, with a jump | every value within its bounds, the bounds within the wall's values; the values, slopes and bounds printed as folded bits, which the comparison of the 1-thread and 8-thread outputs reads |

**Refusals.** The 4 refusals of `Morph_LS_Velocity_Slopes`, the 13 of `Morph_LS_Velocity_Extend` and the 16 of
`Morph_LS_Velocity_Wall`, each with its code and message, the results untouched; then the same arguments, unchanged,
fill the results. Among those of the speed from a wall: a front on a wall whose sides all have length zero, or that
has no chain, and a front with a vertex that is a NaN. A rank with no active block has nothing to do.

**Simulated ranks.** 2, 3 and 4 ranks (threads exchanging through `Morph_Exchange_Sim`), block $b$ on rank
$5b \bmod n$, and 3 ranks with one rank owning only inactive blocks: each rank's blocks must have the bits of one rank,
for the ellipse.

## Results

Measured with gfortran 13.3.0 on x86_64: with the bounds checked (`-O0 -fcheck=all`), with `-O2 -ffp-contract=off`
and with the release flags (`-O3 -march=native -flto`), each with OpenMP, the 119 checks pass at 1 and 8 threads
with the same output, and the three builds pass the same checks; built without OpenMP, 111 pass and the simulated
ranks are skipped. The program prints:

| Front | Nodes against the oracle | Nodes moved by the vertex rule | Further check |
|---|---:|---:|---|
| the ellipse with breaks | 1088 | 129 | the rule moved points |
| the square with breaks | 1088 | 222 | the 12 nodes on the diagonals out of the corners have the lower index's speed |
| the open polyline | 1088 | 0 | every one of the 1088 nodes has the speed of the node of its column in the row $j = 9$ |
| the ellipse, with bounds | 1088 | 129 | 843 of the 1088 nodes are held by a bound |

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

**The speed from a wall against the Python code of a measurement.** The rule was chosen by measuring candidate rules
in a Python emulation of the sub-steps (below). `Morph_LS_Velocity_Wall` is compared with the code of that
measurement on seven closed walls: a circle of 48 equal sides with a smooth speed; a circle of 61 unequal sides with
a speed that jumps; a five-pointed star of 90 unequal sides, with a smooth speed and with speeds drawn at random; an
ellipse, a circle and a star as three chains, with speeds of either sign drawn at random; an ellipse of 70 sides
whose lengths span a factor of more than 100, with whole-number speeds; a triangle. Around each wall the front is
segments of random place, direction and length, 42460 in all: the values agree within $2.2 \times 10^{-16}$ of the
largest value and the slopes within $6.1 \times 10^{-16}$ of the largest slope, and the two bounds are the same to
the bit; on 4 of the seven walls the bounds cut the line of some segments. The comparison is to the rounding, not to
the bit: the Python code works on whole arrays, in another order of operations. The 6540 segments whose middle is as
near to a second side as to the nearest (the two squared distances within $10^{-9}$ of each other, relative) are
left out, since there the two codes may take either side: the test above pins that choice. The Python code is not
part of the repository; its results are recorded here.

**How well the rule follows the wall**, in that emulation (it is not part of the repository, and these are its
numbers, not this program's). A round port of radius 0.3 whose speed varies along the wall as $1 + 0.3\,x$ burns for
a stroke of 0.5; its exact front stays a circle. The mean distance of the computed front from the exact one, divided
by that of the same chain given the exact speed at every point of the front, is 1.04, 1.29 and 2.25 with wall sides
of 1, 2 and 4 cells at the start; with the value of the nearest side alone and slopes taken along the front, the
rule this one replaces, 1.83, 3.69 and 8.76. For the largest distance the ratios are 1.09, 1.56 and 2.61. Each
number is the largest over the grids and grid positions run: $h$ = 0.02 and 0.01, and 0.005 for sides of 2 cells, at
two to four positions of the grid; a sample, not a bound. The sides stretch with the port (2 cells at the start
become 5.4 at the end), and what is left is the wall's own error: a side carries the speed at the middle of its
chord.

## Strength of the test

A deliberate change of the code (a "mutant") shows whether the test can see it ([Surface Regression](index.md)).
Each of the 119 checks fails under at least one of 241 deliberate changes of `Morph_LS_Velocity`: 86 of the slopes,
the vertex rule, the speed at a point and the extension, 46 of the limited slopes, and 109 of the speed from a wall
and of the bounds.

| | Slopes, vertex rule, extension | Limited slopes | Speed from a wall, bounds |
|---|---:|---:|---:|
| Deliberate changes | 86 | 46 | 109 |
| Caught by a failed check | 83 | 46 | 100 |
| Caught by a crash | 1 | 0 | 2 |
| A race, run 20 times | | | 6 |
| Not caught | 2 | 0 | 1 |

**The slopes, the vertex rule, the extension.** Among those caught by a failed check, $s$ and $t$ shared by the
threads of the loop over the nodes (a race) is caught in 20 runs of 20 at 4 threads. The crash comes from the guard
against a segment index outside the front, removed: a read outside the front's arrays. The 2 not caught change only
the order of the operations, in the slope's denominator and in the speed's product, which the test cannot see: a
release build may fuse a multiply and an add, so the test compares the kernels with themselves. The cross-check
against the emulation, built with `-ffp-contract=off`, fails on both.

**The limited slopes.** The 46 changes are of the flag (ignored, always on, never on), of the cut with two
neighbours (the test of the two signs, the factor 2, the least of the two differences, the length, the sign of the
cut slope and the bits of a slope 0), of the breaks beside an end and of the third value there, of the parabola (its
two arcs, its weight, its sign), and of the three cuts of an end segment with the sign and the bits of what they
leave: each fails a check.

**The speed from a wall, the bounds.** The 2 crashes: the return after the refusal of a wall whose arrays do not
agree, removed (the arrays refused are then read); and the side that closes a closed chain not made (the arrays of
the sides are then read where nothing was written). The 6 races share a variable among the threads of the search of
the nearest side: in 15 rounds of 20 runs at 8 threads (rounds 1 to 13 on another x86_64 machine, rounds 14 and 15
on an Intel Xeon Gold 6230) each is caught in 3 to 20 runs of a round: the nearest side's index (20, 20, 20, 20, 20,
20, 20, 20, 20, 20, 20, 20, 20, 20, 20), the squared distance (18, 15, 15, 18, 17, 20, 17, 17, 16, 14, 17, 18, 15,
14, 7), the least distance (20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20), the middle's $x$ (20, 20,
20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20), the foot's parameter (19, 18, 15, 18, 14, 18, 17, 17, 13, 16,
15, 16, 17, 7, 3), the nearest side's parameter (20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20); in 112
of those runs no check fails and only the bits that the program prints folded differ, which the comparison of its
outputs at 1 and 8 threads reads. The change not caught removes the guard that keeps a closed chain without a side
from being joined to itself: it writes outside an array and changes nothing else, so it passes at these flags; a
build with the bounds checked stops there, as it stops the two that crash.

The cross-check with the code of the measurement, run on every change of the second list, catches 55 of the 103 that
share nothing among threads. The others are of what its seven closed walls and its calls do not reach, among them
the bounds at a point and in the extension, the refusals, open chains, sides of length zero, a foot at the end of a
side and the choice between two sides equally near.

## Assessment

On a straight front with dyadic data the slopes and the speed are exact, so the formulas are pinned without a
tolerance. Breaks stop the slopes, and the vertex rule gives each side of a corner its own segment's speed, the
lower index on the bisector, whichever segment is listed first. The limited slopes are pinned to the bit on dyadic
values, with two neighbours and at either end of a chain, in each of their cuts. At every node of the band $V$ is
the oracle's, built from the public kernels with the brute force, so the tree, the vertex rule, the bounds and the
sign of $V$ are checked together, and the bits do not depend on the number of ranks. The speed from a wall is pinned
to the bit on walls written by hand: the three limits of the slope, the flat sides, the bounds, the wrap of a closed
chain and the walls with less than a side; and to the rounding against the code of the measurement that chose the
rule. The limits: the order of the operations inside the kernels is pinned only by the emulations, which are not
part of the repository, because a release build may fuse a multiply and an add; how well the rule follows a wall is
measured in the Python emulation alone, on closed walls, and at wall sides of 4 cells on its round port no rule
measured stays within one and a half times the error of the exact speed; in the speed from a wall the end sides of
an open chain are flat, so the speed is of first order there (at a mirror plane that is what the mirrored wall would
give: a side and its image carry the same value); and the search reads every side of the wall for every segment of
the front.
