# Front and Distance

The front of the level set, its zero level on the blocks, the nearest point on it and the signed distance from it
([theory](../../theory/regression/front.md)) are verified by the unit program
`test/unit/test_morph_ls_distance.f90`. Every comparison is bit for bit: the 64 bits of each value. ctest runs the
program at 1 and 8 threads (`unit_test_morph_ls_distance_omp1`, `unit_test_morph_ls_distance_omp8`) and compares
the two outputs byte for byte (`unit_test_morph_ls_distance_threads_identical`), all with the label `unit`
([Testing](../../development/testing.md)):

```bash
ctest --test-dir build -R test_morph_ls_distance
```

The simulated ranks are threads, so the 1-thread run asks ctest for 4 processors (the 8-thread run for 8), and each
run is stopped after 300 s if a rank is left waiting. Built without OpenMP, the program skips the simulated ranks
and says so.

## Setup

**The grid.** The spacing $h = 1/32$ and the first node $\mathbf x_0 = (-1.25, -0.625)$ are dyadic, so every node
coordinate is exact. The zero level is taken on blocks of 5 nodes (8 × 7 blocks, 40 × 35 nodes), of 3 nodes
(13 × 12 blocks, 39 × 36 nodes) and of 8 nodes (5 × 5 blocks, 40 × 40 nodes).

**The checks and their references.**

| Group | Cases | Reference |
|---|---|---|
| Kernels | the crossing of an edge at either end ($\phi = +0.0$ and $-0.0$ there) and inside; the nearest point before, inside and past a segment, and at either end; the sort of pairs | values that make every operation exact |
| Fronts given by hand | a rectangle; a vertex with two segments in and two out, whose unit normals sum to other bits in another order; an open chain whose ends join one segment in and two out, two in and one out: the lengths, tangents and pseudo-normals, the segments before and after, the break flags; each refusal | integer lengths (exact), the pseudo-normals summed in the test in segment order, the segments before and after written by hand |
| Fronts from end points | a segment of length zero, $-0.0$ and $+0.0$ at one point; no end points, one segment of length zero (empty fronts); each refusal | written by hand |
| The first node | kept; the origin when absent; NaN or infinite refused | the values given |
| Zero level, one rank | the fields below, on blocks of 3, 5 and 8 nodes, every block active or a ring of blocks along the circle | an oracle written in the test on the whole grid |
| Zero level, 2 to 4 simulated ranks | blocks split among the ranks in several ways, among them every 2 × 2 blocks on four ranks (cells at the corner of four blocks of four ranks cut by the zero level) and a rank without active blocks | the front of one rank |
| Nearest point | the zero levels of a circle, two circles, a saddle, a diamond of zero nodes and a front that leaves the grid; 300 segments at random that cross; random walks of 1, 2, 4, 5 and 199 segments (a leaf holds 4); two parallel lines with 400 queries halfway between them, a tie at each | the brute force against an oracle; the tree against the brute force |
| Sign | closed fronts: a circle on every block and on a ring of blocks of 8, two circles, a star of 5 points with sharp tips and reflex notches | the even-odd rule |
| Refusals, failing exchange | each refusal, taken by every rank; an exchange that fails at each of the contour's collectives | the status, the front empty |

**The oracle of the zero level** is written in the test on the whole grid. It scans every cell of the active blocks
in the order of the theory page, computes the crossings with the public kernel `Morph_LS_Edge_Cross`, keeps the
segments of length zero and makes a front with `Morph_LS_Front_From_Points`. The front of `Morph_LS_Contour` must
have its bits everywhere: vertices, segments, neighbours, break flags, lengths, tangents and pseudo-normals. Where the
zero level reaches the edge of the band, the oracle names the first cell, and the contour must refuse with that cell
in its message. The fields:

| Field | What it exercises |
|---|---|
| a circle; two circles | the plain cases, on every block and on a ring of blocks |
| saddles of the four kinds, at a point inside one cell | each row of the saddle table |
| two saddles whose centre value is 0 exactly | the centre $\le 0$ |
| a saddle whose centre is $> 0$ in the order $((a+b)+c)+d$ and 0 in the order $(a+c)+(b+d)$ | the fixed order of the sum |
| a row of zeros ($-0.0$ at two nodes); a diamond of 12 zero nodes ($-0.0$ at one) | crossings at nodes, segments of length zero |
| a zero node, $+0.0$ and $-0.0$, at cells of corners 0, 1, −3, 1 | $\phi = 0$ solid: two segments through the node |
| circles round the first and the last node | fronts that leave the grid |
| circles of radius $2.5h$ round the first and the last node | a front in the first or the last block alone |
| $\phi = 1$, $\phi = -1$ | empty fronts |
| a circle across the edge of a band (the left half of the blocks active); a line through a cell whose corner $c$ alone is in an inactive block | the edge of the band refused, the first cell named |
| lines between the last active node and the next, beyond the east or the north edge of the band | a zero level that is not seen, and not refused |

**The nearest point.** The oracle tries every segment through the public kernel and takes the least $d^2$ and the
first index at it; `Morph_LS_Nearest_Brute` must give its segment, parameter, point and $d^2$, and the tree
(`Morph_AABB_Nearest`) those of the brute force. The queries are 1500 points at random over the front's bounding box
widened (by $3h$ around the zero levels, by 0.2 around the others), every vertex, every midpoint and 40 points far
away. An empty front must give the segment 0, the query itself and $d^2$ = `huge`.

**The sign.** On closed fronts with $\phi > 0$ inside, the sign of the signed distance must be the even-odd rule's (a
ray from the query along $+x$ crosses the front an odd number of times inside) at every query farther than
$10^{-9}$ from the front: the computed nearest point is within $2.5\,\varepsilon \max\lvert x\rvert$ of the segment,
below $1.2\times10^{-15}$ here. The queries are 3000 at random over the bounding box widened by $10h$, every vertex,
every midpoint and 40 far away; both branches of the test (inside a segment, at a vertex) must be taken. At every query
the value must be $\pm\sqrt{d^2}$, and $+0.0$ on the front.

**The simulated ranks** are threads of one process that exchange through mailboxes (`Morph_Exchange_Sim`), so one
machine shows that the bits do not depend on the number of ranks ([Ranks and Threads](../../development/parallel.md)).
A refusal on one rank must be taken by all; with two refusing ranks, each keeps its own message and code, and the
others take the first one's.

## Results

With gfortran 13.3 on aarch64, the release flags and `-ffp-contract=off`, the 101 checks pass at 1 and 8 threads,
with the same output; built without OpenMP, 88 pass and the simulated ranks are skipped. In the run made for this
documentation (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, OpenMP) the 101 checks pass at 1 and 8 threads,
with the same output. The counts below are printed by the program in that run.

**The zero level on one rank**, the oracle's front:

| Case | Segments | Vertices |
|---|---:|---:|
| a circle on every block of 5, 3, 8 nodes | 84, 86, 96 | 84, 86, 96 |
| a circle on a ring of blocks of 5, 3, 8 nodes | 84, 86, 96 | 84, 86, 96 |
| two circles | 102 | 102 |
| a saddle of each of the four kinds; the two with the centre 0 exactly | 73 | 75 |
| the saddle whose centre is $> 0$ only in the order $((a+b)+c)+d$ | 6 | 6 |
| a row of zeros | 39 | 40 |
| a zero node at a cell of corners 0, 1, −3, 1 | 10 | 10 |
| a diamond of zero nodes | 12 | 12 |
| a front that leaves the grid at the bottom and the left; at the top and the right | 31 | 32 |
| the zero level in the first block alone; in the last block alone | 5 | 6 |
| $\phi > 0$ everywhere; $\phi < 0$ everywhere | 0 | 0 |
| a zero level just beyond the east, the north edge of the band (not seen, not refused) | 0 | 0 |

The edge of the band is refused at the oracle's first cell: cell (20, 6) of the whole grid for the circle across the
edge of a band of blocks of 5, (16, 8) for blocks of 8, and (15, 15) for the line through the cell whose corner $c$ is
in an inactive block.

**The zero level on simulated ranks**: every rank holds the front of one rank.

| Ranks | Case | Segments | Cells cut at the corner of four ranks |
|---:|---|---:|---:|
| 2 | every block of 5 | 84 | 0 |
| 4 | every 2 × 2 blocks of 5 on all four | 84 | 2 |
| 4 | every 2 × 2 blocks of 3 on all four | 86 | 10 |
| 3 | a ring of blocks of 8 | 96 | 0 |
| 3 | two circles | 102 | 0 |
| 4 | a row of zeros | 39 | 0 |
| 4 | a saddle | 73 | 0 |
| 3 | a ring, rank 2 without active blocks | 84 | 0 |
| 2 | $\phi > 0$ everywhere | 0 | 0 |

**The nearest point**: in every case the brute force gives the oracle's bits and the tree the brute force's.

| Front | Queries | Queries with a tie |
|---|---:|---:|
| the circle | 1708 | 284 |
| two circles | 1744 | 375 |
| a saddle | 1688 | 72 |
| a diamond of zero nodes | 1564 | 431 |
| a front that leaves the grid | 1603 | 101 |
| 300 segments at random that cross | 2440 | 0 |
| a walk of 1, 2, 4, 5 segments | 1543, 1545, 1549, 1551 | 0, 538, 838, 1034 |
| a walk of 199 segments | 1939 | 1704 |
| two parallel lines, 400 queries between them | 2198 | 526 |

**The sign**: no query judged gets the wrong sign, $\lvert\text{value}\rvert = \sqrt{d^2}$ at every query, and the
value is $+0.0$ at every query on the front.

| Front | Judged | Inside a segment | At a vertex | Within $10^{-9}$, not judged | On the front |
|---|---:|---:|---:|---:|---:|
| the circle | 3040 | 2071 | 969 | 168 | 153 |
| the circle on a ring of blocks of 8 | 3040 | 2187 | 853 | 192 | 176 |
| two circles | 3040 | 1807 | 1233 | 204 | 168 |
| a star of 5 points | 3040 | 2062 | 978 | 20 | 18 |

The contour makes 4 allgathers and 1 swap; an exchange that fails at each of them returns its status with the front
empty, and one call past the last gives the same front.

**Against a Python emulation.** An emulation of these routines in Python computes the same formulas in the same
order. Built with `-ffp-contract=off`, the Fortran code gives the emulation's bits in nine cases on blocks of 8, with
spacings that are not powers of 2 (two of them with an origin that differs per axis): a circle on every block; two
merging circles on a band of 58 of 225 blocks; saddles of the four kinds; a row of zeros and a diamond with zero nodes
($+0.0$ and $-0.0$); a front that leaves the grid. The comparison covers the vertices, segments, neighbours,
pseudo-normals, lengths and tangents and, at 1564 to 2068 queries per case (16018 in all: at random, at every vertex
and midpoint, far away), the nearest point by brute force and by the tree and the signed distance. A band whose edge
the front crosses is refused by both. The emulation is not part of the repository; its results are recorded here.

## Strength of the test

A deliberate change of the code (a "mutant") shows whether the test can see it ([Surface Regression](index.md)).
Each of the 101 checks fails under at least one of the 140 deliberate changes below.

| | Count |
|---|---:|
| Checks | 101 |
| Deliberate changes | 140: 117 of `Morph_LS_Distance`, 19 of `Morph_AABB`, 4 of the first node of `Morph_LS_Grid` |
| Caught by a failed check | 123 |
| Caught by a crash | 8 |
| Not caught | 9 |

The 9 that pass are in the tree, and each passes the whole suite:

- six change only which boxes are opened and in what order: no pruning, the farther child first, a leaf of one
  segment, the split always along $x$, the split unsorted, the box distance along $x$ only. They cannot change the
  result.
- three remove the margins of the pruning and of the boxes (each, and both). The margins guard against a multiply-add
  fused in one computation and not in the other: a rounding that the test's fronts do not produce with this compiler.

## Assessment

The zero level of $\phi$ on the blocks is the oracle's, bit for bit, on every kind of cell the contour tells apart
(the four saddles, centres decided by the order of the sum alone, zero nodes of either sign), on blocks of 3, 5 and 8
nodes and for every split of the blocks tried, cells at the corner of four ranks included; the edge of the band is
refused at the cell the oracle names. The tree gives the brute force's nearest point, ties included, on fronts from
one segment to 300 crossing ones, and the sign of the distance agrees with the even-odd rule on closed fronts with
sharp and reflex corners. The limits: the sign is judged only farther than $10^{-9}$ from the front; the margins of
the tree are not exercised by this compiler on these fronts; the zero level on a grid whose spacing is not a power of
2 is checked by the emulation alone, which is not part of the repository.
