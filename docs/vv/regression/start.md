# Regression Start

The unit program `test_morph_regression_init`
([`test/unit/test_morph_regression_init.f90`](https://github.com/open-hydra/MORPH/blob/main/test/unit/test_morph_regression_init.f90))
verifies the regression's start on a given wall and the wall built from a mesh one cell thick
([Regression Start](../../theory/regression/start.md)). ctest runs it at 1 and at 8 threads
(`unit_test_morph_regression_init_omp1`, `unit_test_morph_regression_init_omp8`, each stopped after 300 s) and
compares the two outputs byte for byte (`unit_test_morph_regression_init_threads_identical`), all three with the
label `unit`:

```bash
ctest --test-dir build -R test_morph_regression_init
```

!!! note "How a failure shows"
    Unlike the other unit programs, this one does not stop with an error status on a failed check: it prints
    `FAIL` for each failed check and `FAIL: <n> checks` at the end, and ctest fails the test on the word `FAIL` in
    its output (`FAIL_REGULAR_EXPRESSION` in `test/CMakeLists.txt`).

## Setup

The start runs on a grid of 64 $\times$ 48 nodes, 8 $\times$ 6 blocks of 8 $\times$ 8, spacing $h = 1/32$, first
node $(-1, -1/2)$, on one rank except in the simulated ranks (OpenMP threads, block $b$ on rank $3b \bmod n$). The
expected values are written from the geometry, not from the kernels.

| Case | What it is |
|---|---|
| the grain | a grain in $(x, r)$, dyadic: the wall from $(1/2, 3/4)$ down to $(1/2, 1/4)$, along $r = 1/4$ to $(-1/2, 1/4)$ and up to $(-1/2, 3/4)$, nodes 1/16 apart, the fluid on the left; the casing $r = 3/4$, the propellant below it; $M = 4$ (and 12), `m_off` $= 6h$; `material_at` gives 2 for $x \ge 0$ and 1 for $x < 0$ |
| the notch | on the plane $y = 0$, the propellant above it: the wall from $(3/8, 0)$ up to $(0, 1/2)$ and down to $(-3/8, 0)$, the gas inside, 5 segments a flank; at both ends the propellant's wedge between the flank and the plane is 126.87 degrees (the flanks' unit tangents are $(\mp 3/5, \pm 4/5)$); $M = 16$ here and in the cases below |
| the flush face | a burning face on the plane itself, from $(1/4, 0)$ to $(-1/4, 0)$: a wedge of 180 degrees at both ends |
| the corner of two planes | the planes $y = 0$ and $x = 0$, the propellant in $x > 0$, $y > 0$: a wall from $(3/8, 1/2)$ to the corner, its wedge to the plane $x = 0$ 36.87 degrees (to the plane $y = 0$ beyond the corner, 126.87) |
| the end faces on the casing | from $(1/2, 3/4)$ on the casing $r = 3/4$ down to $(7/8, 1/4)$, leaning out, a wedge of 126.87 degrees, its other end on no body; down to $(1/8, 1/4)$, leaning in, 53.13 degrees |
| the corners of the casing | a casing of two segments with its corner at $(1/2, 3/4)$, where a face from $(1/2, 1/4)$ starts or ends: the segment on the propellant's side at 126.87 degrees from the face, the other on the gas side |
| the thresholds | a face that ends on the plane $y = 0$ with $\mathbf w\cdot\mathbf d = 2^{-26}$ and $2^{-25}(1 - 2^{-51})$, bit for bit (its end segment from $(1/4 + \delta, 1/4)$, $\delta = 2^{-28}$ and $2^{-27}$: the segment's length rounds to $1/4$); a face flush with the plane within the threshold, $\mathbf w\cdot\mathbf r_p = \mp 2^{-26}$; the notch's left flank with the plane, then a casing, $10^{-3} h$ from its end and farther; a face that starts or ends $10^{-3} h$ under a corner of the casing at $(1/2, 0)$ |
| the notch numbered from the other end | the notch with vertex $v$ the old $12 - v$ and segment $j$ the old $11 - j$: the same chain, walked from its open start |
| the square | a square of gas, corners $(-1/4, 0)$ and $(1/4, 1/2)$, one closed chain of 32 segments inside the casing |
| the octagon | a closed regular octagon of radius 1/4, turning by 45 degrees at each vertex, the fluid outside (its vertices convex edges of the solid) or inside (concave ones) |
| the grain from a mesh | the grain in units of 5/128 as three blocks one cell thick (the left slot, the port, the right slot) joined by 101 records: the wall (701) on the slots' inner faces, material 1, and on the port's top, material 2; the slots' tops fixed surfaces (703). In a wedge whose sides are at $(\cos, \sin) = (4/5, \mp 3/5)$, so that $r$ is exact, its sides planes (200); and in a slab |
| the half grain | the port's right half and the right slot, its face $x = 0$ a plane (300); then that face on a tilted plane |
| one block | a wall on three faces of a block, its two ends on one plane |

What the test checks:

| Group | Checks |
|---|---|
| the grain | started, with two anchors on one open chain, at the convex edges of the solid $(1/2, 1/4)$ and $(-1/2, 1/4)$; $\phi_0$, $\phi_{P0}$, $\phi_I$, `cp0` and `nmat` at nodes where they are exact; at $(9/16, 13/16)$, beyond the casing, $\phi_0 = 1/16$ from the extension (not the end), $\phi_I = -1/16$, and $\phi_{P0} = \sqrt 2/16$ from the end, without extension; `cp0` below a corner by the vertex rule; the extensions' far ends from $L_\text{ext}$, beyond the box by $m_\text{off} + t_0$; the band block by block against the brute-force distance of its nodes, with $M = 4$ and $M = 12$; the nodes the wall's vertices in chain order, bit for bit, the anchors at theirs; the same wall numbered from another vertex, its segments backwards: the same nodes ($u$, $r_0$, places, anchors), bit for bit; `D` = 0; freed |
| the anchor angle | the octagon with the fluid outside: its 8 vertices anchors at 44 degrees, none at 46; with the fluid inside: none at 44; its nodes its vertices in chain order, one closed chain |
| the breaks | a change of material at $(0, 1/4)$: the one break of the front |
| the extension at an end on a body | the notch: both far ends straight below the ends, $(\pm 3/8, -L_\text{ext})$, bit for bit; $\phi_0 = -13/32$ at $(\pm 3/4, 5/32)$, the distance from the end (63/160 from the flank's line); $\phi_0$ from the flank and in the gas unchanged; a normal of length 3: the same extended front. The flush face: both far ends below the ends, $\phi_0 = -13/32$ at $(\pm 5/8, 5/32)$. The corner of two planes, in both orders, the face leaning in, a wedge at the threshold, a body farther than $10^{-3} h$ and an end beyond the plane: the extended front of the start without bodies, bit for bit. The face leaning out: its far end above the end, $(1/2, 3/4 + L_\text{ext})$, $\phi_0 = -13/32$ at $(1/8, 19/32)$, its other end on the line of the end segment. The corners of the casing: the normal out of the segment on the propellant's side, at the chain's start and at its end. The thresholds: just above $2^{-26}$ the normal; the face flush within the threshold the normal; the plane and the casing $10^{-3} h$ from the end, on either side, the normal; a corner of the casing $10^{-3} h$ from the end, at the chain's start and at its end: no direction toward the corner |
| what the start keeps | the notch, its plane a mirror and its apex held: one open chain of the 10 segments in order, node $n$ on wall vertex $n$, `x_ref` the nodes' places bit for bit, the end faces 1 and 10, the one held node, the plane as given (a normal of length 3) and a mirror, no casing, segment $s$ of `front0` the wall's segment $s$, the nearest point of $(\pm 3/4, 5/32)$ on `front0` and on the wall front through their trees: the end. Numbered from the other end, started on the started regression with no free between: the chain `cseg` = 10 .. 1, end faces 10 and 1, node $n$ on vertex $12 - n$, `x_ref` in chain order, the held vertex 3 on node 9, the plane inert without the flags. A start refused on a started regression: not ready; a start after it, no free between: no plane kept, no node held. The square with its first vertex held: a closed chain, no end face, the held node, the casing as given. Freed: nothing kept |
| the refusals of the start | a kind 3, a material 0, a vertex with two segments in, a wall vertex 2 nodes from the grid's far edge and one within 3 nodes of its edge, a chain with an `INHIBITED` segment, a segment to a vertex that does not exist, `kind` and `mat` of different lengths: each with its code, the regression not ready; through the start, the planes that the inert field refuses: a normal of length zero, two points and one normal, one point and two normals, points and normals of one coordinate and of three, points without normals; mirror flags without planes, two mirror flags for one plane, 12 hold flags for 11 wall vertices, the vertex at the open start of a chain held, and the one at its end |
| the wall from the mesh | in the wedge and in the slab: the surface built, 32 wall faces; the wall in the mesh's order, bit for bit (places, segments, kinds, materials); `node0` on side 0 in rising order and `node1` on side 1, both at the vertex's 2-D place; two ends, $(-5/16, 15/32)$ and $(5/16, 15/32)$, on fixed surfaces 1 and 2, no plane; its block vertices the two ends and the two corners $(\pm 5/16, 5/32)$, where a corner of the port's block lies in the middle of a slot's face, and no other; a wall face of rate 0 `INHIBITED`, the others `BURNING`; wedge and slab the same wall, map and block vertices, bit for bit |
| the start on that wall | its nodes the grain's path in chain order, bit for bit, the anchors at its two corners; its block vertices less the ends held: the nodes at the two corners; $\phi_0 = 5/32$ at $(0, 0)$, in the bore, and $-3/32$ at $(0, 1/4)$, in the propellant |
| the planes at the ends | the half grain: the plane $x = 0$ at its end $(0, 5/32)$, normal $(1, 0)$ toward the wall; on the tilted plane, its normal in 2-D $(1, 1)/\sqrt 2$ within 1e-14; one block: the plane once, at $(0, 5/64)$, normal $(0, 1)$; that block's four corners its block vertices on the wall, the two on the plane the wall's ends |
| the refusals of the wall | the surface not built, one rate too few, a negative rate, a negative tolerance, an infinite rate, an infinite tolerance, $r$ and $x$ of a node's companion $1.5 \times 10^{-9}$ off with a tolerance of $10^{-9}$, a block turned over in $k$, the node one layer inside on its segment's line, a block two cells in $k$, the wall on block face 5, in the wedge a plane at an end on the axis, a plane that holds the segment at an end: each with an input that only it rejects, the wall and the map not allocated |
| the ranks | 2, 3 and 4 simulated ranks: each rank's blocks and the nodes have the bits of one rank |

The cross-checks against emulations of the same order of operations are not part of the ctest suite.

## Results

In the run of the whole suite on this machine (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, OpenMP; 114 of
114 tests passed), the 142 checks of the program pass at 1 and 8 threads and the two outputs are the same bytes. The
program prints the bits of the grain's $\phi_0$ and nodes folded, `C17476496A527649`, so that the comparison of the
two outputs compares them, and the tilted plane's normal less $(1, 1)/\sqrt 2$, `0.00E+00` and `-1.11E-16`, in the
wedge and in the slab alike.

Against emulations, built with `-ffp-contract=off`:

- the start gives the emulation's bits on two axisymmetric grains (free radial faces, and a step) and on a 7-point
  star;
- with an end on a body, the start gives the emulation's bits on 216 walls: a straight wall that ends on a plane, on
  a casing (inside a segment, at a vertex, at a vertex of a closed arc) with the propellant's wedge at 30, 60, 90, 105,
  120, 150 and 180 degrees (not 180 on the arc), the frame turned by 0, 17, 73 and 201 degrees, the body at the chain's
  start or at its end; the emulation takes the normal out at 144 of their 432 ends, the ones wider than 90 degrees, and
  the line of the end segment at the others;
- the wall from a mesh gives the emulation's wall and, from it, the same start, bit for bit, on strips one cell thick
  along the two axisymmetric grains (in a wedge of 5 degrees and in a slab) and along the 7-point star (in a slab, the
  block joined to itself).

## Strength of the test

For the direction of the extension, 54 deliberate changes of `Morph_Regression` were run against the program at 1 and
8 threads: 50 fail at least one check, 2 stop the program and 2 pass. Of the 35 checks added for the extension, 27
fail under at least one change; the 8 others check what the changes leave as it was (the
distance on the gas side, an end on no body, the six refusals of step 6 through the start). The two changes that pass:

- letting an equal $\mathbf w\cdot\mathbf d$ replace the first changes nothing: two directions on the
  propellant's side with the same $\mathbf w\cdot\mathbf d$ have the same normal out;
- one removes a guard of the planes' arguments, whose shapes step 6 refuses anyway: without the guard of the two
  coordinates the start reads outside the planes' arrays, and built with the bounds checked (`-fcheck=all`) it stops
  at the refusal of planes of one coordinate.

The two changes that stop the program remove the other two guards of those arguments. Without the guard of as many
normals as points the start writes outside an array at the refusal of one point with two normals. Without the guard
that both arguments are present it reads an argument that is not there: what it finds is not defined, the program
stops when built with `-O2` and goes on when built with the bounds checked, which do not see such a read.

For what the start keeps, its free at entry and the refusals of the two flags, 44 more deliberate changes were run
the same way: 41 fail at least one check and 3 stop the program. One of the three starts without freeing, and stops at
the second start; the two others build the tree of `front0` or of the wall front from the extended front, which has
two segments more. No change passes.

For the block vertices of the wall's map, 13 deliberate changes of `Morph_Regression_Wall` were run the same way: each
fails at least one check (one side of the $i$ or of the $j$ range alone, one copy of the node alone, either index
instead of both). No count of deliberate changes is recorded for the rest of `Morph_Regression` and of
`Morph_Regression_Wall`. Each refusal of the
start is checked with its code and a word of its message, and each refusal of the wall with an input that only it
rejects. The program also guards the wall nodes: it calls `Morph_LS_Nodes_Init` through `Morph_Regression_Init`,
the changes of `Morph_LS_Nodes` that the wall nodes' test does not catch pass it too, and the three of them that
share a flag or drop a reduction were run 20 times at 8 threads with both tests ([Wall Nodes](wall-nodes.md)).

## Assessment

The start is checked on a grain whose fields are exact at chosen nodes, on a wall numbered two ways, and against the
brute-force distance for the band; the wall from a mesh is checked bit for bit in a wedge and in a slab, which give the
same wall, and the start on it gives the grain's nodes. The emulations carry the same bits to two axisymmetric grains
and a 7-point star, from a given wall and from a mesh, and to walls that end on a body at seven angles. The
extension's direction is checked from the geometry at each threshold and beyond it, and what the start keeps on a wall
numbered from either end and on a closed one. What the test does not measure
is the strength of the rest: no deliberate changes of the other steps of the start, nor of the wall from a mesh, are
recorded.
