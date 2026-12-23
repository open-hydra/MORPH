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
| the refusals of the start | a kind 3, a material 0, a vertex with two segments in, a wall vertex 2 nodes from the grid's far edge and one within 3 nodes of its edge, a chain with an `INHIBITED` segment, a segment to a vertex that does not exist, `kind` and `mat` of different lengths: each with its code, the regression not ready |
| the wall from the mesh | in the wedge and in the slab: the surface built, 32 wall faces; the wall in the mesh's order, bit for bit (places, segments, kinds, materials); `node0` on side 0 in rising order and `node1` on side 1, both at the vertex's 2-D place; two ends, $(-5/16, 15/32)$ and $(5/16, 15/32)$, on fixed surfaces 1 and 2, no plane; a wall face of rate 0 `INHIBITED`, the others `BURNING`; wedge and slab the same wall and map, bit for bit |
| the start on that wall | its nodes the grain's path in chain order, bit for bit, the anchors at its two corners; $\phi_0 = 5/32$ at $(0, 0)$, in the bore, and $-3/32$ at $(0, 1/4)$, in the propellant |
| the planes at the ends | the half grain: the plane $x = 0$ at its end $(0, 5/32)$, normal $(1, 0)$ toward the wall; on the tilted plane, its normal in 2-D $(1, 1)/\sqrt 2$ within 1e-14; one block: the plane once, at $(0, 5/64)$, normal $(0, 1)$ |
| the refusals of the wall | the surface not built, one rate too few, a negative rate, a negative tolerance, an infinite rate, an infinite tolerance, $r$ and $x$ of a node's companion $1.5 \times 10^{-9}$ off with a tolerance of $10^{-9}$, a block turned over in $k$, the node one layer inside on its segment's line, a block two cells in $k$, the wall on block face 5, in the wedge a plane at an end on the axis, a plane that holds the segment at an end: each with an input that only it rejects, the wall and the map not allocated |
| the ranks | 2, 3 and 4 simulated ranks: each rank's blocks and the nodes have the bits of one rank |

The cross-checks against emulations of the same order of operations are not part of the ctest suite.

## Results

In the run of the whole suite on this machine (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, OpenMP; 105 of
105 tests passed), the 79 checks of the program pass at 1 and 8 threads and the two outputs are the same bytes. The
program prints the bits of the grain's $\phi_0$ and nodes folded, `C17476496A527649`, so that the comparison of the
two outputs compares them, and the tilted plane's normal less $(1, 1)/\sqrt 2$, `0.00E+00` and `-1.11E-16`, in the
wedge and in the slab alike.

Against emulations, built with `-ffp-contract=off`:

- the start gives the emulation's bits on two axisymmetric grains (free radial faces, and a step) and on a 7-point
  star;
- the wall from a mesh gives the emulation's wall and, from it, the same start, bit for bit, on strips one cell thick
  along the two axisymmetric grains (in a wedge of 5 degrees and in a slab) and along the 7-point star (in a slab, the
  block joined to itself).

## Strength of the test

No count of deliberate changes is recorded for `Morph_Regression` and `Morph_Regression_Wall`. Each refusal of the
start is checked with its code and a word of its message, and each refusal of the wall with an input that only it
rejects. The program also guards the wall nodes: it calls `Morph_LS_Nodes_Init` through `Morph_Regression_Init`,
the changes of `Morph_LS_Nodes` that the wall nodes' test does not catch pass it too, and the three of them that
share a flag or drop a reduction were run 20 times at 8 threads with both tests ([Wall Nodes](wall-nodes.md)).

## Assessment

The start is checked on a grain whose fields are exact at chosen nodes, on a wall numbered two ways, and against the
brute-force distance for the band; the wall from a mesh is checked bit for bit in a wedge and in a slab, which give the
same wall, and the start on it gives the grain's nodes. The emulations carry the same bits to two axisymmetric grains
and a 7-point star, from a given wall and from a mesh. What the test does not measure is its own strength: no
deliberate changes of these two modules are recorded.
