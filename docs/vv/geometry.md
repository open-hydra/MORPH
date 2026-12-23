# Geometry and GCL

Four unit programs test the geometry kernels and the update of a block without a solver and without the driver: the
three MORPH came with from FUSS, the GCL identity of a single cell under arbitrary motion (`test_morph_gcl`), the same
identity over the whole per-step path of a block (`test_morph_block`) and the line law of a receding face
(`test_morph_nodeshift`), and `test_morph_orient`, the orientation of a block and the volume of a cell. Each runs at
1 and 8 threads, and the two outputs must be the same bytes.

```bash
ctest --test-dir build -R 'test_morph_(gcl|block|nodeshift|orient)'
```

The outputs quoted below come from the run of the suite made for these pages (gfortran 13.3 on x86_64,
`-O3 -march=native -flto`).

---

## `test_morph_gcl`: one cell

The GCL identity is the single most correctness-critical property of the moving mesh, and it is cheaper and sharper to
test on one cell than through a solver run.

| Check | Result |
|-------|--------|
| 200 distorted cells, each moved arbitrarily: $\lvert(V^{n+1} - V^n) - \sum_f \Delta V_f\rvert$ relative, against a tolerance of $10^{-13}$ | worst $6.44 \times 10^{-16}$ |
| The swept volumes of a cell that does not move | exactly zero |
| A rigid translation | conserves the volume |
| The unit cube | volume $+1$ exactly |
| An expansion | every swept volume positive, their sum 2.375 |

The program also reports the largest gap between the signed volume and FUSS's legacy five-tetrahedron volume on the
distorted cells, $1.08 \times 10^{-1}$ relative: the size of the correction the signed volume brought, zero for
planar faces ([Cell Geometry](../theory/geometry/index.md)).

## `test_morph_block`: a block, step after step

The single-cell identity must survive the full per-step path, `Morph_Init` then `Morph_Update` again and again with a
real law on a block of many cells, which is where bookkeeping errors appear: stale time levels, a wrong roll order,
an allocation reused. A block of 12 × 10 × 8 cells, 200 steps:

| Check | Result |
|-------|--------|
| The `static` law leaves the nodes exactly unchanged | pass |
| ... gives exactly zero swept volumes | pass |
| ... keeps the total volume exactly constant | $2.952349802565279 \times 10^{-2}$, every step |
| The `prescribed` law keeps the GCL at round-off in every step | worst $8.59 \times 10^{-16}$ |
| Two cells that share a face see equal and opposite swept volumes | worst asymmetry $2.00 \times 10^{-16}$ relative |
| The mesh stays untangled | final minimum signed volume $1.2878 \times 10^{-5}$, minimum corner Jacobian $1.2815 \times 10^{-5}$ |

The first three rows are what makes FUSS's zero-motion regression meaningful; the next two are what a solver depends
on over hundreds of steps of non-uniform motion that follows no grid direction.

## `test_morph_orient`: the orientation of a block and the volume of a cell

| Check | Result |
|-------|--------|
| Two cells of a 4 × 3 × 2 block turned over: the status reports the first, in $k$, $j$, $i$ order | status 2 at cell (4, 1, 1), at 1 and at 8 threads |
| A warped block mirrored in x (left-handed) is accepted, and over five steps of the mirrored law holds the same volumes, swept volumes and outflow ratio as the original, bit for bit | both blocks accepted, volume gap 0; volumes, swept volumes and outflow ratio bit for bit over the five steps; with the boundary taper (two steps), the 104 face-steps that keep their four nodes at most $2.473 \times 10^{-18}$ of the cell volume, equal to the mirror's by value |
| A one-cell block that the law turns over in one step is refused, right- to left-handed and back | status 2, both ways |
| The cell rule on blocks the law does not move: a cell whose volume alone has the other sign ($V = -0.2781$, $\det A = +0.0608$); a block whose first cell is inverted; a NaN in a node of the second cell, a cube of edge $10^{103}$ whose volume overflows, a law of NaN amplitude | refused at (2, 1, 1); refused at (2, 1, 1), the first cell that disagrees with the first; each refused as not finite, at `Morph_Init`, at `Morph_Init` and at `Morph_Update` |
| Two first cells and their mirror images in z, each a one-cell block: a valid cell so distorted that a test of its face centroids would turn its i and j normals inward, and a triangle (one face of zero area): accepted; the normals close each cell and give its volume by the divergence theorem to round-off; each mirror image holds the same volume and areas bit for bit and the mirrored normals | closure at most $5.600 \times 10^{-17}$ of the face area, divergence volume within $2.565 \times 10^{-16}$ of the volume (the triangle: 0); the mirror images bit for bit |
| FUSS's ten cells of `cell_volume_check` (twisted faces, a collapsed edge, a prism, wedges, cells moved by $10^3$, a mirrored cube) against their exact volume, tolerance 32 u | at most 1.832 u (the 5° wedge cell); the eleventh cell, $V < 0 < \det A$, refused as turned against its block |
| A uniform block at (1, 2, 3), $h = 0.01$, moved once by a wave: $\lvert(V^{n+1} - V^n) - \sum_f \Delta V_f\rvert$ in ulp of $\lvert V\rvert$, tolerance 8 | 2.10 ulp at most |

Every volume, swept volume, area, normal, residual and ratio a check compares is first tested finite by its bits, in
a check of its own: a comparison with a NaN is false, and a maximum over residuals drops one.

## `test_morph_nodeshift`: the line law

One graded block of 10 × 4 × 1 cells, a receding face and a displacement that varies across it, many steps, for each
of the faces $i$-high, $i$-low and $j$-high:

| Check | Result |
|-------|--------|
| The GCL residual stays at round-off ($\le 10^{-14}$ relative) | $3.27 \times 10^{-16}$, $4.66 \times 10^{-16}$, $2.68 \times 10^{-16}$ |
| A uniform normal displacement $\delta$ of the $i$-high face of a straight block sweeps exactly $-A\delta$ | $-2.0000 \times 10^{-8}$, as expected |
| The nodes of the pinned face are bitwise unchanged | pass, every face |
| Every cell of a line shrinks by the same fraction (the grading is kept) | pass |
| The surface moved by 50 $\delta$ after 50 steps | pass |
| A zero displacement leaves every node and every swept volume exactly unchanged | pass |
| A displacement equal to the line length returns `MORPH_ERR_NEGVOL`, and the law never stops the program | status 2, `nodeshift: the displacement consumes a whole grid line` |

A build of commit `ae699fc`, before the smoothed interior, writes the same bytes for this program and for the
`nodeshift` driver case as the code with it ([The Line Law](../theory/motion/line-law.md)), up to the cell volume
evaluated with FUSS's expression, which moves the volumes in their last digits, not the nodes; the GCL residuals of
both move with them, staying at round-off (face $i$-high: $4.04 \times 10^{-16}$ with the previous volume,
$3.27 \times 10^{-16}$ with FUSS's).

---

## Assessment

The identity $V^{n+1} - V^n = \sum_f \Delta V_f$ holds to round-off on single distorted cells, over hundreds of steps of
a block, and under the line law on graded cells; the static law and a zero displacement give exact zeros, not small
numbers; and a line consumed is reported, never fatal. With the [driver cases](driver.md), which run the same kernels
on three blocks, this covers the moving-mesh path of the library.
