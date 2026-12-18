# Geometry and GCL

Three unit programs, the ones MORPH came with from FUSS, test the geometry kernels and the update of a block without a
solver and without the driver: the GCL identity of a single cell under arbitrary motion (`test_morph_gcl`), the same
identity over the whole per-step path of a block (`test_morph_block`), and the line law of a receding face
(`test_morph_nodeshift`). Each runs at 1 and 8 threads, and the two outputs must be the same bytes.

```bash
ctest --test-dir build -R 'test_morph_(gcl|block|nodeshift)'
```

The outputs quoted below come from the run of the suite made for these pages (gfortran 13.3 on x86_64,
`-O3 -march=native -flto`).

---

## `test_morph_gcl`: one cell

The GCL identity is the single most correctness-critical property of the moving mesh, and it is cheaper and sharper to
test on one cell than through a solver run.

| Check | Result |
|-------|--------|
| 200 distorted cells, each moved arbitrarily: $\lvert(V^{n+1} - V^n) - \sum_f \Delta V_f\rvert$ relative, against a tolerance of $10^{-13}$ | worst $3.62 \times 10^{-16}$ |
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
| ... keeps the total volume exactly constant | $2.952349802565278 \times 10^{-2}$, every step |
| The `prescribed` law keeps the GCL at round-off in every step | worst $2.77 \times 10^{-15}$ |
| Two cells that share a face see equal and opposite swept volumes | worst asymmetry $2.38 \times 10^{-15}$ relative |
| The mesh stays untangled | final minimum signed volume $1.2878 \times 10^{-5}$, minimum corner Jacobian $1.2815 \times 10^{-5}$ |

The first three rows are what makes FUSS's zero-motion regression meaningful; the next two are what a solver depends
on over hundreds of steps of non-uniform motion that follows no grid direction.

## `test_morph_nodeshift`: the line law

One graded block of 10 × 4 × 1 cells, a receding face and a displacement that varies across it, many steps, for each
of the faces $i$-high, $i$-low and $j$-high:

| Check | Result |
|-------|--------|
| The GCL residual stays at round-off ($\le 10^{-14}$ relative) | $4.04 \times 10^{-16}$, $3.86 \times 10^{-16}$, $3.27 \times 10^{-16}$ |
| A uniform normal displacement $\delta$ of the $i$-high face of a straight block sweeps exactly $-A\delta$ | $-2.0000 \times 10^{-8}$, as expected |
| The nodes of the pinned face are bitwise unchanged | pass, every face |
| Every cell of a line shrinks by the same fraction (the grading is kept) | pass |
| The surface moved by 50 $\delta$ after 50 steps | pass |
| A zero displacement leaves every node and every swept volume exactly unchanged | pass |
| A displacement equal to the line length returns `MORPH_ERR_NEGVOL`, and the law never stops the program | status 2, `nodeshift: the displacement consumes a whole grid line` |

A build of commit `ae699fc`, before the smoothed interior, writes the same bytes for this program and for the
`nodeshift` driver case as the current code ([The Line Law](../theory/motion/line-law.md)).

---

## Assessment

The identity $V^{n+1} - V^n = \sum_f \Delta V_f$ holds to round-off on single distorted cells, over hundreds of steps of
a block, and under the line law on graded cells; the static law and a zero displacement give exact zeros, not small
numbers; and a line consumed is reported, never fatal. With the [driver cases](driver.md), which run the same kernels
on three blocks, this covers the moving-mesh path of the library.
