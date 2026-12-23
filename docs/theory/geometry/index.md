# Cell Geometry

From the eight corner nodes of a hexahedral cell, MORPH computes the cell's signed volume, its metric tensor and its
average lengths; from the four corners of each interface, the face's unit normal and area. The kernels are
`Morph_Metric_Tensor` and `Morph_Norm_Area` (`src/lib/metrics/Morph_Metrics.f90`) and `Morph_Cell_Volume_Signed`
(`src/lib/metrics/Morph_GCL.f90`); `Morph_Metrics_Block` applies them to every cell and face of a block.

## Cells, nodes and faces

A block of $N_i \times N_j \times N_k$ cells has the nodes $\mathbf{x}_{i,j,k}$, $0 \le i \le N_i$, $0 \le j \le N_j$,
$0 \le k \le N_k$. Cell $(i, j, k)$, $1 \le i \le N_i$ (and likewise in $j$ and $k$), has the corners, in FUSS's
order,

| $N_1$ | $N_2$ | $N_3$ | $N_4$ | $N_5$ | $N_6$ | $N_7$ | $N_8$ |
|-------|-------|-------|-------|-------|-------|-------|-------|
| $(i{-}1, j{-}1, k{-}1)$ | $(i{-}1, j{-}1, k)$ | $(i{-}1, j, k{-}1)$ | $(i{-}1, j, k)$ | $(i, j{-}1, k{-}1)$ | $(i, j{-}1, k)$ | $(i, j, k{-}1)$ | $(i, j, k)$ |

and the faces 1 to 6: $i$-low, $i$-high, $j$-low, $j$-high, $k$-low, $k$-high. The cell is the trilinear image of the
unit cube, so each face is a bilinear surface.

<figure>
  --8<-- "docs/theory/images/cell-geometry-sketch.svg"
  <figcaption>A sketch, not a result: one made-up cell whose faces are not planar. Left, the corners N₁ to N₈ of the table and the face i-high split into four triangles about its centroid m, as every face is for the signed volume; right, the same four nodes as an interface, whose area vector is half the cross product of the diagonals d₁ = N₈ − N₅ and d₂ = N₆ − N₇.</figcaption>
</figure>

## The signed volume

The volume is the divergence theorem applied to the position, $V = \tfrac{1}{3}\oint \mathbf{x}\cdot\mathbf{n}\,dA$,
over the six faces. Each face $(a, b, c, d)$ is split into four triangles about its centroid
$\mathbf{m} = \tfrac{1}{4}(\mathbf{a}+\mathbf{b}+\mathbf{c}+\mathbf{d})$, and a triangle $(\mathbf{p}, \mathbf{q},
\mathbf{r})$ contributes

$$
\frac{1}{3}\,(\bar{\mathbf{x}}\cdot\hat{\mathbf{n}})\,A
= \frac{1}{3}\cdot\frac{1}{2}\,\frac{\mathbf{p}+\mathbf{q}+\mathbf{r}}{3}\cdot
\big[(\mathbf{q}-\mathbf{p})\times(\mathbf{r}-\mathbf{p})\big],
$$

so that

$$
V = \frac{1}{3}\sum_{f=1}^{6}\ \sum_{t=1}^{4} (\bar{\mathbf{x}}_{f,t}\cdot\hat{\mathbf{n}}_{f,t})\,A_{f,t}.
$$

Splitting about the centroid rather than along a diagonal makes the result independent of any choice of diagonal. The
corner order of the faces in the code is inward right-handed (it gives $-1$ for a unit cube); one global sign,
`ORIENT = -1`, corrects it in the swept volumes, which the code sums this way ([Geometric Conservation Law](gcl.md)).

The code evaluates this volume with FUSS's grouped expression of the volume of the trilinear cell,
$V = \tfrac{1}{6}\sum_{d} \mathbf{e}_d\cdot(\mathbf{S}_{d-} + \mathbf{S}_{d+})$, $\mathbf{e}_d$ the mean edge of
direction $d$ and $\mathbf{S}_{d\mp}$ the area vectors (half the cross product of the diagonals) of its two faces: the
same exact number as the sum over the triangles above, on every cell, computed on the nodes taken relative to the first
one ($N_1$), so that its terms have the size of the cell and not of its coordinates. The differences $N_k - N_1$ are
stored in a `volatile` array and read back, so that a compiler allowed to reassociate cannot bring the coordinates
back into the sums. `Morph_Cell_Volume_Signed` is therefore not a `pure` function, and neither are
`Morph_Metric_Tensor`, `Morph_Block_Orientation` and `Morph_GCL_Volume_Gap`, which call it.

The volume is **signed**: positive for a right-handed cell, negative for a left-handed one. A block takes the sign of
its first cell, `geom%orient` ($+1$ right-handed, $-1$ left-handed), set by `Morph_Init` and kept by every
`Morph_Update`: a cell is valid when its volume and the determinant of its metric matrix both have the block's sign,
and `geom%vol` holds the volume times that sign, positive on every valid cell. A block numbered left-handed throughout
is therefore accepted, with the same stored volumes as its mirror image; a cell turned against its block, or one whose
volume and determinant disagree, is refused (`MORPH_ERR_NEGVOL`, "cell turned against its block", with the first such
cell in $k$, $j$, $i$ order). Since the sign is the first cell's, a block whose first cell is the inverted one takes
the other sign, and the report names the first cell that disagrees with it: the block is refused all the same. A cell
whose volume or determinant is not finite (an infinity or a NaN, read from its bits) is refused before the rule, with
the same status and a message of its own, "cell volume or determinant not finite": the rule's two comparisons, both
false for a NaN, would refuse a NaN only through their form, and would accept an infinity of the block's sign. The
face normals take the same sign ([Face normals and areas](#face-normals-and-areas)).
The volume is exact for trilinear hexahedra, it is the volume the solver uses, and it is the volume that telescopes
against the swept volumes of the [Geometric Conservation Law](gcl.md): one volume, one definition.

!!! note "The volume FUSS had"
    FUSS's original formula summed five tetrahedra, taking the absolute value of each. It was exact only for cells
    with planar faces: for a unit cell with one corner displaced by $d$ it returned $1 + d/3$ instead of the
    trilinear $1 + d/4$, an error of 0.8 % at $d = 0.1$, systematic wherever the mesh is warped. Being unsigned it
    reported a positive volume for a tangled cell, and it could not telescope against signed swept volumes. FUSS's
    kernel computes the exact trilinear volume with the grouped expression above, which MORPH uses;
    `Morph_GCL_Volume_Gap` compares the signed volume with any other formula, as a diagnostic.

## The metric tensor and the cell lengths

The rows of $A$ are the average of the four edge vectors of the cell along each index direction,

$$
\begin{aligned}
\mathbf{a}_1 &= \tfrac{1}{4}\big[(N_5 - N_1) + (N_6 - N_2) + (N_7 - N_3) + (N_8 - N_4)\big] &&\text{(along } i\text{)},\\
\mathbf{a}_2 &= \tfrac{1}{4}\big[(N_3 - N_1) + (N_4 - N_2) + (N_7 - N_5) + (N_8 - N_6)\big] &&\text{(along } j\text{)},\\
\mathbf{a}_3 &= \tfrac{1}{4}\big[(N_2 - N_1) + (N_4 - N_3) + (N_6 - N_5) + (N_8 - N_7)\big] &&\text{(along } k\text{)},
\end{aligned}
$$

the derivatives of the position with respect to the index coordinates $(\xi, \eta, \zeta)$, averaged over the cell.
The metric tensor is $M = (A^{-1})^{\mathsf T}$, computed from the cofactors of $A$ and its determinant; its rows
$\mathbf{m}_d$ are the dual basis, $\mathbf{m}_d\cdot\mathbf{a}_e = \delta_{de}$: the gradients of the index
coordinates, $\nabla\xi$, $\nabla\eta$, $\nabla\zeta$. A zero determinant returns `MORPH_ERR_SINGULAR` with the cell,
and $M$ falls back to the identity so that the caller can decide.

The cell lengths are $dl_d = \lvert\mathbf{a}_d\rvert$, the average length of the cell along each direction.

## Face normals and areas

The interface normal to direction $i$ at index $i$, between the nodes $(i, j{-}1, k{-}1)$, $(i, j, k{-}1)$,
$(i, j, k)$ and $(i, j{-}1, k)$, has the area vector half the cross product of its two diagonals,

$$
A\,\hat{\mathbf{n}} = \tfrac{1}{2}\,\mathbf{d}_1 \times \mathbf{d}_2,
\qquad \mathbf{d}_1 = \mathbf{x}_{i,j,k} - \mathbf{x}_{i,j-1,k-1},\quad
\mathbf{d}_2 = \mathbf{x}_{i,j-1,k} - \mathbf{x}_{i,j,k-1},
$$

and likewise in $j$ and $k$, times the block's orientation `geom%orient`. The vector $\tfrac{1}{2}\mathbf{d}_1 \times
\mathbf{d}_2$ is the face's area vector in the orientation of the cell numbering, the orientation in which the cell
volume is integrated ([The signed volume](#the-signed-volume)): the volume's sign is the sign that turns it outward. So
every normal points along increasing index on every cell of a valid block, right- or left-handed, with no test on the
shape of a cell: a strongly distorted first cell, or one with a face of zero area, orients its block as any other.
A face of zero area (the collapsed faces of a 2-D mesh) gets a zero normal: the
test of the area comes before the division, so no IEEE divide-by-zero is raised, which a build that traps them
(`-ffpe-trap`) would stop on.

| Array | Index range | Content |
|-------|-------------|---------|
| `geom%vol`, `geom%vol_old` | `(0:Ni+1, 0:Nj+1, 0:Nk+1)` | Signed volume times the block's sign (positive on a valid cell), now and at the start of the step |
| `geom%M`, `geom%dl` | `(0:Ni+1, 0:Nj+1, 0:Nk+1)` | Metric tensor, cell lengths |
| `geom%dir(1)%f` | `(0:Ni, 1:Nj, 1:Nk)` | Normals and areas of the $i$ interfaces (likewise $j$, $k$) |
| `geom%dV_swept` | `(6, 1:Ni, 1:Nj, 1:Nk)` | Volume swept by each face of each cell in the step, times the block's sign ([GCL](gcl.md)) |
| `geom%orient` | scalar | The block's sign: $+1$ right-handed, $-1$ left-handed (`Morph_Init`) |

The cell arrays carry one ghost layer, as FUSS's do, but MORPH fills the cells `1..N` only: the ghost-cell metrics
need the block connectivity, which belongs to the solver (in FUSS, `BC_Connect_Metrics`, `BC_Symmetry_Metrics` and
`BC_Extrapolate_Metrics` of its `Lib_Metrics.f90`).

## The type of a mesh

`Morph_Mesh_Type` classifies a block as 1-D ($N_j = N_k = 1$), 2-D ($N_k = 1$) or 3-D, and returns the wedge angle
of an axisymmetric mesh from the angles $\operatorname{atan2}(z, y)$ of nodes on the two $k$ planes. A 2-D block is
axisymmetric when the angle is the same at both ends in $j$ and the radius $\sqrt{y^2 + z^2}$ is the same on both $k$
planes and not zero: a flat-plate mesh whose wall lies at $y = 0$, $z = 0$ would otherwise pass the angle test. The
routine is FUSS's `Check_Mesh_Type`, moved verbatim except that it returns the dimension and the angle instead of
writing them into the solver's globals.

## Differences from FUSS's kernels

The kernels were moved from FUSS's `Lib_Metrics.f90` (`Compute_Metric_Tensor`, `Compute_Norm_Area`,
`Check_Mesh_Type`) with four deliberate differences:

1. failures return a `morph_status_t` instead of calling `stop` (the originals aborted on a singular metric tensor
   and on a non-positive volume);
2. the test of a zero area comes before the division by it (the original divided first and overwrote the result:
   the same numbers, but a spurious divide-by-zero);
3. the cell volume is signed and exact, and a block has an orientation ([The signed volume](#the-signed-volume));
4. the face normals take the block's orientation, not the sign of a test on the first cell's face centroids, which
   reverses every normal of a direction when that cell is valid but strongly distorted, and is not mirrored when one
   of the cell's faces has zero area ([Face normals and areas](#face-normals-and-areas)).

See also: [Geometric Conservation Law](gcl.md), [Mesh Quality](quality.md), and the tests in
[Geometry and GCL](../../vv/geometry.md).
