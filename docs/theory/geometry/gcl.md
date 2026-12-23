# Geometric Conservation Law

On a moving mesh a finite-volume solver updates each cell with the volume its faces swept during the step (an
arbitrary Lagrangian-Eulerian update). The discrete geometric conservation law (GCL) asks that those swept volumes
account exactly for the change of the cell volume. MORPH computes the swept volumes from triangulated surfaces whose
sum telescopes to the exact change of the volume of the trilinear cell, the volume `Morph_Cell_Volume_Signed`
returns ([Cell Geometry](index.md)), so that, for every cell and any node motion,

$$
V^{n+1} - V^{n} = \sum_{f=1}^{6} \Delta V_f
$$

holds to floating-point round-off. `Morph_Swept_Volumes_Cell` and `Morph_GCL_Residual` are in
`src/lib/metrics/Morph_GCL.f90`; `Morph_Update` fills `geom%dV_swept` with them at every step.

## The swept volume of a face

Between $t^n$ and $t^{n+1}$ a cell sweeps a space-time region whose boundary is made of the six faces at $t^n$
(inward), the six faces at $t^{n+1}$ (outward) and, for each of the twelve cell edges, the lateral quadrilateral the
edge sweeps, $(\mathbf{a}^n, \mathbf{b}^n, \mathbf{b}^{n+1}, \mathbf{a}^{n+1})$. The swept volume of face $f$ is the
divergence-theorem volume of the region its own motion bounds:

$$
\Delta V_f = \frac{1}{3}\Big[\Phi\big(f^{\,n+1}\big) - \Phi\big(f^{\,n}\big)
+ \sum_{e \in f} \Phi\big(Q_e\big)\Big],
$$

where $\Phi(S) = \sum_t (\bar{\mathbf{x}}_t\cdot\hat{\mathbf{n}}_t)A_t$ over the four triangles of a quadrilateral
$S$ split about its centroid, as in the divergence-theorem form of the [cell volume](index.md), and $Q_e$ the
lateral quadrilateral of edge $e$. $\Delta V_f$ is signed, positive when the face moves outward, that is when it
increases the cell volume.

<figure>
  --8<-- "docs/theory/images/gcl-swept-volume-sketch.svg"
  <figcaption>A sketch, not a result: the face i-high of a cell moves outward between tⁿ and tⁿ⁺¹ (arrows). The volume it sweeps is bounded by the face at both times and the four quadrilaterals Qₑ its edges sweep, each split into four triangles about its centroid (drawn on the front one).</figcaption>
</figure>

Summing over the six faces, every lateral quadrilateral appears twice, once from each of the two faces that share its
edge, in opposite orientations; the new faces sum to $3V^{n+1}$, the old ones to $3V^{n}$. The sum telescopes to the
volume change **provided** that

1. a face is triangulated identically when it bounds the cell and when it bounds the swept region, and
2. each lateral quadrilateral is triangulated identically from both faces that share its edge, so that the two
   contributions cancel.

The second condition is the subtle one: with a diagonal split, the diagonal must be chosen per edge, not per face, or
the cancellation fails and the GCL is violated by an amount of the order of the mesh velocity. MORPH splits every
quadrilateral about its centroid, which does not depend on the direction of traversal, and the triangle term is
exactly antisymmetric when a triangle is reversed; the lateral quadrilateral is moreover always traversed from its
lower-numbered node, so that the two faces of an edge generate the same triangulation in opposite orientation
(`swept_quad_volume`). The identity is then exact up to the rounding of the additions, and of the cell volume, which
the code evaluates with another expression of the same exact number ([Cell Geometry](index.md)).

## The origin and the sign

The swept volumes are evaluated on the nodes of both time levels taken relative to the cell's first node at $t^n$:
the swept regions are closed surfaces, so the values are the same exact numbers, and their terms have the size of the
cell and of its motion rather than of the coordinates. The cell volume is evaluated about its first node too
([Cell Geometry](index.md)), so the residual stays at a few units in the last place of the cell volume on a mesh far
from the origin ([Geometry and GCL](../../vv/geometry.md), `test_morph_orient`).

On a left-handed block every signed volume, cell or swept, has the other sign. `geom%dV_swept` holds the swept volumes
times the block's orientation sign, as `geom%vol` holds the cell volumes: positive when the face moves outward from the
cell, and $\lvert V^{n+1}\rvert - \lvert V^{n}\rvert = \sum_f \Delta V_f$ on either kind of block. The sign is the
one `Morph_Init` found and every update keeps, so a cell that turns over during a step is refused, not booked with a
sign of its own.

## Cells that did not move

On a cell whose nodes did not move, the formula does not give exactly zero: the degenerate lateral quadrilateral
$(\mathbf{a}, \mathbf{b}, \mathbf{b}, \mathbf{a})$ has the centroid $\tfrac14(\mathbf{a}+\mathbf{b}+\mathbf{b}+\mathbf{a})$,
which does not round to $\tfrac12(\mathbf{a}+\mathbf{b})$, and the cross products leave a residue: on the cells of
the driver's mesh up to $2.2 \times 10^{-22}$ m$^3$ absolute, $2.5 \times 10^{-18}$ relative (gfortran 12.2.1, the
release flags). Small, but a zero-motion run must be bit-identical to a static one, and a
non-zero flux however tiny would break that. The swept volumes of a cell whose eight nodes are bit for bit unchanged are
therefore set to exactly zero. The test is per cell, so a partly moving mesh gets exact zeros wherever its nodes did
not move.

## The residual

`Morph_GCL_Residual` returns, over the cells of a block,

$$
r_\text{abs} = \max_c \Big\lvert (V_c^{n+1} - V_c^{n}) - \sum_f \Delta V_{c,f} \Big\rvert,
\qquad
r_\text{rel} = \max_c \frac{\big\lvert (V_c^{n+1} - V_c^{n}) - \sum_f \Delta V_{c,f} \big\rvert}
{\max\big(\lvert V_c^{n+1}\rvert, \lvert V_c^{n}\rvert\big)},
$$

and the domain takes the largest over its blocks, with the block where each is found. A correct implementation leaves
round-off: about $10^{-16}$ relative, $6.7 \times 10^{-16}$ at most on the mesh of the driver tests. `Morph_Run`
refuses a step whose $r_\text{rel}$ exceeds its tolerance, as FUSS's `Update_Mesh` asserts it. Straight after
`Morph_Init` the residual is exactly zero: the old volume is the new one and every swept volume is zero.

A defect of the swept volumes does not hide at round-off. In scratch builds, dropping the swept volume of face 1 in
every cell gave a relative residual of $2.3 \times 10^{-2}$ to $7.6 \times 10^{-2}$ at the first step; an error of
$10^{-9}$ relative in that face's swept volume gave $2.3 \times 10^{-11}$ to $7.5 \times 10^{-11}$, or more than
$10^{-10}$ on a bumped face ([Driver Cases](../../vv/driver.md)).

## The swept-outflow ratio

The GCL cannot see a mesh that moves too far in one step: such a mesh is still perfectly self-consistent.
`Morph_Swept_Outflow_Ratio` gives the other number a moving-mesh solver needs, the largest fraction of its own volume
that a cell sweeps **out** in the step,

$$
R = \max_c \frac{\sum_{f:\ \Delta V_{c,f} < 0} \lvert\Delta V_{c,f}\rvert}{\lvert V_c^{n}\rvert},
$$

the moving-mesh analogue of a Courant number. It is the exact positivity condition of a Lagrange-plus-remap update:
the remap gives a cell the coefficient $V^{n} + \sum_{\Delta V_f < 0} \Delta V_f$ on its own value, which turns
negative once the volume swept out exceeds $V^{n}$; the update then extrapolates instead of averaging, and the scheme
is unstable however exact the GCL is. A caller should refuse to go on at $R \ge 1$. The loop is serial: its reduction
carries the location of the maximum.

See also: [Cell Geometry](index.md), [Motion Laws](../motion/index.md), and the tests in
[Geometry and GCL](../../vv/geometry.md) and [Driver Cases](../../vv/driver.md).
