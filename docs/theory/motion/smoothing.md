# Smoothed Interior

With `interior = smooth`, the nodes between the receding and the pinned face of a `nodeshift` block follow an
elliptic smoothing of the face displacement: a deformation of the face spreads gradually into the block instead of
being confined to each grid line, and dies away towards the pinned face. The solver is `Morph_Smooth_Lineal`
(`src/lib/motion/Morph_Smooth.f90`); the law builds its boundary data (`apply_smooth` in
`src/lib/motion/Morph_Motion_Nodeshift.f90`).

<figure>
  --8<-- "docs/theory/images/smoothing-bump-profiles.svg"
  <figcaption>How far each node plane of block 1 moved along x in the 20 steps of the driver's bump case, on its middle k plane. The line law carries the face's bump on every plane, scaled by s/L; the smoothed interior spreads it sideways and lets it die away towards the pinned face.</figcaption>
</figure>

## Lineal springs

The displacement field $\boldsymbol\delta$ is the equilibrium of lineal springs on the grid edges (Batina 1990), of
stiffness $1/\lvert e\rvert$ measured on the previous positions. At every solved node $p$,

$$
\sum_{q \in \mathcal{N}(p)} \frac{\boldsymbol\delta_q - \boldsymbol\delta_p}{\lvert \mathbf{x}_q - \mathbf{x}_p \rvert} = 0,
$$

the sum over the grid neighbours $q$ of $p$: the discrete Laplacian with inverse-distance weights. Along one straight
grid line it makes $\boldsymbol\delta$ linear in the arc length, which is exactly the [line law](line-law.md):
on a Cartesian block with a uniform face displacement the two interiors agree to the solver's tolerance, and a graded
line keeps its grading. Weights in index space, or $1/\lvert e\rvert^2$, would not: they compress the small cells of a
graded line by a larger fraction, and lose the property that no cell inverts before the whole line is consumed.
The smoothed interior keeps that property where it reproduces the line law: along a straight line, as on a Cartesian
block with a uniform face displacement. With a displacement that varies across the face it does not: the driver's bump
case, run on to 60 steps, tangles a cell next to the centre of the bump at step 34, and the quality check refuses that
step; under the line law the same face takes 39 steps, and the 40th is refused because it would consume the centre
line ([Mesh Quality](../geometry/quality.md)).

## The boundary hierarchy

The sets of nodes are solved lowest dimension first, so that each entity is fixed before the next is solved, and so
that a block face two blocks share gets the same data in both. The law builds the first three; `Morph_Smooth_Lineal`
solves the last two.

| Set | Displacement | |
|-----|--------------|---|
| The receding face | $\mathbf{d}(a, b)$ | prescribed |
| The pinned face | $0$ | prescribed |
| The four edges of the block that join the two faces | $\mathbf{d}\,s/L$ | the line law's closed form, evaluated the same way in every block that holds the edge |
| The four side faces | the in-face springs only, with the four edges as Dirichlet data | the nodes slide within their face |
| The interior | all six springs, with the six faces as Dirichlet data | |

The edges are what a neighbouring block sees in a 2-D mesh: two blocks that share an edge agree on it bit for bit.
Against the line path's own arithmetic, which the compiler may contract into a fused multiply-add, one rounding can
differ: $1.4 \times 10^{-17}$ m on 4 of the 20 edge nodes of the mesh of the driver tests.

## The solver

Each set is iterated with two-colour (red-black) successive over-relaxation. With $w_{pq} = 1/\lvert e_{pq}\rvert$,
a sweep updates the nodes of one colour, then those of the other:

$$
\boldsymbol\delta_p \leftarrow \boldsymbol\delta_p
+ \omega\left(\frac{\sum_q w_{pq}\,\boldsymbol\delta_q}{\sum_q w_{pq}} - \boldsymbol\delta_p\right).
$$

| Control | Key | Default | Meaning |
|---------|-----|---------|---------|
| `tol` | `smooth-tolerance` | $10^{-12}$ | Stop when a sweep's largest update is at most `tol` times the largest prescribed displacement |
| `maxit` | `smooth-maxit` | 100000 | Sweeps allowed per set, then `MORPH_ERR_SMOOTH` |
| `omega` | `smooth-omega` | 0 | The relaxation, below 2; 0 selects Young's optimum $2/(1 + \sin(\pi/N))$ for the five-point Laplacian on the longest extent $N$ of the set, in intervals |

- The stiffnesses are computed once per set, from the previous positions. A spring of zero length (two coincident
  neighbouring nodes) returns `MORPH_ERR_SMOOTH` with the node.
- A node's colour is the parity of its indices **in the directions of the stencil only**, so that the two node planes
  of a 2-D mesh, solved as two faces, sweep their colours in the same order and come out bit for bit the same (with
  $k$ in the parity they would not).
- A node of one colour reads only nodes of the other, and the stopping test is a max-norm: the result does not depend
  on the number of threads. It does depend on the sweep order: two 3-D blocks that share a side face **with interior
  face nodes** agree there only to the tolerance, not bitwise.
- A set that does not converge returns `MORPH_ERR_SMOOTH` with the first node of the set and the message
  `smoothing: not converged in <n> sweeps: the last update is <r> of the displacement, tolerance <tol> (raise
  smooth-maxit or the tolerance)`.

## A step of the law

`apply_smooth` builds the displacement of every node as the solver expects it: the line law on the receding face, the
pinned face and the four edges, at every step; for the other nodes, the line law everywhere on the first call (the
start of the solve) and the previous step's field afterwards (the warm start). It applies the same consumed-line check
as the line law, with the same status and message; then it solves; then it moves every node by its displacement. The
nodes are written only once everything succeeded, so a failed step leaves the block where it was.

With the warm start a steady recession costs a few sweeps per step: on the mesh of the driver tests, about 15 to 20
interior sweeps and 12 per side face. What the last solve did is kept in the law (`smooth_info`) for the caller's log:
the sweeps of the faces and of the interior, the last relative updates, and the relaxations used.

## Two consequences

- **Seams.** In a 2-D mesh every node of a seam between two blocks lies on an edge of each block, and the edges are the
  line law's closed form: the blocks agree on the seam bit for bit, as FUSS's `Update_Mesh` asserts. In a 3-D mesh a
  seam face has nodes inside it, solved by each block in its own sweep order: the blocks agree there only to the
  tolerance. FUSS's interface assertion would then refuse the step; a 3-D use needs the seam synchronised by the caller
  (or its nodes made Dirichlet) first.
- **Restarts.** The warm start makes the field reproducible across a restart only to the tolerance: a restart solves
  its first step from the line law.

## References

- J. T. Batina, *Unsteady Euler airfoil solutions using unstructured dynamic meshes*, AIAA Journal 28(8), 1990.

See also: [The Line Law](line-law.md), and the tests in [Smoothed Interior](../../vv/smoothing.md).
