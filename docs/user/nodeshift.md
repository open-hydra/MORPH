# Receding Face (`nodeshift`)

Under `nodeshift` one face of one block moves by a displacement given per node (in FUSS, the recession of the
ablating wall over the step), the opposite face is pinned, and `interior` says how the nodes between them move.
Every other block is static. The theory is in [The Line Law](../theory/motion/line-law.md) and
[Smoothed Interior](../theory/motion/smoothing.md).

```ini
[MORPH-Motion]
law                  = nodeshift
nodeshift-block      = 1              ; the block whose face recedes
nodeshift-face       = 1              ; 1..6 = i-low, i-high, j-low, j-high, k-low, k-high
nodeshift-vel        = 2.5 0.0 0.0    ; m/s, every node of the face
nodeshift-bump-vel   = 2.0 0.0 0.0    ; m/s, added at the centre of the face
nodeshift-bump-width = 0.35           ; radius of the bump over the face mapped to the unit square
interior             = smooth         ; line (default) | smooth
smooth-tolerance     = 1.0e-12
smooth-maxit         = 100000
smooth-omega         = 0.0            ; 0: 2/(1 + sin(pi/N))
gcl-tolerance        = 1.0e-10
```

## The face displacement

The driver computes the displacement of every node of the receding face once, at the start, and the law applies the
same one at every step:

$$
\mathbf{d} = \left(\mathbf{v} + \mathbf{v}_b\, g(r)\right)\Delta t,
\qquad
g(r) = \max\!\left(0,\ 1 - \frac{r^2}{w^2}\right)^2,
$$

with $\mathbf{v}$ = `nodeshift-vel`, $\mathbf{v}_b$ = `nodeshift-bump-vel` and $w$ = `nodeshift-bump-width`.
$r$ is the distance of the node from the centre of the face mapped to the unit square: for the node $(a, c)$ of a face
of $n_1 \times n_2$ cells, $r^2 = (a/n_1 - 1/2)^2 + (c/n_2 - 1/2)^2$, where a direction of one cell (the $k$ direction
of a 2-D mesh) does not count. Without a bump the displacement is $\mathbf{v}\,\Delta t$ at every node. The bump
exists to exercise the interior with a displacement that varies across the face.

`nodeshift-block` must be a block of the mesh and `nodeshift-face` a face, `1..6`; both are checked when the run
starts ([Input File Basics](input.md)). The face numbers are FUSS's (its boundary condition 306): faces 1 and 2
recede along $i$, 3 and 4 along $j$, 5 and 6 along $k$, the odd one being the low-index face.

## `interior = line`

A node at arc length $s$ from the pinned end of its grid line, on a line of length $L$, moves by $\mathbf{d}\,s/L$,
with $s$ and $L$ summed along the line from the previous positions. Each line is compressed uniformly on its own: a
graded mesh keeps its grading, the receding node moves by exactly $\mathbf{d}$ and the pinned one by exactly nothing.
A displacement that varies across the face is imprinted, scaled by $s/L$, on every node plane down to the pinned face.

This is FUSS's law, and the default, so that FUSS's regression references hold bit for bit.

## `interior = smooth`

The displacement of every node between the two faces is the equilibrium of lineal springs on the grid edges, of
stiffness $1/|e|$ on the previous nodes (Batina 1990). Along a straight line that equilibrium is the line law, so on a
block of straight lines with a uniform face displacement the two interiors agree to the solver's tolerance, and a
graded line keeps its grading. With a displacement that varies across the face the deformation spreads into the block
and dies away towards the pinned face, instead of being imprinted on every plane.

<figure>
  --8<-- "docs/user/images/nodeshift-interiors.svg"
  <figcaption>Block 1's middle k plane as read (grey) and after the 20 steps of the driver cases nodeshift, nodeshift-bump-line and nodeshift-bump: the line law imprints the bump, 90 mm at the centre of the face, on every node plane; the smoothed interior lets it die away towards the pinned face. The smoothed uniform case, nodeshift-smooth, ends within 2.2 µm of the first panel.</figcaption>
</figure>

The solve runs lowest dimension first: the receding face, the pinned face, the four edges of the block that join them
(the line law's closed form), the four side faces (their in-face springs), then the interior (all six springs). Each
set is iterated with red-black successive over-relaxation:

| Key | Default | Meaning |
|-----|---------|---------|
| `smooth-tolerance` | `1.0e-12` | A set is converged when a sweep moves none of its nodes by more than this fraction of the largest face displacement |
| `smooth-maxit` | `100000` | Sweeps allowed per set; beyond them the step fails with status 9, `MORPH_ERR_SMOOTH` |
| `smooth-omega` | `0.0` | The over-relaxation factor, below 2; 0 selects Young's $2/(1 + \sin(\pi/N))$ for the longest extent $N$ of the set |

Each step's solve starts from the previous step's field (the line law at the first step): on the mesh of the driver
tests a steady recession converges in about 15 to 20 interior sweeps and 12 per side face. A set that does not
converge, or two coincident neighbouring nodes (a spring of zero length), return status 9 with a message, and the nodes
are left where they were. The step line of the log then shows what the smoothing did
([The Log](log.md)):

```text
 step        5  t =  5.0000000E-03  GCL rel =  5.139E-16  outflow =  8.631E-02
          smoothing: sweeps 48 (faces) + 22 (interior), last update  9.63E-13 of the displacement, omega  1.333 /  1.333
```

### Two consequences to keep in mind

- **2-D meshes and block seams.** In a 2-D mesh (two node planes in $k$) every node of a seam between two blocks lies
  on an edge of each block, and the edges are the line law's closed form: the two blocks agree on the seam bit for bit,
  as FUSS's `Update_Mesh` asserts. The two node planes are solved as two side faces with the same data, weights and
  colouring, and come out the same bit for bit. In a 3-D mesh a seam face has nodes inside it, solved by each block
  with its own sweep order: the two blocks agree there only to the tolerance, not bitwise. FUSS's interface assertion
  would then refuse the step; a 3-D use needs the seam synchronised by the caller (or the seam nodes made Dirichlet)
  first.
- **Restarts.** The warm start makes the field reproducible across a restart only to the tolerance (a restart solves
  its first step from the line law). Nothing else is kept: the law still displaces incrementally from the previous
  nodes and needs nothing beyond the mesh.

## A line consumed

With either interior, a line whose length would drop to $|\mathbf{d}|$ or less stops the step with status 2,
`MORPH_ERR_NEGVOL`, and the driver ends with exit status 2:

```text
[ERROR] MORPH step failed in block 1, status 2 at (0,0,1): nodeshift: the displacement consumes a whole grid line
```

The location is not a cell here: it is the line's two transverse node indices and its direction ($j = 0$, $k = 0$,
along $i$ in the example).
