# Theoretical Guide

How MORPH computes what it computes. **Mesh Geometry** gives the geometry of a hexahedral cell, the discrete
geometric conservation law and the quality checks; **Mesh Motion** the motion laws, the line law of a receding face
and its smoothed interior; **The Wall Across the Blocks** the surface built from the boundary records; **Surface
Regression** the 2-D level set and the wall nodes of a burning surface.

<div class="grid cards" markdown>

-   :material-cube-outline:{ .lg .middle } __Mesh Geometry__

    ---

    The signed cell volume, the metric tensor, the face normals and areas, the swept volumes that make the GCL
    exact, the quality checks

    [:octicons-arrow-right-24: Mesh geometry](geometry/index.md)

-   :material-axis-arrow:{ .lg .middle } __Mesh Motion__

    ---

    The motion-law abstraction and the update of a step, the laws, the line law and the lineal-spring smoothing of a
    receding face

    [:octicons-arrow-right-24: Mesh motion](motion/index.md)

-   :material-wall:{ .lg .middle } __The Wall Across the Blocks__

    ---

    The wall as one surface across the blocks of a mesh: node classes, planes, fixed nodes

    [:octicons-arrow-right-24: The wall](surface.md)

-   :material-fire:{ .lg .middle } __Surface Regression__

    ---

    The 2-D level set on a grid of blocks split among ranks, its narrow band, its front, and the wall nodes that follow
    the burning surface

    [:octicons-arrow-right-24: Surface regression](regression/index.md)

</div>

## Overview

MORPH does geometry only: from the positions of the nodes it computes every geometric quantity a finite-volume solver
needs, and it advances the nodes under a motion law. It knows nothing of the solver's fields.

| Stage | Method | Pages |
|-------|--------|-------|
| **Cell geometry** | Hexahedra with bilinear faces: signed volume (the exact volume of the trilinear cell, one orientation sign per block), metric tensor from the averaged edge vectors, face normals and areas | [Cell Geometry](geometry/index.md) |
| **Geometric conservation** | Swept volume of each face from the space-time region it bounds; the volume change and the swept volumes telescope exactly, to round-off | [Geometric Conservation Law](geometry/gcl.md) |
| **Validity** | Minimum corner Jacobian of the trilinear map; signed volume | [Mesh Quality](geometry/quality.md) |
| **Motion** | One abstract law per block (static, translation, prescribed, nodeshift, given); the step rolls the time levels, moves the nodes, rebuilds the geometry, fills the swept volumes, checks the quality | [Motion Laws](motion/index.md) |
| **Receding face** | Each grid line compressed uniformly (the line law), or the equilibrium of lineal springs $1/\lvert e\rvert$ solved by red-black SOR | [The Line Law](motion/line-law.md), [Smoothed Interior](motion/smoothing.md) |
| **The wall** | Node classes joined through the connections' orientation maps; planes fitted by least squares; fixed nodes closed over the classes | [The Wall Across the Blocks](surface.md) |
| **Surface regression** | Level set $\phi_t + V\lvert\nabla\phi\rvert = 0$ with WENO-Z, Godunov and SSP RK3 on a 2-D grid of blocks; reinitialisation; narrow band; the front, its distance and its speed; wall nodes with anchors; the checks of a sub-step | [Surface Regression](regression/index.md) |

The unknowns are the node positions of each block, `node(0:Ni, 0:Nj, 0:Nk)`. The geometry is computed for the cells
`1..Ni`, `1..Nj`, `1..Nk` of each block: the ghost-cell metrics need the block connectivity, which belongs to the
solver, and stay in it.
