# MORPH Input Parameters

Every key of the driver's `input.ini`, as `src/app/config/Register_Morph.f90` registers it. The tables below are the
output of the registry's own generator (`generate_markdown` of `Morph_Input_Registry`) run on `Register_Morph`, with
`<` escaped for the web: when a key changes, write them again the same way
([Contributing](../../development/contributing.md)). A vector key takes exactly three values, one per coordinate;
the registry checks no rule on a vector key ([Input File Basics](../input.md)).

## MORPH-IO

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| mesh-in |  |  | yes | Mesh read at start: PLOT3D ASCII multiblock (p3d) or Tecplot ASCII .tec / .dat (tecplot) |
| mesh-out | OUTPUT/mesh.p3d |  |  no | Mesh written at the end of the run (its directory is created) |
| mesh-format | p3d | p3d, tecplot |  no | Format of mesh-in and mesh-out |
| gcl-log | OUTPUT/gcl.dat |  |  no | Per-step log of the discrete-GCL residual and the swept-outflow ratio |
| out-diter | 0 | >= 0 |  no | Also write the mesh every out-diter steps, as mesh-out with _&lt;step&gt; before the extension (0: only at the end) |
| shell-diter | 1 | >= 0 |  no | Print a step line every shell-diter steps (0: never) |
| atomic-output | true | true, nosync, false |  no | How a mesh file replaces the previous one: true, a temporary file forced to the disk and renamed over it; nosync, the same not forced; false, written in place |

## MORPH-Time

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| t0 | 0.0 | real |  no | Time of the mesh as read [s] (the prescribed law is a function of time) |
| dt | 0.0 | > 0 | yes | Step [s] |
| steps | 0 | >= 0 | yes | Number of steps |

## MORPH-Motion

| Parameter | Default | Allowed | Required | Description |
|-----------|---------|---------|----------|-------------|
| law | static | static ,  prescribed ,  translation ,  nodeshift |  no | Mesh motion law |
| vel | 0.0 | real |  no | Rigid-translation velocity [m/s] |
| amp | 0.0 | >= 0 |  no | Prescribed-motion displacement amplitude per coordinate [m] |
| kx | 0.0 | real |  no | Prescribed-motion wavenumbers multiplying x [1/m] |
| ky | 0.0 | real |  no | Prescribed-motion wavenumbers multiplying y [1/m] |
| kz | 0.0 | real |  no | Prescribed-motion wavenumbers multiplying z [1/m] |
| omega | 0.0 | real |  no | Prescribed-motion angular frequency [1/s] |
| taper-to-boundary | .false. | logical |  no | Taper prescribed motion to zero on the block boundary |
| gcl-tolerance | 1.0e-10 | > 0 |  no | Max relative discrete-GCL residual before the run is stopped |
| nodeshift-block | 0 | >= 0 |  no | nodeshift: the block whose face recedes (every other block is static) |
| nodeshift-face | 0 | >= 0 |  no | nodeshift: the receding face, 1..6 = i-low, i-high, j-low, j-high, k-low, k-high |
| nodeshift-vel | 0.0 | real |  no | nodeshift: velocity of the nodes of the receding face [m/s] |
| nodeshift-bump-vel | 0.0 | real |  no | nodeshift: velocity added at the centre of the receding face, times a bump of radius nodeshift-bump-width [m/s] |
| nodeshift-bump-width | 0.25 | > 0 |  no | nodeshift: radius of the bump over the face mapped to the unit square |
| interior | line | line ,  smooth |  no | nodeshift: how the nodes between the receding and the pinned face move: line (each grid line compressed uniformly) or smooth (the lineal-spring equilibrium of the face displacement) |
| smooth-tolerance | 1.0e-12 | > 0 |  no | interior = smooth: a set of nodes is converged when a sweep moves none of them by more than this fraction of the largest face displacement |
| smooth-maxit | 100000 | >= 1 |  no | interior = smooth: sweeps allowed per set of nodes before MORPH returns status MORPH_ERR_SMOOTH |
| smooth-omega | 0.0 | >= 0 |  no | interior = smooth: the over-relaxation factor, below 2; 0 = 2/(1 + sin(pi/N)) for the extent N of the set |
