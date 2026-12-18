# The Wall Across the Blocks

A burning wall spans many blocks of a mesh, and each block holds its own copy of the nodes it shares with its
neighbours. To move the wall as one surface, MORPH builds it from the boundary kinds and the connections of every
boundary cell face: the global wall nodes with their copies in the blocks, the wall faces, the boundary edges of the
wall and what they touch, and the planes. `Morph_Surface_Build` and `Morph_Surface_Scatter` are in
`src/lib/surface/Morph_Surface.f90`, the fixed-node masks in `src/lib/surface/Morph_Fixed.f90`, the types in
`src/lib/surface/Morph_Surface_Types.f90`.

## Input

The domain carries, per block and block face, the kind of every boundary cell face (`domain%bfaces`: kind, material,
imposed rate) and the list of connections (`domain%conns`, one per connected cell face, with the partner cell and the
orientation map). The driver's reader fills them from the MORPH boundary-condition file
([Boundary-Condition Records](../user/reference/boundary-conditions.md)); a coupler may fill them from its own data.
The wall faces are the cell faces of kind `RECEDE` (701) and `IMPOSED` (702).

## Node classes

Every node of every block has an id; a union-find joins the ids of the nodes that are one node of the mesh. For every
connection record, the four corners of the cell face are joined to the partner's corners **through the orientation
map**, never through coordinates: in a production motor mesh, 295 shared wall-node copies are not bit-identical. A
corner at offset $(2a-1, 2b-1)$ from the face centre goes to $C\,(2a-1, 2b-1)$ on the partner face, with $C$ read
column by column as MOSE reads it. The joined nodes must coincide within $10^{-7}$ (mesh units), the tolerance ATLAS
joins faces with; the smaller id becomes the root, so the classes do not depend on the order of the records.

| Refused (`MORPH_ERR_INPUT`) | Message |
|-----------------------------|---------|
| A map that is not a signed permutation | `connection: the orientation map is not a signed permutation` |
| Joined nodes farther apart than $10^{-7}$ | `connection: joined nodes farther apart than 1e-7 (wrong orientation map or partner cell)` |

## The surface

A class with a corner on a wall face is a wall node. `domain%surf` holds:

| Field | Content |
|-------|---------|
| `nnode`, `first`, `copy_b`, `copy_ijk` | The global wall nodes, numbered at first meeting (blocks in order, then $k$, $j$, $i$ with $i$ fastest), and the copies of each in the blocks (compressed rows: the copies of node $g$ are `first(g)` to `first(g+1)-1`) |
| `owner` | The copy whose position is the master: the first copy met |
| `nface`, `face_node` | The wall faces (blocks, block faces, cells, $m$ fastest) and their four global nodes, counter-clockwise seen from the fluid |
| `face_cell` | `(b, face, m, n)`: the cell of the zone `B<b>F<face>` of the wall files |
| `face_kind`, `face_mat` | `RECEDE` or `IMPOSED`, and the material at $t = 0$ |
| `nedge`, `edge_node` | The boundary edges of the wall: the edges that belong to one wall face only |
| `edge_kind`, `edge_ref` | What the wall touches across each boundary edge: the kind of the one non-wall face that has the edge, and its plane or fixed-surface component |

The orientation of a wall face is taken from the block's node one layer inside, on the fluid side: the cross product
of the face's diagonals must point towards it, else the order of the corners is reversed. A wall edge shared by three
or more wall faces is refused, and so is a boundary edge of the wall that touches no other boundary face, or two.

`Morph_Surface_Scatter` gives every copy of a wall node the bits of its owner copy; it is called after every update of
the wall nodes, so that the blocks that share a wall node always hold the same position.

## Planes

The cell faces of kind `PLANE` (200 and 300) that share an edge are joined into components, unless they belong to the
same block and to different block faces. The rule is structural, with no angle threshold: in a production motor wedge
the tip and web planes meet along the axis at 16.36 degrees inside one block, and the two sides of an axisymmetric
wedge are faces 5 and 6 of one block. The worst outcome is one plane split into two coplanar records. Each component
is then fitted by least squares over its distinct nodes: its point is the mean of the nodes, its normal the
eigenvector of the smallest eigenvalue of their covariance. A component whose nodes are collinear (the second
eigenvalue below `plane_tol`$^2$: the degenerate faces on the axis of a wedge) is an axis, not a plane, and the wall
edges on it touch `OTHER`. A plane farther than `plane_tol` from one of its nodes is refused. The planes go to
`domain%planes`. The fixed surfaces (703) are joined into components through any shared edge.

The build also returns diagnostics for the tests and a log (`morph_surface_stats_t`): the wall edges with one, two and
three or more wall faces, the numbers of plane, fixed-surface and collinear (axis) components, the largest angle
between the normals of joined plane faces, the smallest between plane faces that share an edge but were not joined,
the largest distance of a plane node from its plane, and the wall nodes and edges on each component.

## Fixed nodes

`Morph_Fixed_Masks(domain, intervals, status)` marks the nodes that must not move, `domain%fixed(b)%m`:

- the index ranges the caller declares, `intervals(7, n)`, one column `(b, i0, i1, j0, j1, k0, k1)` each, node indices
  from 0, `-1` for the whole axis (an interval out of its block is refused with `MORPH_ERR_INPUT`);
- every node of a frozen block (`domain%frozen(b)`);
- closed over the node classes: a node fixed in one block is fixed in every block that shares it. One pass gives the
  fixed point, since a class is complete.

A periodic (201) or chimera (102) face is allowed only in a frozen block: `Morph_Surface_Build` refuses one in a block
that moves.

## Where it is used

The 2-D wall of the surface regression is taken from this surface when the mesh is one cell thick
(`Morph_Regression_Wall_Build`): see [Regression Start](regression/start.md). The unit program `test_morph_surface`
checks the build on small meshes whose numbers are counted by hand ([Testing](../development/testing.md)).
