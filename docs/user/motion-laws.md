# Motion Laws

`law` in `[MORPH-Motion]` selects the motion law. The driver installs it on every block, one instance per block (the
`prescribed` law keeps the mesh of the block it first moves, so one instance cannot serve two blocks). Under
`nodeshift` one face of one block recedes and every other block is static.

| `law` | What the nodes do | Keys |
|-------|-------------------|------|
| `static` (default) | Nothing | none |
| `translation` | Every node moves by `vel*dt` in each step | `vel` |
| `prescribed` | Every node follows an analytic 3-D wave of its position in the mesh as read | `amp`, `kx`, `ky`, `kz`, `omega`, `taper-to-boundary` |
| `nodeshift` | One block face recedes; the nodes between it and the opposite face follow | `nodeshift-*`, `interior`, `smooth-*`: [Receding Face](nodeshift.md) |

<figure>
  --8<-- "docs/user/images/motion-laws-displacement.svg"
  <figcaption>The middle k plane of the driver's test mesh after its run of each law, every node coloured by how far it moved (in 3-D; an open circle did not move). The translation law moves every node 18.7 mm, the prescribed law each node by its own amount (0.63 to 2.7 mm here), the nodeshift law block 1 only, from 50 mm at the receding face to nothing at the pinned one.</figcaption>
</figure>

Whatever the law, every step is checked: the relative discrete-GCL residual of the step, the largest over all cells of
all blocks, must not exceed `gcl-tolerance` (default $10^{-10}$), as FUSS's `Update_Mesh` asserts it. A step above
it is logged, then the run stops with exit status 3. The residual of a correct step is round-off, about $10^{-16}$:
the tolerance is a guard against a defect, not a knob. See [Run a Case](run-a-case.md).

A fifth law, `given`, applies positions decided by a caller of the library; the driver does not offer it. See
[Using MORPH as a Library](../development/library.md).

---

## `static`

```ini
[MORPH-Motion]
law = static
```

The nodes do not move: every node takes its previous position bit for bit, every swept volume is exactly zero and
every logged residual is exactly 0. With this law the whole moving-mesh path runs and must reproduce the static
answer exactly; FUSS's zero-motion gate rests on it.

---

## `translation`

```ini
[MORPH-Motion]
law = translation
vel = 0.75 -0.5 0.25        ; m/s
```

Every node, the boundary nodes included, moves by $\mathbf{v}\,\Delta t$ in each step, added to its previous position.
Every cell keeps its volume, so the swept volumes of a cell sum to zero, while the two faces normal to $\mathbf{v}$
sweep $\mp A\,|\mathbf{v}|\Delta t$. A zero velocity leaves the nodes bit-identical.

The law displaces incrementally and keeps no state: a restart needs nothing beyond the mesh. The driver test adds
`vel*dt` once per step in Python and finds the same bits ([Driver Cases](../vv/driver.md)).

---

## `prescribed`

```ini
[MORPH-Motion]
law   = prescribed
amp   = 2.0e-3 1.5e-3 1.0e-3     ; m, per coordinate
kx    = 10.0 5.0 8.0             ; 1/m, multiplying x, per coordinate
ky    = 7.0 12.0 3.0             ; 1/m, multiplying y
kz    = 4.0 6.0 9.0              ; 1/m, multiplying z
omega = 50.0                     ; 1/s
taper-to-boundary = .false.
```

Each coordinate $c$ of a node moves to

$$
x_c = x_{r,c} + w\, a_c \sin\left(k_{x,c}\, x_r + k_{y,c}\, y_r + k_{z,c}\, z_r + \omega\, t_{n+1} + \varphi_c\right),
\qquad \varphi = \left(0,\ \tfrac{2\pi}{3},\ \tfrac{4\pi}{3}\right),
$$

where $\mathbf{x}_r$ is the node in the reference mesh, $t_{n+1}$ the time at the end of the step, and $w = 1$, or
with `taper-to-boundary = .true.`

$$
w = \sin\frac{\pi i}{N_i}\,\sin\frac{\pi j}{N_j}\,\sin\frac{\pi k}{N_k},
$$

the product over the directions with more than one cell, so that only the interior nodes of a block move. The phases
are the law's own and cannot be set. Each coordinate has its own wavenumbers and phase, so the motion is
three-dimensional, non-uniform and aligned with no grid direction: a GCL defect that cancels for an axis-aligned
stretching does not survive it.

The reference is the mesh as read, captured at the first step. The displacement depends only on it and on the time,
so the mesh at a time is the same however many steps reached it.

!!! warning "Three consequences of the reference"
    - **The first step jumps.** The mesh as read is not the law's shape at `t0`: the first step moves the nodes from
      the reference to the displaced shape (a swept-outflow ratio of 0.12 on the mesh of the driver tests); later
      steps move by about $a_c\,\omega\,\Delta t$.
    - **No restart.** Given a mesh that has already been moved, the law displaces it a second time. FUSS refuses a
      restart with this law for that reason; the driver cannot tell the two meshes apart.
    - **Amplitudes.** The cells deform without tangling only while each $a_c$ is a modest fraction of the local cell
      size.

`t0` in `[MORPH-Time]` is the time of the mesh as read: the law is a function of time.

---

## `nodeshift`

```ini
[MORPH-Motion]
law             = nodeshift
nodeshift-block = 1
nodeshift-face  = 1              ; i-low
nodeshift-vel   = 2.5 0.0 0.0    ; m/s
interior        = line           ; or smooth
```

One face of one block moves by a displacement per node, the opposite face is pinned, and the nodes in between follow
their grid line (`interior = line`) or an elliptic smoothing of the face displacement (`interior = smooth`). In FUSS
the displacement is the recession of an ablating wall; in the driver it is a constant velocity of the face, with an
optional bump at its centre. Every other block is static. See [Receding Face](nodeshift.md).
