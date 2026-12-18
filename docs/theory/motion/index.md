# Motion Laws

A motion law is the only thing that moves nodes. Everything else in MORPH (the geometry, the swept volumes, the GCL,
the quality checks) is written against node positions and does not depend on the law. Where the positions are decided
elsewhere (the surface regression), the `given` law applies them, so that this stays the only path that moves nodes.
The abstraction is `morph_motion_t` (`src/lib/motion/Morph_Motion_m.f90`).

## The abstraction

```fortran
type, abstract :: morph_motion_t
  character(len=32) :: name = 'unnamed'
contains
  procedure(morph_apply_i), deferred :: apply
end type

subroutine morph_apply_i ( self, node, node_old, dim, t, dt, status )
  class(morph_motion_t), intent(inout) :: self
  type(morph_vec3_t),    intent(inout) :: node(0:,0:,0:)      ! out: the positions at t + dt
  type(morph_vec3_t),    intent(in)    :: node_old(0:,0:,0:)  ! the positions at t
  integer(I4),           intent(in)    :: dim(3)
  real(R8),              intent(in)    :: t                   ! the time at the START of the step
  real(R8),              intent(in)    :: dt
  type(morph_status_t),  intent(out)   :: status
end subroutine
```

`apply` writes the new positions into `node`, given the previous ones in `node_old`. A law that leaves a node where it
was assigns it from `node_old`, so that `node` holds the new positions whatever the law.

## One step of a block

`Morph_Update` (`src/lib/core/Morph_Block_m.f90`) advances one block by `dt`:

1. it rolls the time levels **before** the law runs: `node_old = node`, `vol_old = vol`;
2. it calls `law%apply`; a failure of the law ends the step with the law's status;
3. it rebuilds the geometry at the new positions ([Cell Geometry](../geometry/index.md));
4. it fills the swept volumes of every cell from `node_old` to `node`, exactly zero for a cell that did not move
   ([Geometric Conservation Law](../geometry/gcl.md));
5. when the rebuild succeeded, it checks the quality ([Mesh Quality](../geometry/quality.md)).

On exit `node` holds the positions at $t + \Delta t$ and `node_old` those at $t$. `Morph_Init` builds the geometry of
a mesh that is not moving yet: once, at the start, with `vol_old = vol` and every swept volume zero, so that the GCL
residual taken straight after it is exactly zero.

## The laws

| Law | Type | Displacement | State |
|-----|------|--------------|-------|
| `static` | `morph_motion_static_t` | none: `node = node_old` | none |
| `translation` | `morph_motion_translation_t` | $\mathbf{v}\,\Delta t$, every node | none |
| `prescribed` | `morph_motion_prescribed_t` | an analytic function of the reference position and the time | the reference mesh |
| `nodeshift` | `morph_motion_nodeshift_t` | a receding face, the interior by the line law or the smoothing | the field of the smoothing |
| `given` | `morph_motion_given_t` | positions handed over by the caller | the pending positions |

### `static`

The null law is required, not a convenience. With it, the whole moving-mesh machinery is compiled in and exercised,
yet every result must reproduce the static baseline bit for bit: a moving-mesh implementation that cannot reproduce the
static answer exactly is wrong, and this law is how that claim is tested rather than asserted. It assigns `node_old`
to `node`, which is exact.

### `translation`

$$
\mathbf{x}^{n+1} = \mathbf{x}^{n} + \mathbf{v}\,\Delta t .
$$

Every node moves, the boundary nodes included, so material really crosses the domain boundary. The displacement is
incremental, from `node_old`: the law keeps no state, a restart needs nothing beyond the mesh, and every rank that uses
the same $\Delta t$ computes the same positions. A zero velocity returns before touching a node, which keeps the nodes
bit-identical.

It is the one motion for which the truncation error of an ALE remap can be written before anything is run. Under a
rigid translation by $\boldsymbol\delta = \mathbf{v}\Delta t$ every cell keeps its volume, so $\sum_f \Delta V_f = 0$
exactly, while the two faces normal to $\mathbf{v}$ sweep $-A\delta$ and $+A\delta$. The remap

$$
h^{n+1} = \frac{h\,V + \sum_f h_\text{upwind}\,\Delta V_f}{V}
$$

collapses to first-order upwind advection at the Courant number $C = \lvert\mathbf{v}\rvert\Delta t/\Delta x$, whose
modified equation carries the numerical diffusivity

$$
\alpha_\text{num} = \tfrac{1}{2}\,\lvert\mathbf{v}\rvert\,\Delta x\,(1 - C).
$$

A solver's error under this law can therefore be compared with a prediction. It also predicts first-order convergence
in $\Delta x$, which is the order of the upwind remap and not a defect of the geometry: the geometry is exact to
round-off.

### `prescribed`

$$
x_c^{n+1} = x_{r,c} + w\,a_c \sin\!\left(\mathbf{k}_c \cdot \mathbf{x}_r + \omega\,t^{n+1} + \varphi_c\right),
\qquad \varphi = \left(0,\ \tfrac{2\pi}{3},\ \tfrac{4\pi}{3}\right).
$$

The displacement is a function of the reference position $\mathbf{x}_r$ and of the time, not of the previous
position. Two consequences follow, both deliberate: every rank computes the same positions with no communication, and
the mesh cannot drift within a run (the mesh at a time is the same however many steps, of whatever sizes, reached it).
Each coordinate has its own wavenumbers $\mathbf{k}_c$ and phase $\varphi_c$, so the motion is three-dimensional,
non-uniform and aligned with no computational direction: a GCL defect that cancels for an axis-aligned stretching
does not survive it. The displacement is smooth and bounded, so the cells deform without tangling as long as each
amplitude is a modest fraction of the local cell size.

The reference is captured from the positions the law is first handed. It does not survive a restart: after a
restart the reference is the moved mesh of the solution file, and the displacement is applied on top of itself, with
no symptom (the mesh stays self-consistent and the GCL holds). FUSS therefore refuses the combination; the
`translation` law, which keeps no state, is the restartable one.

With the taper, $w = \prod_d \sin(\pi\,i_d/N_d)$ over the directions with more than one cell, only the interior nodes
move: with the domain boundary fixed and adiabatic walls, every ALE flux is internal and telescopes, so the total
energy of a solver is conserved exactly however the interior moves. $\sin(\pi\,i_d/N_d)$ is exactly zero at
$i_d = 0$; at $i_d = N_d$ the computed value is not ($\sin\pi$ rounds to $1.2 \times 10^{-16}$, and $\pi N/N$ can
round low, $5.7 \times 10^{-16}$), so a node there moves by about $10^{-18}$ m, which rounds away against
coordinates of order 0.1 m. Two blocks that share such a node agree bit for bit by that margin (4.2 times below half
an ulp in FUSS's four-block conservation case), not by construction. A direction of one cell (the $k$ of a 2-D mesh)
is skipped rather than tapered to zero everywhere.

### `nodeshift`

One face of a block recedes by a displacement given per node; the opposite face stays; the nodes between follow
their grid line or an elliptic smoothing of the face displacement. See [The Line Law](line-law.md) and
[Smoothed Interior](smoothing.md).

### `given`

The new positions of a block are decided elsewhere (the regression: the level set on the wall, a volume law inside)
and this law applies them, so that the geometry, the swept volumes, the GCL and the quality checks go through the same
`Morph_Update` as for every other law. One step: the decider hands the positions over with `fill(pos, set, status)`;
the caller then calls `Morph_Update`, whose `apply` uses them once. A flag, `pending`, pins that order:

| Call | Refused (`MORPH_ERR_STATE`) when |
|------|----------------------------------|
| `fill` | the positions of the previous `fill` were never applied: the mesh would lag behind whoever decided them |
| `apply` | nothing is pending: a second update with the same positions would move nothing and still count the step's time |

`fill` moves the arrays instead of copying them: on success `pos` and `set` come back deallocated; refused, it leaves
the law and the arrays as they were. A node not marked in `set` takes `node_old` bit for bit (adding a zero
displacement would turn $-0.0$ into $+0.0$); with nothing set, the block is bit-identical to the previous step and
its swept volumes are exactly zero. `Morph_Update` rolls the time levels before it calls `apply`, so a refused
`apply` has already rolled them, as any failing law has. `pos`, `set` and `pending` are public, so that a solver that
keeps its own node arrays can read the target positions; it writes them only through `fill`.

## The multi-block domain and the run

`morph_domain_t` (`src/lib/domain/Morph_Domain.f90`) is the multi-block mesh MORPH owns when it runs on its own: per
block the nodes at the current and the previous time level, the geometry and the law. A solver that embeds MORPH may
instead keep its own node arrays and call `Morph_Init` and `Morph_Update` one block at a time, as FUSS's adapter does.

| Procedure | What it does |
|-----------|--------------|
| `allocate_blocks(dims, status)` | One block per column of `dims(3, nblocks)`, every node at the origin, the static law on every block |
| `init(t0, status, ib)` | `Morph_Init` on every block at $t_0$ |
| `advance(dt, status, ib)` | `Morph_Update` on every block, one after the other; then $t$ and the step count advance |
| `gcl_residual(r_abs, r_rel, ib_abs, ib_rel)` | The largest residuals of the last step over the blocks, and where |
| `outflow_ratio(ratio, ib, i, j, k)` | The largest swept-outflow ratio of the last step, and where |
| `free()` | Releases every block |

`advance` calls OpenMP-parallel kernels, so it must not be called from inside a parallel region. On a failure in block
`ib` the blocks before it have moved and the others have not: the domain is left part-way through the step, $t$ and
the step count are not advanced, and the caller should stop.

`Morph_Run` (`src/lib/run/Morph_Run.f90`) is a whole run in one call: it checks the law and its parameters (a refused
run leaves the laws as they were), installs one instance of the law on every block (under `nodeshift`, the static law
on every other block, and the face displacement computed once), starts the domain, then advances it `steps` times.
After each step it takes the residual and the outflow ratio over all blocks, shows the step to the caller's observer,
and refuses the step when the relative residual exceeds `gcl_tol`. The refused step is still shown; the run then stops
with `MORPH_ERR_GCL` and the block of the residual. See [Using MORPH as a Library](../../development/library.md).
