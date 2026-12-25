# Quick Start: Three Warped Blocks

This page runs the driver on the mesh of the driver tests, `test/driver/multiblock`: three conforming blocks of warped
hexahedra, moved for 20 steps by the `prescribed` law, then checked node by node and step by step by `verify.py`.
The [Driver Cases](../vv/driver.md) page documents every law on this mesh.

!!! note "Prerequisites"
    - `bin/MORPH` built (see [Installation](installation.md)).
    - Python 3.6 or newer, for `generate.py` and `verify.py` (standard library only).

---

## Problem

One structured lattice of 10 × 6 × 4 cells over 0.4 m × 0.3 m × 0.2 m, graded in $i$ and $j$ and distorted by a
smooth map so that no face is planar, is cut into three blocks of different sizes:

| Block | Lattice nodes ($i$, $j$, $k$) | Cells |
|-------|-------------------------------|-------|
| 1 | 0..4, 0..6, 0..4 | 4 × 6 × 4 |
| 2 | 4..10, 0..2, 0..4 | 6 × 2 × 4 |
| 3 | 4..10, 2..6, 0..4 | 6 × 4 × 4 |

Block 1's $i$-high face meets the $i$-low faces of blocks 2 and 3; block 2's $j$-high face meets block 3's $j$-low
face. A node on an interface is computed once from its lattice indices, so the blocks that share it hold the same
bits.

The `prescribed` law moves every node from its position in the mesh as read, $\mathbf{x}_r$:

$$
x_c(t) = x_{r,c} + a_c \sin\left(k_{x,c}\, x_r + k_{y,c}\, y_r + k_{z,c}\, z_r + \omega t + \varphi_c\right),
\qquad c = 1, 2, 3,
$$

with a different amplitude, wavenumbers and phase $\varphi_c$ for each coordinate, so the motion is
three-dimensional, non-uniform and aligned with no grid direction.

---

## Case directory

A MORPH case is a directory with `input.ini` and the mesh it names. This one is made from the files of the test:

```bash
MORPH=/path/to/MORPH                     # the repository, with bin/MORPH built
mkdir -p morph-quick-start && cd morph-quick-start
python3 $MORPH/test/driver/multiblock/generate.py              # writes INPUT/mesh.p3d
cp $MORPH/test/driver/multiblock/input-prescribed.ini input.ini
```

```text
morph-quick-start/
├── input.ini           # the driver's settings
└── INPUT/
    └── mesh.p3d        # PLOT3D ASCII multiblock, written by generate.py
```

`generate.py` writes one value per line, each the shortest decimal that reads back to the same double.

---

## Configuration

`input.ini` (its comment header left out):

```ini
[MORPH-IO]
mesh-in     = INPUT/mesh.p3d
mesh-out    = OUTPUT/mesh.p3d
mesh-format = p3d
gcl-log     = OUTPUT/gcl.dat
shell-diter = 5

[MORPH-Time]
t0    = 0.0
dt    = 1.0e-3
steps = 20

[MORPH-Motion]
law   = prescribed
amp   = 2.0e-3 1.5e-3 1.0e-3
kx    = 10.0 5.0 8.0
ky    = 7.0 12.0 3.0
kz    = 4.0 6.0 9.0
omega = 50.0
gcl-tolerance = 1.0e-10
```

| Key | Meaning here |
|-----|--------------|
| `mesh-in`, `mesh-format` | Read `INPUT/mesh.p3d` as PLOT3D ASCII multiblock |
| `mesh-out`, `gcl-log` | Write the final mesh and the per-step log of the GCL residual in `OUTPUT/` (created) |
| `shell-diter = 5` | A step line on the screen every 5 steps, and at the last |
| `t0`, `dt`, `steps` | 20 steps of 1 ms from $t = 0$ |
| `law = prescribed` | The analytic law above |
| `amp`, `kx`, `ky`, `kz` | Per coordinate $c$: the amplitude $a_c$ [m] and the wavenumbers multiplying $x$, $y$, $z$ [1/m] |
| `omega` | $\omega$ [1/s] |
| `gcl-tolerance` | The largest relative discrete-GCL residual a step may leave |

All keys: [Input Parameters](../user/reference/registry.md).

---

## Running

```bash
OMP_NUM_THREADS=4 $MORPH/bin/MORPH | tee run.log
```

MORPH runs in the directory that holds `input.ini`. The run takes a fraction of a second.

---

## Screen output

```text
 MORPH: parallel execution
 -  Number of threads -->    4
 -  Mesh              --> 3 block(s) from INPUT/mesh.p3d
 -  Motion law        --> prescribed
 -  Steps             --> 20 of  1.00000E-03 s
 step        5  t =  5.0000000E-03  GCL rel =  5.671E-16  outflow =  5.374E-03
 step       10  t =  1.0000000E-02  GCL rel =  5.744E-16  outflow =  5.057E-03
 step       15  t =  1.5000000E-02  GCL rel =  4.651E-16  outflow =  4.713E-03
 step       20  t =  2.0000000E-02  GCL rel =  5.679E-16  outflow =  5.114E-03
 MORPH: 20 steps, t =  2.0000000E-02 s
 MORPH: largest discrete GCL residual  6.390E-16 relative,  8.242E-20 m^3 absolute
 MORPH: mesh written to OUTPUT/mesh.p3d
 MORPH: done
```

Each step line gives the time at the end of the step, the step's discrete-GCL residual (the largest over all cells of
all blocks, relative to the cell volume) and the swept-outflow ratio (the largest fraction of its own volume that a
cell swept out). The residual is round-off: the volume change of every cell equals the sum of the volumes its faces
swept, to the last bits. See [The Log](../user/log.md).

### Output files

| File | Content |
|------|---------|
| `OUTPUT/mesh.p3d` | The mesh at $t = 0.02$ s, PLOT3D ASCII multiblock |
| `OUTPUT/gcl.dat` | One row per step: step, time, absolute and relative GCL residual, the block of the relative maximum, the swept-outflow ratio |

```text
# MORPH per-step discrete-GCL residual: max over all cells of all blocks of
#   |(V_new - V_old) - sum_f dV_swept(f)|, absolute [m^3] and relative to the cell volume,
#   the block of the relative maximum, and the largest volume fraction a cell swept out
# step  t_end  gcl_abs  gcl_rel  block  outflow_ratio
       1  1.0000000000000000E-003 5.97158E-020 5.09477E-016     3 1.22297E-001
       2  2.0000000000000000E-003 5.76512E-020 5.09788E-016     3 5.56018E-003
       3  3.0000000000000001E-003 6.65318E-020 6.39015E-016     2 5.51208E-003
```

The first step sweeps out up to 12 % of a cell, the later ones about 0.5 %. The `prescribed` law displaces the nodes
from the mesh as read, and that mesh is not the law's shape at $t_0$: the first step jumps from the reference to the
displaced shape, of amplitude $a_c$, and the later steps move by about $a_c\,\omega\,\Delta t$. See
[Output](../user/output.md) for every file the driver writes.

---

## Verification

```bash
python3 $MORPH/test/driver/multiblock/verify.py .
```

```text
verify.py: law prescribed, 20 steps of 0.001 s, in .
  PASS  run.log ends with ' MORPH: done' and holds no [ERROR
  PASS  gcl.dat has one row per step, 1..20
  PASS  gcl.dat times are t0 + dt summed step by step, to the last bit
  PASS  GATE per-step discrete-GCL residual <= 1.0e-14: max 6.390e-16 (step 3)
        max absolute residual 8.242e-20 m^3
  PASS  mesh-out has the blocks and the dimensions of mesh-in (3 blocks)
  PASS  prescribed: nodes within 1.0e-15 m of x_ref + amp*sin(k.x_ref + omega*t_N + phase): max 5.55e-17 m (1.0 ulp)
  PASS  the 75 interface nodes (3 interfaces) are the same bits in the blocks that share them
verify.py: all checks passed
```

`verify.py` reads the law from `input.ini`, the screen output from `run.log`, the mesh MORPH read and the files it
wrote. It prints one `PASS` or `FAIL` line per check and exits with status 1 when a check fails:

- **the gate**: in every step the logged relative GCL residual is at most $10^{-14}$; a real GCL defect does not
  hide at that level ([Driver Cases](../vv/driver.md));
- **the law**: every node within $10^{-15}$ m of the formula evaluated in Python, at the last time; the difference
  found is one ulp, because the compiler contracts the argument of the sine into fused multiply-adds;
- **the interfaces**: the nodes the blocks share still hold the same bits in each block.

---

## Next steps

- The other inputs of `test/driver/multiblock/`: `input-static.ini`, `input-translation.ini`, `input-nodeshift.ini`,
  `input-nodeshift-smooth.ini`, `input-nodeshift-bump.ini`, `input-nodeshift-bump-line.ini`, and the inputs
  `input-refuse-*.ini` of eight runs that must be refused. Run them the same way, or all at once with
  `ctest --test-dir build -L driver` (see [Testing](../development/testing.md)).
- Setting up a case: [User Guide](../user/index.md), [Motion Laws](../user/motion-laws.md) and
  [Receding Face](../user/nodeshift.md).
- The code: [Code Structure](../development/structure.md) and
  [Using MORPH as a Library](../development/library.md).
