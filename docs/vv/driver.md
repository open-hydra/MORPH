# Driver Cases

`bin/MORPH` moves a mesh of three warped blocks under every motion law, and `verify.py` checks each run against the
mesh it read: the discrete-GCL residual of every step, every node against the law, and the nodes the blocks share.
Eight more runs must be refused, and one test checks how the mesh files are replaced. The tests have the label
`driver` (`test/driver/`; 30 tests in an OpenMP build).

```bash
ctest --test-dir build -L driver
```

---

## Setup

The mesh is written by `test/driver/multiblock/generate.py`: one lattice of 10 × 6 × 4 cells over
0.4 m × 0.3 m × 0.2 m, graded in $i$ and $j$ and distorted by a smooth map so that no face is planar, cut into three
blocks of 4 × 6 × 4, 6 × 2 × 4 and 6 × 4 × 4 cells with three conforming interfaces. A node on an interface is
computed once from its lattice indices, so the blocks that share it hold the same bits. The mesh is the one of the
[Quick Start](../getting-started/quick-start.md).

| Input | Law | Steps | Motion |
|-------|-----|-------|--------|
| `input-static.ini` | `static` | 5 | none |
| `input-translation.ini` | `translation` | 20 | `vel = 0.75 -0.5 0.25` m/s |
| `input-prescribed.ini` | `prescribed` | 20 | `amp = 2e-3 1.5e-3 1e-3` m, three wavenumbers per coordinate, $\omega = 50$ /s |
| `input-nodeshift.ini` | `nodeshift`, `line` | 20 | Block 1's $i$-low face at 2.5 m/s along $x$ |
| `input-nodeshift-smooth.ini` | `nodeshift`, `smooth` | 20 | The same uniform recession, smoothed (`out-diter = 1`) |
| `input-nodeshift-bump.ini` | `nodeshift`, `smooth` | 20 | 2.5 m/s plus a bump of 2 m/s at the centre of the face, width 0.35 (`out-diter = 1`) |
| `input-nodeshift-bump-line.ini` | `nodeshift`, `line` | 20 | The same bump under the line law |

`test/driver/run_case.sh` runs each input in a directory of its own under the build tree: it writes the mesh, copies
the input to `input.ini`, runs MORPH with `OMP_NUM_THREADS` set (and checks that the run had those threads), then runs
`verify.py`. Every case runs at 1 and at 8 threads, and the two `mesh.p3d` and `gcl.dat` are compared byte for byte.
A `nodeshift` run must also show its interior in its log, and a smoothed one the smoothing's settings and its report
under the step lines.

---

## The gate

In every step of every run, the discrete-GCL residual that MORPH logs must stay at or below $10^{-14}$ relative. The
measured maximum on this mesh is at most $6.7 \times 10^{-16}$ (gfortran 12.2.1, `-O3 -march=native -flto`, 1 and 8
threads: $6.637 \times 10^{-16}$, `prescribed`). FUSS's moving cases gave about $10^{-15}$ and ifx 2023.1 up to
$2.4 \times 10^{-15}$, both with the divergence-theorem cell volume; neither has been run with FUSS's expression.

A real GCL defect does not hide at that level. In scratch builds:

| Defect | Relative residual | Caught by |
|--------|-------------------|-----------|
| The swept volume of face 1 dropped in every cell | $2.3 \times 10^{-2}$ to $7.6 \times 10^{-2}$ at the first step, every moving law | the driver itself stopped (`gcl-tolerance`) |
| An error of $10^{-9}$ relative in that face's swept volume | $2.3 \times 10^{-11}$ to $7.5 \times 10^{-11}$ (`translation`, `prescribed`, `nodeshift` line and smooth); above $10^{-10}$ at step 11 (`nodeshift-bump`) and step 14 (`nodeshift-bump-line`) | the gate; the driver's own `gcl-tolerance` ($10^{-10}$) let the first four through, and stopped the two bumped cases |
| The `prescribed` law evaluated at the start of the step instead of the end | $6.637 \times 10^{-16}$, unchanged | the node check below: $1.0 \times 10^{-4}$ m |

The last row is why the gate is not enough on its own: a mesh that moves to the wrong place is still
self-consistent.

---

## What each law must have done

`verify.py` checks each law against the mesh MORPH read. Its bit-for-bit checks need the exact PLOT3D round trip of a
gfortran build ([The Mesh](../user/mesh.md)).

| Law | Check | Measured |
|-----|-------|----------|
| `static` | The output is the input, bit for bit; every logged residual and outflow ratio exactly 0 | 455 nodes, 0 differ; residual 0 |
| `translation` | `vel*dt` added once per step, bit for bit | 455 nodes, 0 differ |
| `prescribed` | $x_{r,c} + a_c\sin(\mathbf{k}_c\cdot\mathbf{x}_r + \omega t_N + \varphi_c)$ within $10^{-15}$ m | $5.6 \times 10^{-17}$ m, one ulp: the compiler contracts the argument into FMAs |
| `nodeshift`, every variant | The receding face moved by its displacement per step: bit for bit without a bump, within $10^{-15}$ m with one (the compiler may contract the bump's arithmetic into FMAs); the opposite face and the other blocks did not move | 0 m; 35 and 280 nodes, 0 differ |
| `nodeshift`, `line` | The lines in between compressed uniformly, each on its own: a replica of the law within $10^{-15}$ m | $1.4 \times 10^{-17}$ m, one ulp, uniform and bumped |
| `nodeshift`, `smooth` | The four edges the replica of the line law; $y$ and $z$, which no face node moves in, untouched bit for bit; in every step, from the snapshots, the solved nodes in spring equilibrium within $10^{-11}$ of the largest face displacement (ten times `smooth-tolerance`); every node's displacement between the prescribed ones (the maximum principle) | edges 0 m; equilibrium $2.7 \times 10^{-13}$ (uniform) and $1.9 \times 10^{-13}$ (bump); excess 0 |
| every law | The nodes shared by two blocks hold the same bits in both | 75 interface nodes, 0 differ |

The spring residual at a solved node is $\lvert\sum_q w_{pq}(\boldsymbol\delta_q - \boldsymbol\delta_p)\rvert / \sum_q w_{pq}$
with $w_{pq} = 1/\lvert e_{pq}\rvert$ on the step's old nodes. On this warped mesh the smoothed nodes depart from the
line law's $s/L$ blend by up to $1.5 \times 10^{-7}$ m per step with the uniform displacement (the lines are not
straight) and by up to $9.9 \times 10^{-4}$ m per step with the bump (the centre of the face moves
$4.5 \times 10^{-3}$ m per step).

### This run

The suite run for these pages (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, 1 thread) gave:

| Case | Largest relative GCL residual | Node check |
|------|-------------------------------|------------|
| `static` | 0 | 0 nodes differ |
| `translation` | $5.8 \times 10^{-16}$ | 0 nodes differ |
| `prescribed` | $6.4 \times 10^{-16}$ | $5.55 \times 10^{-17}$ m (1.0 ulp) |
| `nodeshift` | $6.6 \times 10^{-16}$ | line law $1.39 \times 10^{-17}$ m (1.0 ulp) |
| `nodeshift-smooth` | $5.0 \times 10^{-16}$ | equilibrium $2.67 \times 10^{-13}$; departure from $s/L$ $1.51 \times 10^{-7}$ m |
| `nodeshift-bump` | $5.3 \times 10^{-16}$ | equilibrium $1.85 \times 10^{-13}$; departure from $s/L$ $9.90 \times 10^{-4}$ m |
| `nodeshift-bump-line` | $5.5 \times 10^{-16}$ | line law $1.39 \times 10^{-17}$ m (1.0 ulp) |

<figure>
  --8<-- "docs/vv/images/driver-gcl.svg"
  <figcaption>The relative discrete-GCL residual (left) and the swept-outflow ratio (right) that the driver logged for every step of the six moving cases of this run. The residual is at least 2.4 × 10⁻¹⁶ and at most 6.7 × 10⁻¹⁶ (the table's largest, 6.6 × 10⁻¹⁶, is 6.63 × 10⁻¹⁶ rounded), far under the gate (the static case logs exactly 0); the outflow ratio follows the motion: the first prescribed step jumps from the mesh as read (0.12), a receding face sweeps more of its shrinking cells each step.</figcaption>
</figure>

---

## Refused runs

The refused runs cover each exit status of the driver:

| Test | Exit status | Refused run | Line the log must show |
|------|-------------|-------------|------------------------|
| `driver_refuses_unknown_key` | 1 | An unknown key | `unknown option in input.ini: [MORPH-Motion] velocity` |
| `driver_refuses_value_count` | 1 | A three-component key given two values | `[MORPH-Motion] vel has 2 value(s), 3 expected` |
| `driver_refuses_shift_block` | 1 | A `nodeshift-block` that names no block (refused by `Morph_Run`) | `[MORPH-Motion] run: nodeshift block 4 is not a block of the domain` |
| `driver_refuses_smooth_omega` | 1 | A `smooth-omega` of 2 (refused by `Morph_Run`) | `[MORPH-Motion] run: smooth omega  2.000E+00 must be below 2` |
| `driver_refuses_consumed_line` | 2 | A `nodeshift` that consumes a whole grid line | `MORPH step failed in block 1, status 2 ... consumes a whole grid line` |
| `driver_refuses_smooth_maxit` | 2 | A smoothing allowed one sweep (`smooth-maxit = 1`): status 9, its message showing the `smooth-tolerance` of the input | `MORPH step failed in block 1, status 9 ... smoothing: not converged in 1 sweeps ... tolerance 1.00E-10` |
| `driver_refuses_gcl_residual` | 3 | A `gcl-tolerance` below round-off | `step 1: discrete GCL residual ... exceeds gcl-tolerance` |
| `driver_refuses_atomic_output` | 1 | `atomic-output = maybe` | `atomic-output must be one of: true, nosync, false` |

---

## Replacing the mesh files

`driver_atomic_output` (`test/driver/atomic_output.py`) runs the driver on the same mesh, each leg in a folder of its
own ([Output](../user/output.md#how-a-mesh-file-is-replaced)):

| Leg | Run | What must hold |
|-----|-----|----------------|
| `snapshot` | Snapshots every step, the temporary name of the first a directory | One warning for `OUTPUT/mesh_1.p3d`, exit 0, the previous `mesh_1.p3d` kept, the other snapshot and the mesh those of the same run without the directory, byte for byte |
| `final` | The temporary name of `mesh-out` a directory | One warning for `OUTPUT/mesh.p3d`, exit status 1, the previous `mesh.p3d` kept |
| `in-place` | `atomic-output = false`, both temporary names directories | No warning, every file written, the bytes of `true` and of `nosync` |
| `in-place-tecplot` | The same in `tecplot` (the mesh as Tecplot ASCII zones, `mesh-out = OUTPUT/mesh.tec`) | The same |
| `start` | Temporary files of a killed run, and a `mesh-in` that does not exist | Exit status 1 at once, the temporary files removed, the other files kept |
| `end` | A long run of `static`, temporary files put there while it runs | Gone at its normal end, the other files kept |

---

## Assessment

On a mesh with no planar face, every law keeps the discrete GCL to round-off in every step, below the $10^{-15}$ that
FUSS's moving cases record, and moves the nodes where the law says, bit for bit or within one ulp where the compiler
fuses a multiply-add. The gate catches a swept-volume error of $10^{-9}$ that the driver's own tolerance lets through
(on four of the six moving laws; the driver stops the two bumped cases itself),
and the node checks catch a law evaluated at the wrong time, which the GCL cannot see. The bit-for-bit checks rest on
the exact PLOT3D round trip of gfortran: with ifx they fail for that reason ([Compilers](../development/compilers.md)).
