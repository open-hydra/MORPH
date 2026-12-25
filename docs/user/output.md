# Output

The driver writes the mesh at the end, optional snapshots, and a log of every step. The library writes nothing: the
driver's observer (`src/app/io/Morph_Output.f90`) is shown the mesh once the run has started and after every step,
and writes what `[MORPH-IO]` asks for.

| Key | Default | File |
|-----|---------|------|
| `mesh-out` | `OUTPUT/mesh.p3d` | The mesh at the end of the run, in `mesh-format` |
| `out-diter` | `0` | Every `out-diter` steps before the last, a snapshot: `mesh-out` with `_<step>` before the extension (`OUTPUT/mesh_5.p3d`); 0 writes none |
| `gcl-log` | `OUTPUT/gcl.dat` | One row per step |
| `shell-diter` | `1` | A step line on the screen every `shell-diter` steps and at the last; 0 prints none ([The Log](log.md)) |
| `atomic-output` | `true` | How the mesh and the snapshots replace the previous files: `true`, `nosync` or `false` ([below](#how-a-mesh-file-is-replaced)) |

The directory of each file is created when it does not exist. The final mesh is written only by a run that
succeeded; a snapshot is never written of a step that MORPH refused.

## How a mesh file is replaced

A mesh file is never seen half written. With `atomic-output = true`, the default, the driver writes it under a
temporary name, `OUTPUT/mesh.part.p3d` for `OUTPUT/mesh.p3d`, forces it to the disk and renames it over the previous
file: a reader during the write, a killed run, a full disk or a crash of the machine finds the previous file or the
new one, complete. `nosync` does the same without forcing the file to the disk (only a crash of the machine may then
leave a file whose data had not reached the disk); `false` writes the file in its place, which needs no room for a
second copy, and an interrupted write leaves it broken.

A snapshot that cannot be written does not stop the run: the driver prints
`[WARNING] OUTPUT/mesh_5.p3d was not written (status N)`, the previous file stays, and the run goes on. The mesh at
the end is the product of the run: when it cannot be written, the driver prints the same warning for it, keeps the
previous file, and stops with exit status 1. The temporary files that a killed run leaves for `mesh-out` and its
snapshots (the files of its directory whose names begin with `mesh-out` without its extension and are temporary
names) are removed at the start of the next run and at the normal end of a run.

---

## The GCL log

`gcl-log` is opened (replaced) when the run starts and gets one row per step taken, the refused step included:

```text
# MORPH per-step discrete-GCL residual: max over all cells of all blocks of
#   |(V_new - V_old) - sum_f dV_swept(f)|, absolute [m^3] and relative to the cell volume,
#   the block of the relative maximum, and the largest volume fraction a cell swept out
# step  t_end  gcl_abs  gcl_rel  block  outflow_ratio
       1  1.0000000000000000E-003 5.97158E-020 5.09477E-016     3 1.22297E-001
       2  2.0000000000000000E-003 5.76512E-020 5.09788E-016     3 5.56018E-003
```

| Column | Content |
|--------|---------|
| `step` | The step, from 1 |
| `t_end` | The time at the end of the step, $t_0$ plus `dt` summed step by step (17 significant digits) |
| `gcl_abs` | $\max \lvert (V^{n+1} - V^{n}) - \sum_f \Delta V_f \rvert$ over all cells of all blocks [m³] |
| `gcl_rel` | The same, each cell's residual divided by the larger of its two volumes |
| `block` | The block of the largest relative residual; 0 when it is zero |
| `outflow_ratio` | The largest fraction of its own volume that a cell swept out in the step |

The residual is the defect of the discrete geometric conservation law: for every cell, the change of its volume and
the sum of the volumes its six faces swept are computed from the same triangulated surfaces, and agree to round-off
([Geometric Conservation Law](../theory/geometry/gcl.md)). A correct step logs about $10^{-16}$ relative; the static law
logs exactly 0.

The swept-outflow ratio is the moving-mesh analogue of a Courant number: for each cell, the volume swept by its faces
that sweep inward (the volume the cell gives away) over its volume at the start of the step. A
Lagrange-plus-remap update stays positive only while it is below 1; the GCL residual cannot see a mesh that moves too
far in one step, so the log shows both. The driver logs the ratio and does not act on it.

---

## Snapshots

With `out-diter = 1` every step but the last writes a snapshot, and the final mesh is the last one: the driver tests
of the smoothed interior read the 20 meshes of a 20-step run to check the spring equilibrium of every step
([Smoothed Interior](../vv/smoothing.md)).

```text
OUTPUT/
├── gcl.dat
├── mesh.p3d          # step 20
├── mesh_1.p3d
├── mesh_2.p3d
...
└── mesh_19.p3d
```

A name without an extension gets `_<step>` at its end.
