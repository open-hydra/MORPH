# The Case Directory

A case of the MORPH driver is a directory that holds `input.ini` and the mesh it names. The driver runs in that
directory, reads both at the start, and writes the files of `[MORPH-IO]`, by default in `OUTPUT/`.

```text
case/
├── input.ini           # [MORPH-IO], [MORPH-Time], [MORPH-Motion]
├── INPUT/
│   └── mesh.p3d        # the mesh: mesh-in
└── OUTPUT/             # written by the run (created when missing)
    ├── mesh.p3d        # mesh-out: the mesh at the end
    ├── mesh_<step>.p3d # snapshots, every out-diter steps
    └── gcl.dat         # gcl-log: one row per step
```

The paths are those of `input.ini`; the names above are the defaults of `mesh-out` and `gcl-log`, and the
conventional place of `mesh-in`, which has no default. The driver creates the directory of every file it writes.

## What the driver reads

| File | Key | Content |
|------|-----|---------|
| `input.ini` | | The three `[MORPH-*]` sections; every other section of the file is ignored. See [Input File Basics](input.md) |
| the mesh | `mesh-in`, `mesh-format` | A multi-block structured mesh of hexahedra, PLOT3D ASCII or Tecplot ASCII. See [The Mesh](mesh.md) |

The driver reads nothing else. The MORPH boundary-condition file
([Boundary-Condition Records](reference/boundary-conditions.md)) is read by the library `MORPHBC`, which the driver
links but does not call yet: no motion law of the driver needs the boundaries.

## What the driver writes

| File | Key | When |
|------|-----|------|
| The final mesh | `mesh-out` | At the end of a run that succeeded |
| Snapshots | `out-diter` | Every `out-diter` steps before the last, `mesh-out` with `_<step>` before the extension |
| The GCL log | `gcl-log` | From the start, one row per step taken (the refused step included) |
| The screen output | `shell-diter` | Standard output: the set-up, a step line every `shell-diter` steps, the summary |

See [Output](output.md) and [The Log](log.md).

## A case from the tests

The driver tests build their cases on the fly from `test/driver/multiblock/`: `generate.py` writes the mesh of three
warped blocks, and each `input-*.ini` becomes `input.ini`. The [Quick Start](../getting-started/quick-start.md) does
the same by hand.

A FUSS case can be moved too. Its `INPUT/ic.tec` is a Tecplot ASCII file of structured zones, which the driver reads
with `mesh-format = tecplot`, dropping the fields. The keys of `[MORPH-Motion]` are those of FUSS's
`[FUSS-MeshMotion]` section, with the same meaning and defaults, so the motion of a FUSS case runs in the driver once
the section is renamed. The `nodeshift-*` keys are the driver's own: in FUSS the receding wall gives the displacement.
`[MORPH-IO]` and `[MORPH-Time]` belong to the driver.
