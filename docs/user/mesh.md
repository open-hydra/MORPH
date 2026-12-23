# The Mesh

The driver reads and writes a multi-block structured mesh of hexahedra through ORION, in one of two ASCII formats
chosen by `mesh-format` (for `mesh-in` and `mesh-out` alike). `Morph_IO_m` (`src/app/io/Morph_IO.f90`) is the only
module that names both ORION's types and MORPH's.

## Formats

| `mesh-format` | File | Precision of the output |
|---------------|------|-------------------------|
| `p3d` (default) | PLOT3D ASCII multiblock, any extension | 17 significant digits with gfortran: a mesh survives a write and a read bit for bit |
| `tecplot` | Tecplot ASCII structured zones, `.tec` or `.dat` (the `INPUT/ic.tec` of a FUSS case, for example) | 15 significant digits (`E23.15E3`): not exact |

With `tecplot` the variables of the zones are read and dropped, and the mesh is written alone. The driver is built
without TecIO by default, so binary Tecplot files are refused: a `tecplot` mesh must be named `.tec` or `.dat`, in
and out.

!!! note "Exact round trip"
    ORION writes PLOT3D values with list-directed output. gfortran writes 17 significant digits, which read back to
    the same bits; ifx writes 15 or 16. The checks of the driver tests that compare a mesh bit for bit with the mesh
    read or with the law need the exact round trip of a gfortran build ([Compilers](../development/compilers.md)).

### PLOT3D

The first lines of the mesh of the [Quick Start](../getting-started/quick-start.md):

```text
3                       <- number of blocks
5 7 5                   <- nodes of block 1 along i, j, k (cells + 1)
7 3 5                   <- block 2
7 5 5                   <- block 3
0.0                     <- x of block 1, i fastest, then j, then k
0.0459017898585008
0.09122587140546368
...                     <- then y, then z of block 1; then blocks 2 and 3
```

ORION (`5c32b73`) reads every coordinate with a list-directed `READ` of its own, which starts a new record: write
**one value per line**, as `test/driver/multiblock/generate.py` does. The header line of the dimensions decides the
dimension of the file: three integers for 3-D, two for 2-D.

## Hexahedra, also in 2-D

MORPH works on hexahedra: every block has at least one cell in each direction. A 2-D mesh carries two node planes in
$k$ with three coordinates, as FUSS's meshes do. A single node plane (a 2-D PLOT3D file, a Tecplot zone with
`K = 1`) is refused.

Blocks are numbered in the order of the file, from 1. The nodes of a block of $N_i \times N_j \times N_k$ cells are
`node(0:Ni, 0:Nj, 0:Nk)`; its faces are numbered as in FUSS:

| Face | 1 | 2 | 3 | 4 | 5 | 6 |
|------|---|---|---|---|---|---|
| Position | $i$-low | $i$-high | $j$-low | $j$-high | $k$-low | $k$-high |

`nodeshift-face` takes these numbers. Blocks that meet at an interface each hold a copy of the shared nodes; the
driver needs no connectivity, because every block moves under its own copy of the law. The driver tests check that
the copies still hold the same bits after the run ([Driver Cases](../vv/driver.md)).

## Refusals

ORION stops the program with exit status 0 on input it cannot handle (a binary Tecplot file without TecIO, a binary
PLOT3D write), and a stop with status 0 looks like success to a script. The driver therefore refuses first, with a
message and exit status 1, everything ORION would stop on:

| Message (`[ERROR] ...`) | Cause |
|-------------------------|-------|
| `mesh-in <file> not found` | No such file |
| `mesh-in <file>: a tecplot mesh must be ASCII, .tec or .dat ...` | A `tecplot` mesh with another extension |
| `mesh-format <f> is not p3d or tecplot` | Unknown format (the registry refuses it first) |
| `reading mesh-in <file> failed (ORION error <n>)` | ORION could not read the file |
| `mesh-in <file> holds no block` | An empty file |
| `mesh-in: block <b> has no coordinates` | A zone without coordinates |
| `mesh-in: block <b> is a single node plane; MORPH needs hexahedra ...` | A 2-D mesh of one node plane |
| `mesh-in: block <b> has no cell in i or j` | A degenerate block |
| `mesh-out <file>: a tecplot mesh is written as ASCII, .tec or .dat` | A `tecplot` output with another extension |
| `cannot create the directory of <file>` | The output directory cannot be made |
| `writing <file> failed (ORION error <n>)` | ORION could not write the file |

At the start the library checks every cell: a cell whose signed volume or metric determinant has the sign opposite
to its block's (a cell turned over), or is not finite, or whose metric tensor is singular, stops the set-up with exit
status 2 ([Run a Case](run-a-case.md)). A block takes the sign of its first cell: a block numbered left-handed
throughout is accepted and gives the same geometry as its mirror image; when the first cell is the inverted one, the
report names the first cell that disagrees with it.
