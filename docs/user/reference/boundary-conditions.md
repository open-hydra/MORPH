# Boundary-Condition Records

The MORPH boundary-condition file says, for every boundary cell face of the mesh, what the face is: a wall that
recedes, a plane, a connection to another block. ATLAS writes it. The reader is `Read_Morph_BC`
(`src/app/io/Morph_BC_IO.f90`, library `MORPHBC`): it fills the boundary kinds `domain%bfaces` and the connections
`domain%conns` of a `morph_domain_t`, from which `Morph_Surface_Build` builds the wall as one surface across the blocks
([The Wall Across the Blocks](../../theory/surface.md)).

!!! note "Not read by the driver yet"
    The driver links `MORPHBC` but does not read a boundary file: none of its motion laws needs the boundaries. The
    reader is used by the unit programs `test_morph_bc` and `test_morph_surface`. A coupler may fill `bfaces` and
    `conns` from its own data instead.

## Records

One record per boundary cell face: a coordinate line, then the data lines of its code.

```text
block i j k face code        <- six integers (format 6I8)
<data lines of the code>
```

`i j k` are the 1-based indices of the cell, which must lie on the face `face` (1..6 = $i$-low, $i$-high, $j$-low,
$j$-high, $k$-low, $k$-high). A coordinate line of five integers, `block i j face code`, means $k = 1$ (a 2-D mesh).
Every boundary cell face has exactly one record; blank lines are skipped.

| Code | Kind (`MORPH_BND_*`) | Data lines | Meaning |
|------|----------------------|------------|---------|
| 0 | `OTHER` | none | A null face; the volume law keeps it as given |
| 101 | `CONN` | `b2 i2 j2 k2 f2 c1 c2 c3 c4` | Block connection: the partner cell and face, and the orientation map |
| 102 | `CHIMERA` | none | Chimera (overset) face; refused in a block that moves |
| 200, 300 | `PLANE` | none | A plane, fitted from its nodes |
| 201 | `PERIODIC` | as 101 | Periodic face; refused in a block that moves (first version) |
| 701 | `RECEDE` | `material` | A receding wall, its rate from the wall files or the coupler; material $\ge 1$ |
| 702 | `IMPOSED` | `material rate` | A wall with an imposed rate [m/s], $\ge 0$; 0 is an inhibited face |
| 703 | `FIXEDSURF` | none | A fixed surface the contact nodes slide on |

The codes 701 to 703 are MORPH's own: no solver code enters MORPH. In a 2-D record the connection data has eight
integers, `b2 i2 j2 f2 c1 c2 c3 c4`, with $k_2 = 1$.

### The orientation map of a connection

The face-local axes $(m, n)$ of a block face are $(j, k)$ on faces 1 and 2, $(i, k)$ on faces 3 and 4, $(i, j)$ on
faces 5 and 6: the indices of the `B<b>F<f>` zones of the wall files. The map is read column by column, as MOSE reads
it: one step along our face-local axis 1 is $(c_1, c_2)$ on the partner face, one step along axis 2 is $(c_3, c_4)$.
It must be a signed permutation, and a corner of the face at offset $(2a-1, 2b-1)$ from its centre goes to
$C\,(2a-1, 2b-1)$ on the partner. The two records of a connection must point at each other.

## Example

Two blocks of 2 × 1 × 1 cells joined by face 2 of block 1 and face 1 of block 2, with a map that is not symmetric
(the start of the valid file of `test_morph_bc`):

```text
       1       1       1       1       1     703
       1       2       1       1       2     101
       2       1       1       1       1       0       1      -1       0
       1       1       1       1       3     701
       1
       1       2       1       1       3     701
       1
       1       1       1       1       4     702
       2  0.0000000000000000E+00
       ...
```

## Refusals

On a bad file the reader returns `ok = .false.` and a message with the file and, where it applies, the line; a driver
that reads such a file stops with exit status 1.

| Message | Cause |
|---------|-------|
| `<file>:<line>: not a coordinate line` | Neither six nor five integers |
| `<file>:<line>: block or face out of range` | |
| `<file>:<line>: cell indices out of the face` | The cell does not lie on the face it names |
| `<file>:<line>: two records for one cell face` | |
| `<file>:<line>: unknown code` | |
| `<file>:<line>: data line missing` | |
| `<file>:<line>: connection data: b2 i2 j2 k2 f2 c1 c2 c3 c4 expected` | |
| `<file>:<line>: 701: a material >= 1 expected` | |
| `<file>:<line>: 702: a material >= 1 and a rate >= 0 expected` | |
| `<file>: a boundary cell without a record, block <b> face <f>` | |
| `<file>: connection to a block or face out of range, record <n>` | |
| `<file>: connection to a cell out of range, record <n>` | |
| `<file>: connection without the reverse record, record <n>` | |
| `<file>: the two records of a connection do not point at each other, record <n>` | |
