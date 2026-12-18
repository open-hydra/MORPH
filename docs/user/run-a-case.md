# Run a Case

Run the driver from the case directory, the one that holds `input.ini`:

```bash
cd case
export OMP_NUM_THREADS=4          # an OpenMP build; see Parallel Execution
/path/to/MORPH/bin/MORPH | tee run.log
```

The run is one call of the library, `Morph_Run` (`src/lib/run/Morph_Run.f90`):

1. the driver reads and checks `input.ini` ([Input File Basics](input.md)) and the mesh ([The Mesh](mesh.md));
2. `Morph_Run` checks the law and its parameters and installs the law on every block;
3. it builds the geometry of every block at `t0` and checks every cell: a cell that is inverted or whose metric
   tensor is singular stops the set-up;
4. it advances every block by `dt`, `steps` times. After each step it takes the GCL residual and the swept-outflow
   ratio over all blocks, shows the step to the driver (the log row, the step line, a snapshot), and refuses the step
   when its relative residual exceeds `gcl-tolerance`;
5. the driver writes the final mesh and a summary.

A solver that holds a `morph_domain_t` can make the same call ([Using MORPH as a Library](../development/library.md)).

---

## Exit statuses

The library never stops; the driver is its caller, and stops with a status that says why. The message comes first,
on standard output, then the runtime's `ERROR STOP` line on standard error.

| Status | Cause | Example |
|--------|-------|---------|
| 0 | The run succeeded | |
| 1 | Input: `input.ini`, the mesh file, the motion parameters (refused by `Morph_Run`), a file that cannot be written | `[ERROR] [MORPH-Motion] run: nodeshift block 4 is not a block of the domain, 1..3` |
| 2 | MORPH returned an error status, at the set-up or in a step: an inverted cell, a singular metric tensor, a tangled cell, a line consumed by `nodeshift`, a smoothing that did not converge | `[ERROR] MORPH step failed in block 1, status 2 at (0,0,1): nodeshift: the displacement consumes a whole grid line` |
| 3 | The discrete-GCL residual of a step exceeded `gcl-tolerance` | `[ERROR] step 1: discrete GCL residual ... (relative, block ...) exceeds gcl-tolerance = ...: the swept volumes and the volume change disagree` |

A status-2 message names the phase (`setup` or `step`), the block, the MORPH status code and a location, then the
library's message. The location is a cell `(i,j,k)`, except for a consumed line (the line's two transverse node
indices and its direction) and for status 9 of the smoothing (the first node of the set that did not converge, or the
node whose neighbour coincides with it). The codes are listed in
[Status Codes and Events](reference/status-codes.md).

When a step fails inside a block, the blocks before it have moved and the others have not: the domain is left
part-way through the step, and the driver writes no final mesh. A step refused for its GCL residual is complete: it
is logged in `gcl-log` and shown on the screen before the run stops.

---

## Seven refused runs

The driver tests run seven inputs that must be refused, each with its exit status and the line it must print
(`test/driver/multiblock/input-refuse-*.ini`):

| Exit status | Refused run |
|-------------|-------------|
| 1 | an unknown key (`velocity`); a three-component key given two values; a `nodeshift-block` that names no block; a `smooth-omega` of 2 (the last two refused by `Morph_Run`) |
| 2 | a `nodeshift` that consumes a whole grid line; a smoothing allowed one sweep (`smooth-maxit = 1`, status 9, its message showing the `smooth-tolerance` of the input) |
| 3 | a `gcl-tolerance` below round-off |

See [Driver Cases](../vv/driver.md).
