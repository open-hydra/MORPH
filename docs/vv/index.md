# Verification & Validation

The tests compare MORPH with exact answers: the static mesh bit for bit, a translation added in Python, an analytic
law, the line law replicated, the spring equilibrium of every step, closed forms on data where every operation is
exact, oracles written in the tests, and Python emulations of the same arithmetic. Every number on these pages is a
measurement of MORPH, given with the compiler and the build it was measured with. The tests are those of the ctest
suite: see [Testing](../development/testing.md) for how they are registered and run.

## Mesh motion

| Test | What | Reference | Result | Page |
|------|------|-----------|--------|------|
| The driver on three warped blocks, one run per law | `static`, `translation`, `prescribed`, `nodeshift` (line and smooth, uniform and bumped face) | The discrete-GCL residual of every step; the nodes against the law, replicated in Python | Residual $\le 6.7 \times 10^{-16}$ relative; nodes within one ulp, or bit for bit | [Driver Cases](driver.md) |
| Eight runs the driver must refuse | Input errors (an unknown `atomic-output` among them), a consumed line, a smoothing allowed one sweep, a GCL tolerance below round-off | The exit status and the message | All refused as expected | [Driver Cases](driver.md) |
| Replacing the mesh files | A snapshot and the final mesh that cannot be written, `atomic-output = false`, the temporary files of a killed run | The previous files; the bytes of the other modes; the files left | A failed snapshot warns and the run goes on; a failed final mesh warns and ends with status 1; the previous file kept; the temporary files removed at the start and the end | [Driver Cases](driver.md#replacing-the-mesh-files) |
| `test_morph_gcl`, `test_morph_block`, `test_morph_nodeshift`, `test_morph_orient`, `test_morph_handed_pair` | The GCL of a cell under arbitrary motion; the orientation of a block and FUSS's cell volumes; two blocks of opposite handedness sharing a face; the update of a block over hundreds of steps; the line law | Exactness; the static law bit for bit; closed forms | GCL residual $\le 8.6 \times 10^{-16}$; exact zeros; FUSS's cells within 32 u | [Geometry and GCL](geometry.md) |
| `test_morph_smooth` and the smoothed driver cases | The smoothed interior against the line law, its equilibrium, the maximum principle, 2-D planes | The line law on straight lines; the spring residual | Equal to the line law on straight lines; equilibrium within 10 times the tolerance | [Smoothed Interior](smoothing.md) |

## Surface regression

Fourteen unit programs, one per piece of the level set and of the wall (two for the wall nodes), each against exact data, an oracle on the whole
grid or a Python emulation, at 1 and 8 threads and on 1 to 4 simulated ranks; each with the record of the deliberate
changes of the code it catches. See [Surface Regression](regression/index.md).

## Running the tests

```bash
ctest --test-dir build -L driver      # the driver cases and the refused runs
ctest --test-dir build -L unit        # the unit programs, at 1 and 8 threads, and their comparisons
ctest --test-dir build -j 4           # everything: 113 tests in an OpenMP build
```

A driver case can also be run by hand, as in the [Quick Start](../getting-started/quick-start.md); `verify.py` prints
one `PASS` or `FAIL` line per check and exits with 1 on a failure.

!!! note "Measured on two machines"
    The numbers of the README of MORPH, which these pages keep, were measured with gfortran 12.2.1 (the driver cases)
    and gfortran 13.3 on aarch64 (the level-set pieces). The suite was run again for these pages with gfortran 13.3 on
    x86_64, `-O3 -march=native -flto`, OpenMP: 111 tests of 111 passed; the driver cases' largest GCL residuals differ
    from gfortran 12.2.1's by up to 4 % ([Driver Cases](driver.md)).
