# User Guide

How to prepare, configure and run a case of the MORPH driver, `bin/MORPH`. The driver reads `input.ini` and a mesh,
moves the mesh with one call of the library (`Morph_Run`) and writes what it is shown after each step. If you are new
to MORPH, start from [Getting Started](../getting-started/index.md); if you embed MORPH in a solver, the driver is not
involved: see [Using MORPH as a Library](../development/library.md).

<div class="grid cards" markdown>

-   :material-folder-outline:{ .lg .middle } __Prepare a Case__

    ---

    The case directory, and the mesh: PLOT3D or Tecplot, hexahedra, the 2-D convention.

    [:octicons-arrow-right-24: Case directory](case-directory.md) · [The mesh](mesh.md)

-   :material-tune:{ .lg .middle } __Configure__

    ---

    `input.ini`: its sections and checks, the motion laws, the receding face and its smoothed interior, the output.

    [:octicons-arrow-right-24: Input file](input.md) · [Motion laws](motion-laws.md) ·
    [Receding face](nodeshift.md) · [Output](output.md)

-   :material-play-circle-outline:{ .lg .middle } __Run__

    ---

    Launching the driver and its exit statuses, OpenMP threads, the screen output.

    [:octicons-arrow-right-24: Run a case](run-a-case.md) · [Parallel execution](parallel.md) · [The log](log.md)

-   :material-book-open-variant:{ .lg .middle } __Reference__

    ---

    Every key of `input.ini`, the records of the MORPH boundary-condition file, the status codes and the events.

    [:octicons-arrow-right-24: Parameter registry](reference/registry.md) ·
    [Boundary-condition records](reference/boundary-conditions.md) · [Status codes and events](reference/status-codes.md)

</div>
