# Developer Guide

This section is for developers who change, extend or embed MORPH: repository layout and modules, the library's
interface, how it talks to ranks and threads, the tests, the procedure for a change, the compilers, and where the code
is going.

<div class="grid cards" markdown>

-   :material-file-tree:{ .lg .middle } __Code Structure__

    ---

    Repository layout, library and driver modules, dependencies, call order, data types

    [:octicons-arrow-right-24: Code structure](structure.md)

-   :material-puzzle-outline:{ .lg .middle } __Using MORPH as a Library__

    ---

    Linking, block-by-block calls, the domain and the one-call run, the observer, the `given` law, the facade

    [:octicons-arrow-right-24: Using MORPH as a library](library.md)

-   :material-lan:{ .lg .middle } __Ranks and Threads__

    ---

    The exchange the caller implements, the simulated ranks of the tests, OpenMP and reproducibility

    [:octicons-arrow-right-24: Ranks and threads](parallel.md)

-   :material-test-tube:{ .lg .middle } __Testing__

    ---

    The ctest suite, its labels, the unit programs, the guards, the CI, adding a test

    [:octicons-arrow-right-24: Testing](testing.md)

-   :material-source-branch:{ .lg .middle } __Contributing__

    ---

    Workflow, the rules of the library, conventions, adding a motion law or an input key, documentation

    [:octicons-arrow-right-24: Contributing](contributing.md)

-   :material-chip:{ .lg .middle } __Compilers__

    ---

    gfortran, fused multiply-adds and the exact round trip; what fails with ifx and why

    [:octicons-arrow-right-24: Compilers](compilers.md)

-   :material-map-marker-path:{ .lg .middle } __Origin and Roadmap__

    ---

    Where MORPH comes from, the decisions behind it, and the open work

    [:octicons-arrow-right-24: Origin and roadmap](roadmap.md)

</div>
