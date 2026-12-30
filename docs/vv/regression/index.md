# Surface Regression

Each piece of the surface regression ([Surface Regression](../../theory/regression/index.md) in the theory) is verified
on its own by a unit program of the `unit` label, at 1 and 8 threads, and most of them on 1 to 4 simulated ranks. This
page says how they verify, and sums up what each one establishes; the pages that follow give the cases and the
numbers.

```bash
ctest --test-dir build -R 'test_morph_(ls|regression)'
```

## How the pieces are verified

| Means | What it gives |
|-------|---------------|
| **Exact data** | Grids of spacing $h = 1/32$ (or other powers of 2) with power-of-two origins and slopes, dyadic coordinates and values: every operation of a check is exact, so the check is exact in any build, with or without fused multiply-adds |
| **Closed forms** | A plane front moves by $\Delta t$; a cubic profile by $p(x + \Delta t)$, which only a third-order step gives; the bicubic reproduces the monomials $x^p y^q$, $p, q \le 2$; areas of triangles by hand |
| **Oracles in the tests** | The whole grid against its blocks; an oracle written in the test on the whole grid, which gives each block the ghosts it reads and calls the public kernels, against the band; the brute force against the tree of boxes; a labelling of the nodes against the topological counts |
| **Python emulations** | An emulation of the same formulas in the same order of operations: the Fortran, built without fused multiply-adds (`-ffp-contract=off`), gives the emulation's bits, on grids of 240 × 240 nodes, on the burn-back of grains and stars, on random fields. The emulations are not part of the repository: their results are recorded on these pages |
| **Ranks and threads** | 1 to 4 ranks simulated in one process (`morph_exchange_sim_t`), split as a checkerboard, in halves, scattered, with a rank that has no block: the bits of one rank; 1 and 8 threads: the same output, byte for byte |
| **Refusals** | Each refusal with an input that no later refusal rejects, its code and message, the outputs untouched; an exchange that fails at each of its calls in turn; a refusal on one rank taken by all |
| **Deliberate changes** | The code is changed on purpose, one change at a time ("mutants"), and the test run on each: every check must fail under at least one change, and every change must be caught, or explained |

Where a release build may fuse a multiply and an add, a test cannot pin the last bits: it compares the kernels with
themselves, or with a tolerance, and the bitwise comparison is the emulation's, in a build with `-ffp-contract=off`.
The measurements of these pages were made with gfortran 13.3 on aarch64, with the release flags, with
`-ffp-contract=off` and, for the later pieces, with the bounds checked. Those of the wall nodes were made with gfortran
13.3 on x86_64.

## Summary

| Program | Checks | Deliberate changes | Caught by the test | The others | Page |
|---------|--------|--------------------|--------------------|------------|------|
| `test_morph_ls` | 40 | 67 | 66 | 1 cannot change any result | [Level-Set Kernels](level-set.md) |
| `test_morph_ls_blocks` | 50 | 120 | 119 | 1 cannot change any result | [Grid of Blocks](blocks.md) |
| `test_morph_ls_band` | 62 | 72 | 72 (69 by a failed check, 2 by a crash, 1 by the time limit) | none | [Narrow Band](narrow-band.md) |
| `test_morph_ls_reinit_blocks` | 50 (37 without OpenMP) | 128 | 84 (77, 4 by a crash, 3 by the time limit); 124 with `test_morph_ls` | 4 cannot change any result | [Reinitialisation on Blocks](reinitialisation.md) |
| `test_morph_ls_distance` | 101 (88) | 140 | 131 (123, 8 by a crash) | 9 in the tree of boxes: which boxes are opened, and the margins of the pruning | [Front and Distance](front.md) |
| `test_morph_ls_velocity` | 119 (111) | 241: 86 of the slopes, the vertex rule and the extension, 46 of the limited slopes, 109 of the speed from a wall and of the bounds | of the 86: 84 (83, 1 by a crash); of the 46: all, each by a failed check; of the 109: 102 (100, 2 by a crash) and 6 races, each caught in 3 to 20 runs of 20 | 2 change only the order of operations, which the emulation catches; 1 writes outside an array, caught with the bounds checked | [Speed in the Band](velocity.md) |
| `test_morph_ls_fill` | 62 (53) | 209 | 203 (197, 6 by a crash) | 6 within the test's tolerances; the emulation catches them | [Fill of New Blocks](fill.md) |
| `test_morph_ls_band_follow` | 38 (28) | 72 | 69 (68, 1 by a crash) | 3 change no result | [Band That Follows the Front](band-follow.md) |
| `test_morph_ls_startup` | 77 (74) | 111: 75 of the two field routines, 36 of the field at a point | of the 72: 67, 67 and 66 in three rounds, 67 in a fourth; of the 75: 69 in a fifth; of the 36: 34 | races the test seldom shows, and changes of no effect | [Inert Field and Start-Up](startup.md) |
| `test_morph_ls_nodes`, `test_morph_ls_nodes_end` | 155, 131 | 564 | 494 (488, 5 by a crash, 1 by the time limit) | 70: the sub-steps' program catches 4; 66 pass the whole suite: the emulation catches 29 at the end of a wall, the node step's cross-check the 2 of the walk; the others equivalent, or of paths no case reaches | [Wall Nodes](wall-nodes.md) |
| `test_morph_ls_checks` | 233 (225) | 853 | 846 (817, 24 by a crash, 3 by the time limit, 2 by a failed check or a crash as the run goes) | 1 equivalent; 4 that survive at `-O2`: 3 caught by the build that initialises the locals, 1 only with the bounds checked; in the contacts 2 that pass | [Checks of a Sub-Step](checks.md) |
| `test_morph_regression_init` | 142 | 111, of the extension's direction, of what the start keeps and of the map's block vertices | 109 (104, 5 by a crash) | 2 that pass: 1 of no effect, 1 guard of arguments that a later step refuses; the rest of the start and of its wall: no changes recorded, bit for bit against an emulation | [Regression Start](start.md) |
| `test_morph_regression_advance` | 261 (198) | 199: 172 of the module, 10 of the fins in the start and the sub-step, 5 of the field in the wall nodes, 2 of the state for a restart, 10 of the contacts in the sub-step | 190 (176 by a failed check, 12 by a crash, 2 by the time limit) | 9 that pass: 2 of a path no case reaches, 4 of no effect, 1 caught with the bounds checked, 1 a refusal of the fins that no input reaches, 1 of the contacts: the return after the call of the slopes in the sub-step made a comment: the slopes refuse only a size other than the front's or a value that is not finite, and the check of the fins refuses a displacement that is not finite, on the same values, before them, so no state of the sub-step reaches that refusal | [Regression Sub-Steps](substep.md) |
| `test_morph_regression_state` | 80 (56) | 200 | 194 (187 by a failed check, 6 by a crash, 1 by the time limit) | 6 that pass, explained one by one on the page | [Restart State](state.md) |

The numbers in brackets in the second column are the checks of a build without OpenMP, which skips the simulated
ranks. A change caught "by the time limit" is one after which the ranks no longer make the same calls and wait for
each other: ctest stops such a test after 300 s.

## Assessment

Every piece of the regression is pinned to the bit where its arithmetic allows it, against references that do not
share its code: closed forms, oracles, brute force and independent emulations. Every piece gives the same bits for
any split of its blocks among ranks and any number of threads. The deliberate changes show that the tests see what
they claim to see: of the 3087 changes counted above, those the tests miss are explained one by one, as equivalent,
as an order of operations that only the emulations can pin, as a path no case reaches, as a guard of arguments that
a later step refuses, as a race the test seldom shows, or as a read outside an array that only a build with the
bounds checked stops. The sub-steps that chain the pieces are compared with the same chain written a second time in
their test; what these programs do not verify is that chain against an independent emulation of the whole of it. A
regression restarted from its state is compared with the run that was not interrupted, within one build.
