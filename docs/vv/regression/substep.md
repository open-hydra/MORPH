# Regression Sub-Steps

The unit program `test_morph_regression_advance`
([`test/unit/test_morph_regression_advance.f90`](https://github.com/open-hydra/MORPH/blob/main/test/unit/test_morph_regression_advance.f90))
verifies the sub-steps of the regression ([Regression Sub-Steps](../../theory/regression/substep.md)): a call cut into
sub-steps, the events that stop it, the chain of the pieces, its refusals and its failures. ctest runs it at 1 and at 8
threads (`unit_test_morph_regression_advance_omp1`, `unit_test_morph_regression_advance_omp8`, each stopped after
300 s) and compares the two outputs byte for byte (`unit_test_morph_regression_advance_threads_identical`), all three
with the label `unit`:

```bash
ctest --test-dir build -R test_morph_regression_advance
```

## Setup

The grid has 64 $\times$ 48 nodes, 8 $\times$ 6 blocks of 8 $\times$ 8, spacing $h = 1/32$, first node $(-1, -1/2)$.
The band is $M = 10$ cells wide, with the off margin $14\,h$, and a reinitialisation makes 2 iterations; the other
parameters are the defaults. Expected values are written from the geometry, not from the kernels. Where the level set
is not exact (round fronts, islands of a few cells) an event is expected within bounds written from the geometry and
from the length of a sub-step, and the page says which of them are not derived.

The chain is also made a second time in the test, from the public routines of the pieces in the order of the module's
header, on the test's own copies of the fields and of the wall nodes. It takes nothing from the regression but the
start: it finds the wall segment of each side from the places, computes $\phi_{P0}$ and $\phi_I$ again on every block
of each new set (where the module moves them and computes only the blocks just activated), and composes $\psi$ by its
formula. This checks the order and the arguments of the composition, not the kernels, which share their code with the
module and have their own pages.

An exchange of one rank that fails at a chosen call of each kind (allgather, swap, ordered sum) tests the returns
after the collective calls; the simulated ranks are OpenMP threads ([Ranks and Threads](../../development/parallel.md)).

What the test checks, 125 checks in all:

| Group | Checks |
|---|---|
| a flat wall | a strip between two mirror planes, four calls of $0.7\,h$: $\phi$ is linear, so the nodes are on the line $y = 1/2 - D$ at their $x$ but for roundings, each call is 3 sub-steps with the fraction 1 and no event, $D$ is the sum of the displacements to the bit, the volume swept is $D$ times the width and the fluid gained $D + (1 - f)\,h^2$; no node goes back, no fill falls back, the fields of the start alone are freed |
| a call cut otherwise | a round port with the displacement $d\,(1 + \cos\theta / 4)$ by side: three calls of $2d$ against six of $d$ give the same bits in every field, node and sum of volumes, on a band that has gained blocks; $D$ is the sum of each one's displacements in call order |
| the events | two ports whose fluids join (`FRONTS_MERGE`); an island of propellant that burns out (`PATCH_CONSUMED`, face 0), its blocks switched off in the same sub-step, and the call after it, which runs all its sub-steps with the event still in the list; half an island on a symmetry plane, whose two ends finish (`PATCH_CONSUMED` with the wall segment of its first end, count 2); a grain with a held corner, whose first span collapses (`SPAN_BLOCKEDGE` with the wall segment of the span's first side, not the side's own number); each with its stroke, its count, the fraction applied and the regression left ready |
| the chain made in the test | after every call the active blocks, $\phi$, $\phi_{P0}$, $\phi_I$, the wall nodes, $D$, the sums and counts, the events and the fraction are those of `Morph_Regression_Advance`, bit for bit, on the 11 cases of the table below |
| the refusals | each refusal by its own message, the regression untouched; a value at 0, infinite and a NaN where one must be finite and positive; the two bounds of the reinitialisation's iterations in the band, each with a value only it rejects |
| the limits that pass | no displacement (fraction 1, nothing moves); the least displacement above 0; an off margin equal to $M h$; a $\beta$ of 0 |
| a failure in a sub-step | a wall node within 3 nodes of each of the grid's four edges, and from the first sub-step; a block just activated beyond the end of a casing: the status, the fraction applied by the sub-steps before, the regression not ready and the next call refused |
| the exchange | an exchange that fails at each of its calls in turn in a call of one sub-step: its status and the fraction 0; the regression ready and untouched, the start's fields still there, where it failed before the step, else not ready; one call past the last, the bits of the reference; in a call of two sub-steps, the last call of each kind: the fraction 1/2; the calls of that call counted against those of two calls of one sub-step |
| the ranks | 2 to 4 simulated ranks (block $b$ on rank $5b \bmod \min(n, 3)$: with 4 ranks the last has no block), on the port and on the island through its event: a negative displacement on the last rank alone refused by all (its message there, its code and rank elsewhere); ranks that ask different displacements all refused; then each rank's blocks, the nodes, $D$, the sums, the events and the fractions with the bits of one rank |

## Results

Measured with gfortran 13.3.0 on x86_64 (`-O2`, OpenMP): the 125 checks pass at 1 and 8 threads with the same output; built without
OpenMP, 107 pass, the simulated ranks skipped.

| Case | Expected | Measured |
|---|---|---|
| the strip after four calls | the nodes on $y = 1/2 - D$ at their $x$ | off the line by at most $5.55 \times 10^{-17}$, along it by $8.91 \times 10^{-35}$ |
| the strip's volumes | swept $D\,W$, fluid $D\,W + (1 - f)\,h^2$ | off by $1.39 \times 10^{-17}$ and $-1.39 \times 10^{-17}$ |
| the port cut in three calls or in six | the same bits | the same bits; active blocks 20 at the start, 28 after |
| two ports of radius 0.15, centres 0.6 apart | joined at $4.8\,h$ of stroke for the circles; the event between $3.99\,h$ and $5.84\,h$ | at $4.9000\,h$, in call 7, fraction 1.0000 |
| an island, a 16-gon of radius $3\,h$ | gone at its inradius, $2.94\,h$, within a cell (not derived) | at $3.0333\,h$, in call 5, fraction 0.3333; active blocks 40, then 32 |
| half an island of radius $3\,h$ on a symmetry plane | its ends finished at $2.94\,h$, within a cell (not derived) | at $2.8000\,h$, in call 4 |
| the grain's held corner | the span under a quarter of its length at $9\,h$, within half a cell (not derived) | at $9.1000\,h$, in call 13, face 28 |
| a strip $6\,h$ above the grid's lower edge, asked $5\,h$ | fails in sub-step 11 of 17, the fraction 10/17 | as expected |

The chain made in the test agrees with the module bit for bit after every call:

| Case | Calls | Sub-steps | Reinitialisations | Active blocks | Events |
|---|---|---|---|---|---|
| the port | 5 | 20 | 0 | 20, then 32 | 0 |
| the port reinitialised | 3 | 12 | 12 | 20, then 29 | 0 |
| the port half still | 4 | 12 | 1 | 20, then 28 | 0 |
| the port under a casing | 5 | 20 | 0 | 20, then 32 | 0 |
| the strip, normals of length 2 | 12 | 48 | 0 | 32, then 32 | 0 |
| the island | 4 | 11 | 0 | 40, then 32 | 1 |
| half an island | 4 | 10 | 3 | 35, then 35 | 1 |
| half an island under a casing | 4 | 10 | 3 | 35, then 35 | 1 |
| the grain | 11 | 33 | 7 | 31, then 20 | 1 |
| the grain on a plane | 11 | 33 | 7 | 31, then 20 | 1 |
| half the grain | 11 | 33 | 0 | 28, then 24 | 1 |

The port reinitialised has a threshold of $10^{-9}$, so that every sub-step reinitialises and compares the fluid a
second time. The port half still has half its sides asked no displacement: the speed rebuilt across the jump goes
below 0 beside the still sides, and is cut. The strip with normals of length 2 has its band move through blocks whose
$\phi_I$ needs the planes' normals made unit. The grain is run with its casing, with an inert plane in the casing's
place, and as its half with a casing and a mirror plane; half an island also under a casing, where the plane's mirror
flag decides whether its ends finish.

The failing exchange counts the collective calls of a call of one sub-step on the port: 38 allgathers, 11 swaps and
4 ordered sums, of which 5 allgathers and 1 swap come before the step (the verdict at entry and the first
front). The 6 failures before the step leave the regression ready and untouched, the 47 others not ready. A
call of two sub-steps makes 71, 21 and 8: those of two calls of one sub-step less one verdict and one front,
since the front of the end of a sub-step is kept for the next.

## Strength of the test

The test catches 116 of 119 deliberate changes of the module:

| Changes | Caught | by a failed check | by a crash | by the time limit | Not caught |
|---|---|---|---|---|---|
| 119 | 116 | 113 | 2 | 1 | 3 |

- **A failed check**: among them each refusal removed, each piece of the sub-step dropped or given another argument,
  the fluid compared after the band instead of before, the second comparison across the reinitialisation skipped,
  the fields of the blocks just activated left unset, and the regression left ready after a failure.
- **A crash**: $\phi_{P0}$ or $\phi_I$ left on the old set of blocks when the band changes it: the program then
  writes outside the array. Whether such a change ends in a crash or in a failed check depends on the layout of the
  memory, so on the compiler.
- **The time limit**: the ranks that ask different displacements no longer refused: they make different numbers of
  sub-steps and wait for each other.
- **Not caught**, 3 changes that pass the test:
    - the two sums of the nodes back to solid, in a sub-step and in the regression: no case sends a node back. The
      step cannot (with $V \le 0$ every stage adds a term that is not negative), and a search outside the suite, over
      68 round ports of 2 to 6 cells of radius reinitialised at each of 40 sub-steps, found none;
    - any new event stopping the call, instead of those that stop: every event the pieces give today stops.

106 of the 125 checks fail under at least one change. The 19 others are the starts of the cases and the test's own
reading of the chains from the places, before any call: no change of this module can fail them.

## Assessment

The sub-steps are pinned on a flat wall to the rounding, through each kind of event the pieces give, and against the
same chain written a second time in the test, bit for bit after every call on 11 cases; the refusals, the failures in
mid call, the failing exchange and the simulated ranks each have their cases, and every deliberate change of the module
but three explained ones is caught. What the program does not verify: the chain against an independent emulation of
the whole of it (the composition in the test shares the kernels with the module); how well the speed taken from the
nearest wall side follows a displacement that varies along the wall, beyond the consistency between two ways of
cutting a call; the sub-steps of the start's stroke, which are not written.
