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

What the test checks, 261 checks in all:

| Group | Checks |
|---|---|
| a flat wall | a strip between two mirror planes, four calls of $0.7\,h$: $\phi$ is linear, so the nodes are on the line $y = 1/2 - D$ at their $x$ but for roundings, each call is 3 sub-steps with the fraction 1 and no event, $D$ is the sum of the displacements to the bit, the volume swept is $D$ times the width and the fluid gained $D + (1 - f)\,h^2$; no node goes back, no fill falls back, the fields of the start alone are freed |
| a call cut otherwise | a round port with the displacement $d\,(1 + \cos\theta / 4)$ by side: three calls of $2d$ against six of $d$ give the same bits in every field, node and sum of volumes, on a band that has gained blocks; $D$ is the sum of each one's displacements in call order |
| the events | two ports whose fluids join (`FRONTS_MERGE`); an island of propellant that burns out (`PATCH_CONSUMED`, face 0), its blocks switched off in the same sub-step, and the call after it, which runs all its sub-steps with the event still in the list; half an island on a symmetry plane, whose two ends finish (`PATCH_CONSUMED` with the wall segment of its first end, count 2); a grain with a held corner, whose first span collapses (`SPAN_BLOCKEDGE` with the wall segment of the span's first side, not the side's own number); a strip $7h/4$ above its casing, its wall numbered backward, whose nodes all reach the casing in one sub-step (`FACE_INERT` with count 16 and the wall segment of its first side, 16), and the call after it, which runs its 3 sub-steps with no new event; each with its stroke, its count, the fraction applied and the regression left ready |
| the start's stroke | the strip started with $t_0 = 2.5\,h$, four calls of $0.7\,h$ with `material_at`: after each of the first three the start's fields are there and $\phi = \phi_0 + D$ at every node to the bit; the fourth, whose second sub-step ends beyond $t_0$, frees them; the nodes are on $y = 1/2 - D$ and the volumes are the flat wall's, all through; a fifth call needs no `material_at`, nor a sixth with `t0` raised to $100\,h$: the start does not come back. With $t_0 = h$ and calls of $h/2$ in 2 sub-steps, $D = t_0$ to the bit at the end of the second call, whose last sub-step is still of the start |
| a displacement that varies along the wall, in the start | the strip with the displacement $a + b\,x$ at the middle of each wall segment ($a = 1/64$, $b = 1/128$: $0.38\,h$ to $0.62\,h$ a call, every value dyadic) and $t_0 = 2.5\,h$: after each of the four calls of the start $\phi = \phi_0 + c\,(a + b\,x)$ at every node to the bit, $x$ that of the nearest point of the wall; the wall nodes are on the line $y = 1/2 - c\,(a + b\,x)$ within $10^{-15}$; the volume swept is that of its rule on the exact lines |
| a displacement that jumps along the wall, in the start | the round port with $t_0 = 2\,h$, half its sides asked $0.5\,h$ a call and half none, of one material, so that nothing marks the two jumps: the four calls of the start pass with the fraction 1 and no event, and after each $\phi - \phi_0$ is at every node no less than 0 and no more than the largest displacement asked so far, within $10^{-15}$, and reaches both. The slopes of the displacement along the wall are limited ([Speed in the Band](velocity.md)): no propellant comes back before the sides that do not burn, and the front does not pass the stroke of the sides that do |
| round and sharp walls in the start | a round port with $t_0 = 2\,h$: after each of the four calls of the start every node is at the distance $D$ from the 64 sides of the wall within $10^{-15}$; the strip with its right end on an inert plane that leans away from it (the propellant's wedge there is 126.87 degrees) and $t_0 = 2\,h$: the front turns round the wall's end on an arc and meets the plane at 90 degrees, every node at the distance $D$ from the wall and the end on the plane at $(1/2 + 3D/5,\ 1/2 - 4D/5)$, within $10^{-15}$; an island with $t_0 = 4\,h$: gone in the first sub-step whose $D$ is past its inradius, with its event, the start's fields still there; a grain under its casing with $t_0 = 2\,h$: every node at the distance $D$ from the wall within $10^{-15}$, the two anchors on the crests where the offsets of their sides meet and the two ends at their places on the casing within $10^{-14}$ |
| the chain made in the test | after every call the active blocks, $\phi$, $\phi_{P0}$, $\phi_I$, the wall nodes, $D$, the sums and counts, the events and the fraction are those of `Morph_Regression_Advance`, bit for bit, on the 15 cases of the first table below and, with a start's stroke, on the 6 of the second, where the test computes the start's field and gives the wall nodes its own field at a point |
| the fins | half a fin on its mirror plane, whose flank burns twice as fast as the rest: `FIN_CONSUMED` that stops, its count, face (the wall segment of the flank's first side) and stroke, in the call and at the fraction derived by hand, then again in the first sub-step of each call after it; whole teeth tapered by 2 and by 2.5 degrees (the second no event at `fin_angle` 2 degrees, the event at 3), a slab above the strip (its long sides, before the island burns) and a tooth whose flanks meet at a point (the event in the first sub-step); a `fin_angle` of 0 and one of $\pi/4$ accepted, one above, a NaN and infinite refused |
| the contacts | two ports of 8 sides, a vertex of each toward the other, the second at a tenth of the first's displacement: joined, one event, read on what remains to be burnt; a slab whose faces, at 6 degrees at the start, burn so as to meet all at once: `FRONTS_MERGE`, no group left out, on 2 to 4 simulated ranks too; a pointed tooth of 2.5 degrees whose axis is 42.5 degrees from the grid, four calls of 0.7 h: no event, its false groups counted in `nfalse`, on one rank and on 2 to 4 simulated ranks with the bits of one rank; `nfalse` compared in the two calls and across the ranks of every case |
| the refusals | each refusal by its own message, the regression untouched; a value at 0, infinite and a NaN where one must be finite and positive; the two bounds of the reinitialisation's iterations in the band, each with a value only it rejects; a start's stroke negative, infinite and a NaN; `material_at` not given where the first sub-step of the call is of the start, also where it ends at $t_0$ to the bit; a wall node made a NaN from outside: the speed from the wall refuses it in the first sub-step, and the call returns that status, the regression ready and untouched |
| the limits that pass | no displacement (fraction 1, nothing moves); the least displacement above 0; an off margin equal to $M h$; a $\beta$ of 0; without `material_at`, no displacement with a start's stroke, and a first sub-step that ends beyond $t_0$ |
| a failure in a sub-step | a wall node within 3 nodes of each of the grid's four edges, and from the first sub-step; a block just activated beyond the end of a casing: the status, the fraction applied by the sub-steps before, the regression not ready and the next call refused |
| the exchange | an exchange that fails at each of its calls in turn in a call of one sub-step: its status and the fraction 0; the regression ready and untouched, the start's fields still there, where it failed before the step, else not ready; one call past the last, the bits of the reference; in a call of two sub-steps, the last call of each kind: the fraction 1/2; the calls of that call counted against those of two calls of one sub-step; the same in sub-steps of the start |
| the ranks | 2 to 4 simulated ranks (block $b$ on rank $5b \bmod \min(n, 3)$: with 4 ranks the last has no block), on the port and on the island through its event: a negative displacement on the last rank alone refused by all (its message there, its code and rank elsewhere); ranks that ask different displacements all refused; then each rank's blocks, the nodes, $D$, the sums, the events and the fractions with the bits of one rank; the same on the port in a start, where a material that no segment has, given at $x > 0$, makes the start's field fall back: the fallbacks are those of one rank; a start's field refused on one rank alone is refused by all |
| the facade | a module of the test that uses nothing of MORPH but `Morph_API`: a round port of 32 sides started, moved by $0.5\,h$, its state packed, the regression freed, unpacked and moved again ($D = h$ on every segment); it compiles only where the facade exports what a caller of the regression needs |

## Results

Measured with gfortran 13.3.0 on x86_64 (`-O2`, OpenMP): the 261 checks pass at 1 and 8 threads with the same
output; built without OpenMP, 198 pass, the simulated ranks skipped.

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
| the strip through a start of $2.5\,h$ | the flat wall's lines and volumes; $\phi = \phi_0 + D$ to the bit in the start | as expected |
| the strip with the displacement $a + b\,x$, in the start | the nodes on $y = 1/2 - c\,(a + b\,x)$ | to the bit in the start; off by $8.0 \times 10^{-3}\,h$ after the call that follows it |
| the port in a start of $2\,h$ | every node at the distance $D$ from the 64 sides of the wall | off by at most $7.2 \times 10^{-16}\,h$ in the four calls of the start; off by $8.3 \times 10^{-3}\,h$ and $9.2 \times 10^{-3}\,h$ after the two that follow |
| the strip with an obtuse end, in a start of $2\,h$ | every node at the distance $D$ from the wall; the end at $(1/2 + 3D/5,\ 1/2 - 4D/5)$ | off by at most $2.9 \times 10^{-15}\,h$ and $3.6 \times 10^{-15}\,h$ |
| the island in a start of $4\,h$ | gone in the 13th sub-step ($D = 3.03\,h$), the first past its inradius $2.942\,h$ | as expected: in call 5, fraction 1/3 |
| the strip $7h/4$ above its casing | every node inert in the first sub-step that ends with the front past the casing, the 8th, at $D = 8 \times 0.7\,h/3 = 1.8667\,h$: call 3, fraction 2/3 | at $1.8667\,h$, in call 3, fraction 0.6667 |
| the grain in a start of $2\,h$ | every node at the distance $D$ from the wall, the anchors at $(\mp(1/2 - D),\ 3/8 + D)$, the ends at $(\mp(1/2 - D),\ 3/4)$ | to the bit |
| two ports of 8 sides, the second at a tenth of the first's displacement | joined at $8.73\,h$ of the first's stroke for the arcs about their two vertices; the event between $7.34\,h$ and $10.35\,h$ | at $9.1000\,h$, in call 13, fraction 1.0000 |
| a slab $8\,h$ thick whose faces, at 6 degrees at the start, burn to parallel | closed after 8 calls for the exact faces; the event between 6.1 and 9.7 | after 7.3333 calls |
| a pointed tooth of 2.5 degrees, its axis at 42.5 degrees to the grid | no event | none in 4 calls; 4 groups judged no contact |

In the start the wall nodes read the start's field itself. After it they read the bicubic of the grid's values, and
the speed of the front is read from the sides of the wall ([Speed in the Band](velocity.md)): the offsets after the
start, of the port and of the strip with the displacement $a + b\,x$, measure those.

The chain made in the test agrees with the module bit for bit after every call:

| Case | Calls | Sub-steps | Reinitialisations | Active blocks | Events |
|---|---|---|---|---|---|
| the port | 5 | 20 | 0 | 20, then 32 | 0 |
| the port reinitialised | 3 | 12 | 12 | 20, then 29 | 0 |
| the port half still | 4 | 12 | 1 | 20, then 28 | 0 |
| the port under a casing | 5 | 20 | 0 | 20, then 32 | 0 |
| the strip, normals of length 2 | 12 | 48 | 0 | 32, then 32 | 0 |
| the strip of unequal sides | 4 | 12 | 2 | 32, then 32 | 0 |
| the island | 4 | 11 | 0 | 40, then 32 | 1 |
| half an island | 4 | 10 | 3 | 35, then 35 | 1 |
| half an island under a casing | 4 | 10 | 3 | 35, then 35 | 1 |
| the grain | 10 | 30 | 6 | 31, then 22 | 1 |
| the grain on a plane | 10 | 30 | 6 | 31, then 22 | 1 |
| half the grain | 11 | 33 | 0 | 28, then 23 | 1 |
| the strip on its casing | 3 | 7 | 0 | 32, then 32 | 1 |
| half the fin | 4 | 11 | 0 | 34, then 35 | 1 |
| the slab with a face at 6 degrees | 8 | 22 | 16 | 33, then 28 | 2 |

The port reinitialised has a threshold of $10^{-9}$, so that every sub-step reinitialises and compares the fluid a
second time. The port half still has half its sides asked no displacement: the displacement asked jumps between two
sides of the wall. The strip with normals of length 2 has its band move through blocks whose $\phi_I$ needs the
planes' normals made unit. The strip of unequal sides has wall sides of $2\,h$ and $6\,h$ in turn and a displacement
that steepens along it: over its sub-steps the bounds hold the speed at 2653 readings of a node, counted in the
test's chain with a second extension without the bounds. The grain is run with its casing, with an inert plane in
the casing's place, and as its half with a casing and a mirror plane; half an island also under a casing, where the
plane's mirror flag decides whether its ends finish. The strip on its casing has its wall numbered backward and a
displacement that varies by side, through its first `FACE_INERT`. Half the fin burns on its mirror plane, through
its `FIN_CONSUMED`. The slab has its upper face at 6 degrees to the lower one and a displacement that turns it
parallel: it closes through one `FRONTS_MERGE`, and its thin end burns out on the plane.

With a start's stroke:

| Case | Calls | Sub-steps | Reinitialisations | Active blocks | Events | Fallbacks of the start's field |
|---|---|---|---|---|---|---|
| the port, a start of $2\,h$ | 5 | 20 | 0 | 27, then 32 | 0 | 0 |
| the port, a start of $2\,h$, a material no segment has | 3 | 12 | 0 | 27, then 29 | 0 | 5936 |
| the strip of two materials, a start of $2\,h$ | 5 | 15 | 0 | 32, then 32 | 0 | 0 |
| the island, a start of $4\,h$ | 5 | 14 | 0 | 42, then 42 | 1 | 0 |
| half an island under a casing, a start of $4\,h$ | 4 | 11 | 0 | 39, then 39 | 1 | 0 |
| the grain, a start of $2\,h$ | 6 | 18 | 0 | 32, then 30 | 0 | 0 |

The port runs through the end of the start inside a call. With a material function that gives, at $x > 0$, a
material that no segment of the wall has, the start's field falls back there, and the test counts the fallbacks the
module counts. The strip of two materials has a material function that changes $3\,h$ past the wall's own change:
the places between take the $D$ of their material from its nearest segment back along the wall, not from the nearest
segment. The island and the half island under a casing reach their events in the start; the grain keeps its held
corner.

The failing exchange counts the collective calls of a call of one sub-step on the port: 38 allgathers, 11 swaps and
4 ordered sums, of which 5 allgathers and 1 swap come before the step (the verdict at entry and the first
front). The 6 failures before the step leave the regression ready and untouched, the 47 others not ready. A
call of two sub-steps makes 71, 21 and 8: those of two calls of one sub-step less one verdict and one front,
since the front of the end of a sub-step is kept for the next.

A call of one sub-step of the start makes 16 allgathers, 4 swaps and 2 ordered sums. Only the verdict at entry
comes before the start's field: its failure leaves the regression ready and untouched, the 21 others not ready. A
call of two sub-steps of the start makes 31, 8 and 4: those of two calls of one less one verdict.

## Strength of the test

The test catches 165 of 172 deliberate changes of the module (3 of them of the faces that become inert and of the
fraction a caller of the facade reads), 9 of the 10 of the fins in the start and in the sub-step, 9 of the 10 of the
contacts in the sub-step, the 2 of the state for a restart that the facade's checks read, and the 5 of the lines by
which the wall nodes read a field given at a point (`Morph_LS_Nodes`):

| Changes | Caught | by a failed check | by a crash | by the time limit | Not caught |
|---|---|---|---|---|---|
| 172 of the module | 165 | 151 | 12 | 2 | 7 |
| 10 of the fins: the start and the sub-step | 9 | 9 | 0 | 0 | 1 |
| 2 of the state for a restart | 2 | 2 | 0 | 0 | 0 |
| 10 of the contacts in the sub-step (4 of them its three lines before the call of the contacts, each dropped, and the limiter of the slopes it passes switched off) | 9 | 9 | 0 | 0 | 1 |
| 5 of the field in the wall nodes | 5 | 5 | 0 | 0 | 0 |

- **A failed check**: among them each refusal removed but that of a call without `material_at` (a crash, below),
  each piece of the sub-step dropped or given another argument, the fluid compared after the band instead of before,
  the second comparison across the reinitialisation skipped, the fields of the blocks just activated left unset, and
  the regression left ready after a failure; of the faces that become inert, their flags at the start of the
  sub-step lost, or the flags at its end passed in their place; through the facade, the fraction of a call not
  given, the state packed with another version, and $D$ not read back by the unpack. Of the speed: the displacements
  asked taken by side in place of by wall segment, scaled by the sub-step, or given to the wall as a sub-step's; the
  closed chains taken as open and the open as closed; the slopes dropped; the values and the slopes, or the two
  bounds, exchanged; the bounds not given to the extension, both or either, or exchanged there; and the status of
  the speed from the wall not checked. Of the start: which sub-steps are of it (none, or the bound on $D$ taken
  strictly, on the least $D$ or on the whole call), the $D$ and the slopes given to its field, the slopes taken
  without their limit, the code of the field's verdict lost, its fallbacks not summed, the fluid not compared, and
  the field at a point given to the nodes with another material, or not given.
- **A crash**: $\phi_{P0}$ or $\phi_I$ left on the old set of blocks when the band changes it (the program then
  writes outside the array); of the start, the changes after which a sub-step of the start is made in a call without
  `material_at` (a function that is not there is called) or the start's fields are read after they were freed; the
  initial front given to the nodes' field in place of the extended front (the extended front's tree then names
  segments the initial front does not have). Whether a change that writes or reads outside an array ends in a crash
  or in a failed check depends on the layout of the memory: on the compiler, on the code built around it and on the
  run.
- **The time limit**: the ranks that ask different displacements no longer refused (they make different numbers of
  sub-steps and wait for each other), and the verdict of the start's field not shared (the rank that refuses returns,
  the others wait for it).
- **Not caught**, 7 changes that pass the test:
    - the extended front given to the nodes' field for $D$ in place of the initial front: at the obtuse end the
      nearest segment is then one of the extension, and the change reads the material of a segment the wall does
      not have. What it finds there lets the test pass at these flags; a build with the bounds checked stops there;
    - the two sums of the nodes back to solid, in a sub-step and in the regression: no case sends a node back. The
      step cannot (with $V \le 0$ every stage adds a term that is not negative), and a search outside the suite, over
      68 round ports of 2 to 6 cells of radius reinitialised at each of 40 sub-steps, found none;
    - any new event stopping the call, instead of those that stop: every event the pieces give today stops;
    - the tree of the initial front given to the nodes' field in place of the extended front's: at a point on the
      propellant's side of the bodies the nearest point of the extended front is on the wall itself, where the two
      trees agree;
    - the eikonal error set to 0 in a sub-step of the start, where it is left as it was: no sub-step of the start
      follows an ordinary one, so it is still the 0 of the start;
    - the fallbacks of the start's field summed with the ranks' codes: the codes are 0 where the verdict passes.
- **Not caught**, of the fins: the start's refusal of a wall whose pairs it could not make, dropped: the pairs are made from a wall the start has already accepted, and no input reaches that refusal.
- **Not caught**, of the contacts: the return after the call of the slopes in the sub-step made a comment: the
  slopes refuse only a size other than the front's or a value that is not finite, and the check of the fins refuses
  a displacement that is not finite, on the same values, before them, so no state of the sub-step reaches that
  refusal.

227 of the 261 checks fail under at least one change. Of the 34 others, 33 are the starts of the cases and the
test's own reading of the chains from the places, before any call, and one counts, in the test's own chain, the
readings of a node that the bounds hold on the strip of unequal sides: no change of this module can fail them.

## Assessment

The sub-steps are pinned on a flat wall to the rounding, through each kind of event the pieces give, and against the
same chain written a second time in the test, bit for bit after every call on 21 cases, 6 of them with a start's
stroke. In the start the wall nodes are pinned to the rounding against the geometry: on a flat wall, with one
displacement and with one that varies along it, on a round port, at an obtuse end on a body and on a grain with its
crests; where the displacement jumps from one side to the next, the start's field is held between the least and the
largest displacement asked. The refusals, the failures in mid call, the failing exchange, the simulated ranks, the
faces that reach a casing, the fins, the contacts and the regression through the facade alone each have their cases,
and every deliberate change of the module but seven explained ones is caught, and every one of the fins' and of the
contacts' in the start and the sub-step but one refusal of each, which no input reaches. What the program does not
verify: the chain against an independent emulation of the whole of it (the composition in the test shares the
kernels with the module); how well the speed read from the sides of the wall follows a displacement that varies
along it, which is measured apart in a Python emulation ([Speed in the Band](velocity.md)) and here only by the
consistency between two ways of cutting a call and the one measure above ($8.0 \times 10^{-3}\,h$ from the line
after one call); how far the wall nodes move where the start ends and they pass from the start's field to the
bicubic of the grid's values, beyond the measure on the port.
