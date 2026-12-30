# Restart State

The unit program `test_morph_regression_state`
([`test/unit/test_morph_regression_state.f90`](https://github.com/open-hydra/MORPH/blob/main/test/unit/test_morph_regression_state.f90))
verifies the state of a regression for a restart ([Restart State](../../theory/regression/state.md)): a run packed
between two calls of `Morph_Regression_Advance`, unpacked and continued, against the run that was not interrupted;
the arrays of the state against the regression they were packed from; and the refusals of the two calls. ctest runs
it at 1 and at 8 threads (`unit_test_morph_regression_state_omp1`, `unit_test_morph_regression_state_omp8`, each
stopped after 300 s) and compares the two outputs byte for byte
(`unit_test_morph_regression_state_threads_identical`), all three with the label `unit`:

```bash
ctest --test-dir build -R test_morph_regression_state
```

## Setup

The grid has 64 $\times$ 48 nodes, 8 $\times$ 6 blocks of 8 $\times$ 8, spacing $h = 1/32$, first node $(-1, -1/2)$.
The band is $M = 10$ cells wide, with the off margin $14\,h$, and a reinitialisation makes 2 iterations; the other
parameters are the defaults. Five scenes are started and advanced by calls that each ask a displacement by wall
side, and the state is packed after the start and after every call:

| Scene | The wall and the bodies | The start's stroke | The displacement by side, the calls | What the caller changes |
|---|---|---|---|---|
| the port in a start | a round port of 64 sides, centre $(0, 0.2)$, radius 0.2; `material_at` gives a second material at $x > 0$, which no wall segment has: the start's field falls back there | $t_0 = 2\,h$ | $0.4\,h\,(1 + \cos\theta / 4)$; 8 calls | $M$ from 10 to 12, after call 1 |
| the island | a flat wall of 16 sides on $y = 0$ between two mirror planes at $x = \pm 1/2$, and an island of propellant of 16 sides, radius $3\,h$, which burns out | none | $0.7\,h\,(1 + \sin k / 5)$ on side $k$; 7 calls | the threshold of the reinitialisation to $10^{-9}$, after call 2 |
| half the grain in a start | half the wall of a grain, 15 vertices numbered against the chain, under a casing of two segments on $y = 3/4$, with a mirror plane at $x = 0$ and its convex corner held | $t_0 = 2\,h$ | $0.8\,h\,(1 + \cos k / 10)$ on side $k$; 13 calls | nothing |
| the grain on a plane | the whole wall, 29 vertices, after a vertex that no segment uses, its segments of material 3 (so that their materials are not their kinds), which `material_at` gives everywhere; a plane on $y = 3/4$ that is not a mirror; a convex corner held | none | $0.8\,h\,(1 + \cos k / 10)$ on side $k$; 12 calls | nothing |
| a tooth tapered 2.5 degrees | a tooth of propellant $12\,h$ tall on a base at $y = 1/4$ between two mirror planes at $x = \pm 1/2$, its top $6\,h$ wide, each flank at 2.5 degrees to the axis; 54 sides | none | $0.7\,h$ on every side; 5 calls | `fin_angle` from 2 to 3 degrees, after call 2 |

**The reference is the run that is not interrupted**: the scene started once and advanced through all its calls. A
restart from the state of call $k$ unpacks that state, packs it again, and makes the calls $k + 1$ to the last;
after each, its state, the fraction and the status the call returned and its events are compared with the
reference's. Two states are the same when their arrays have the same lengths and the same bits: the reals are
compared as integers of 64 bits, never within a tolerance. Every other restart is unpacked over the regression of
the restart before it, the others into a regression that was freed. A change of a parameter is made after its call,
in the reference and in a restart that makes that call; a restart from a later state finds the changed value in the
state.

**The arrays are also read in the test**, in the order of the theory page, and compared item by item with the
arguments the scene gave to its start and with the components of the regression: the layout is written a second
time, not taken from the module. The check value is computed in the test with other intrinsics, and once outside the
program: for a state of 38 integers and 24 reals written by hand, the value 609018895 was computed apart from the
formula of the theory page, in Python, and is written in the test.

The simulated ranks are 2 to 4, on the port (packed after call 2, inside its start) and on the island (after call
3): the scene is started on one split of the blocks, which with 4 ranks leaves a rank without a block, and its state
is unpacked on another split. A build without OpenMP skips them.

## Results

The 80 checks pass (56 in a build without OpenMP), at 1 and 8 threads with the same output. Measured with gfortran
13.3.0 on x86_64: `-O2` with OpenMP; no optimisation with the bounds checked (`-fcheck=all`); `-O2
-ffp-contract=off`; `-O2` without OpenMP; and the release flags (`-O3 -march=native -flto`), the same checks passing
in each.

| Checks | | Expected, and measured |
|---|---|---|
| the five scenes, started and advanced | 5 | every call returns `MORPH_OK`; the state is packed after the start and after every call |
| the states read in the test | 5 | every state of every call, read in the order of the theory page, is the scene's start (wall, casing, planes, mirror flags, held vertices, grid, parameters as given) and the regression's active blocks, fields, nodes, $D$, sums, counts and parameters as they are; its check value is the one computed in the test |
| what each scene reaches | 5 | the port: four calls inside the start and then past it, the start's field fallen back, $M$ 12 with 10 kept as given, more active blocks than at the start, no event; the island: a call stopped part way by its event, reinitialisations after the threshold was lowered, fewer active blocks; half the grain: two calls inside the start, an event that stops, the casing, one held node, an anchor; the grain on a plane: an event that stops, reinitialisations, nodes passed across an anchor, one held node; the tooth: no event before call 4, `FIN_CONSUMED` in call 4 and again in call 5, `fin_angle` 3 degrees by then and 2 kept as given |
| packing changes nothing | 5 | two packs of one regression give the same arrays; a run that packs only at its end ends in the state of the run packed at every call |
| unpacked and packed again | 5 | from the state of every call: the same arrays |
| restarted with the start's fields still there | 5 | from every such state, the calls that follow give the states, fractions, statuses and events of the reference |
| restarted past the start | 5 | the same, from every state after the fields of the start were freed |
| a history written in the test | 1 | on half the grain, inside the start and past it: the sums, the counts, $D$, every component of the wall nodes and the parameters given values that are all different; packed, read in the test, unpacked and packed again the same |
| the refusals of the pack | 3 | a regression never started and one freed (`MORPH_ERR_SHAPE`); an exchange of another number of ranks and of another rank than the grid's (`MORPH_ERR_EXCHANGE`), and the grid's own accepted; one casing length, one material or one held node too many, a field not allocated (`MORPH_ERR_SHAPE`); no array is made |
| the refusals of the unpack: the header | 9 | integers one fewer than a header, and none; another mark; another version; a state of version 1, written before `fin_angle` was a parameter; a state of version 2, written before `nfalse` was one of the sums; each length written wrong, each array cut by one; each of the 11 sizes below 0; each of the 11 sizes one more than the lengths account for; one block more active than the header counts: `MORPH_ERR_STATE` with its own message, the regression left not started, and a pack of it refused |
| the refusals of the unpack: the state | 3 | its last real, its first real, a sum, its last integer or the check value changed, each alone: refused for its check value; a state of one node more, or of one chain more, than the regression started from it; a state inside the start whose active blocks are not the start's |
| the check value computed apart | 1 | the state written by hand: with the value computed apart it passes every check of the unpack and reaches the start, which refuses it; with another value it is refused for its check value; the test's own computation gives the same value |
| the owners | 2 | owners that are not one a block, and a block on a rank that is not there: the start's own status, the regression left not started; then the state itself is unpacked into that regression and packed again the same |
| the exchange failing in the unpack | 1 | at each of its calls in turn, on a state past the start and on one inside it: the exchange's status, the regression left not started; with no failure the state is unpacked |
| the exchange failing in the pack | 1 | at each of its two calls in turn: the exchange's status, no array made, the regression untouched (packed after them, the same state) |
| 2 to 4 simulated ranks: the pack | 6 | the state packed on every rank is the state of one rank, to the bit |
| 2 to 4 simulated ranks: another split | 6 | unpacked on the other split of the blocks, the calls that follow give the states, fractions and events of one rank |
| 2 to 4 simulated ranks: a rank given another state | 6 | one real moved on one rank, the check value right there: all ranks refuse |
| 2 to 4 simulated ranks: a rank given a changed state | 6 | all ranks refuse, that rank for its check value and the others for its refusal; then the state itself is unpacked |

The program prints, for each scene:

| Scene | Calls | Sub-steps | States with the start's fields | Events | Sub-steps that reinitialised | Active blocks, at the start and at the end | The last state | Its check value |
|---|---|---|---|---|---|---|---|---|
| the port in a start | 8 | 16 | 5 | 0 | 0 | 27, 32 | 792 integers, 7512 reals (6144 of the fields) | `7E479AA9` |
| the island | 7 | 20 | 1 | 1 | 14 | 40, 32 | 451 integers, 6868 reals (6144 of the fields) | `66E64C91` |
| half the grain in a start | 13 | 35 | 3 | 3 | 0 | 32, 22 | 261 integers, 4584 reals (4224 of the fields) | `4715F545` |
| the grain on a plane | 12 | 34 | 1 | 3 | 10 | 31, 20 | 405 integers, 4478 reals (3840 of the fields) | `4D4E3E27` |
| a tooth tapered 2.5 degrees | 5 | 12 | 1 | 2 | 7 | 36, 36 | 691 integers, 8098 reals (6912 of the fields) | `19D0027F` |

The check values are those of this build: a build that fuses a multiply and an add gives other bits to the fields,
and so other values. The unpack makes 2 calls of the exchange, all `allgather`, for a state inside the start as for
one past it, and the pack 2: the test fails each in turn.

## Strength of the test

The test catches 194 of 200 deliberate changes of the module (4 of them of `fin_angle` in the state and of its
version, 2 of `nfalse` in the state), each built and run at 1 and 8 threads:

| Changes | Caught | by a failed check | by a crash | by the time limit | Not caught |
|---|---|---|---|---|---|
| 200 | 194 | 187 | 6 | 1 | 6 |

The changes: each refusal removed, its code changed, its message changed, its return dropped; each component of the
state left out, written twice, written in another's place or read in another's place; each size of the header
dropped from the lengths or from the reading; the gather of the fields unchecked, its offsets and the order of the
blocks changed; the check value over fewer bits, with another multiplier or modulus, or not compared; the start made
again with the parameters of now, without one of its arguments, or its status not checked; the grid not made again
past the start, or made with the start's blocks; each item of the history not put back.

**By a crash** (6): one of the three fields left out of the check of their sizes (it is read while not allocated);
the sizes of the fields, of the map and of the held nodes not checked before they are read (a field that is not
allocated is read); the pack going on after a refusal the ranks shared (it reads a regression that is not started);
the casing read from the state without being allocated; the unpack going on after it refused a state whose nodes are
not those of the regression started from it (the regression is freed by then); the unpack going on after the start
refused. Whether a change that reads or writes outside what is allocated ends in a crash or in a failed check
depends on the layout of the memory, so on the compiler: here one more of this kind is among the failed checks, the
wall's vertices counted by the rows of their array (the flags of the held vertices are then written outside theirs).

**By the time limit** (1): the lengths and the check value of each rank compared with those of the first rank alone
(the ranks no longer agree on the refusal: those that go on wait for the others).

80 of the 80 checks fail under at least one change.

The 6 changes that no check catches, read one by one in the module:

| Change | Why no check fails |
|---|---|
| the fields gathered counted for every block, active or not | the gather brings more values than the active blocks have, and what is read of them is the same: the active blocks of each rank come first in its part |
| the refusal of a state longer than an array can be | no regression of a test is that long: it would hold $2^{31}$ values |
| the integers of a component that has not its size written past the end of their array | the pack refuses that regression right after, by the count of what it wrote; what a write outside an array does is not defined (at these flags the run goes on, or stops with a crash, as what lies after the array has it), so the change is counted here whatever its run did; a build with the bounds checked stops there |
| the reals of such a component written past the end of theirs | the same |
| the status of the grid made again with the active blocks of the state not read | it cannot fail: the start has just accepted the same sizes, spacing, first node and owners, and the active flags are one per block by the lengths checked before |
| a flag of the state read as true when it is not 0, instead of when it is 1 | the pack writes 1 or 0 alone, and a state changed after it was packed is refused by its check value |

With the bounds checked, 2 of them stop the program; the others pass there too.

## Assessment

On the five scenes, a state packed after the start or after any call, with the fields of the start still there or
freed, with blocks gained and lost by the band, under a casing, on mirror planes and on a plane that is not one,
with a held corner, with parameters the caller changed between calls, unpacks into a regression whose calls give the
bits of the run that was not interrupted: every field, every component of the wall nodes, the displacements, the
sums, the events and the fractions. Packing changes nothing in the regression. The state is the same on every rank
and is unpacked on another split of the blocks. Each refusal has an input that no other refusal rejects, and leaves
the regression not started, or the arrays not made.

What the program does not establish:

- **Bits across builds.** The run restarted and the run not interrupted are of one program: a state packed by one
  compiler, or one set of flags, and unpacked by another is not compared. The theory page asks for the same build.
- **The file.** The library opens no file and the arrays never leave the program: writing them with all their bits
  and reading them back is the caller's, and is not exercised here.
- **Processes.** The simulated ranks are threads of one process: they exercise which rank owns which block and what
  the ranks share, not an exchange between processes.
- **Every combination of bodies.** No scene has a casing together with a plane that is not a mirror, or with two
  planes; each kind of body is packed and unpacked in some scene.
- **An independent emulation.** The layout and the check value are written a second time in the test, and one check
  value is computed outside it; the calls that follow a restart are compared with the library's own run, not with
  another implementation of the regression.
