# Checks of a Sub-Step

The unit program `test_morph_ls_checks`
([`test/unit/test_morph_ls_checks.f90`](https://github.com/open-hydra/MORPH/blob/main/test/unit/test_morph_ls_checks.f90))
verifies the checks of a sub-step ([Checks of a Sub-Step](../../theory/regression/checks.md)): the walls that
touched and the islands burnt out, the nodes back to solid, the two volumes, the spans next to held anchors and the
events. ctest runs it at 1 and at 8 threads (`unit_test_morph_ls_checks_omp1`, `unit_test_morph_ls_checks_omp8`,
each stopped after 300 s) and compares the two outputs byte for byte (`unit_test_morph_ls_checks_threads_identical`),
all three with the label `unit`:

```bash
ctest --test-dir build -R test_morph_ls_checks
```

## Setup

The grid has 40 $\times$ 32 nodes, 5 $\times$ 4 blocks of 8 $\times$ 8, spacing $h = 1/32$, first node
$(-3/4, -5/8)$ in the plane and $(-3/4, 0)$ in the meridian plane, where the second axis starts on the axis. The
fields are written on the whole grid. The expected values come from the geometry, or from a labelling of the nodes
written in the test, not from the kernels: a flood fill joins the fluid nodes along their edges and across a joined
saddle (the solid ones across the other diagonal), and finds the regions of the start again in those of the end, so
that it counts the fluid regions that joined and the islands that are gone. The spans have sides along the axes and
dyadic lengths, so their sums and the quarter are exact. An exchange of one rank that fails at a chosen call of each
kind (allgather, swap, ordered sum) tests the returns after the collective calls; the simulated ranks are OpenMP
threads ([Ranks and Threads](../../development/parallel.md)).

What the test checks, 233 checks in all:

| Group | Checks |
|---|---|
| the two counts, against the labelling and each case's value | regions that join (across the east and the north side of a block), a ring that closes, an island that burns out, a join and an island burnt out in one step (both seen), saddles joined and split both ways and at a centre of exactly 0, a node whose four cells have a centre above 0 and are no saddles, exact zeros and $-0.0$, a node back to solid, a region that reaches the edge of the grid in two places, nodes on its corners, a saddle whose corner lies in the diagonal block, a saddle joined by the order of the sum of its centre |
| no event | walls that move over the sides and the corners of blocks |
| one group or two | one group: nodes side by side across a side or a corner of a block, or through a node whose own terms sum to 0 (one touch); two groups: nodes at the two ends of a row; a touch and an end with one fluid node between them, on each side; two saddles side by side whose centres alone change; the limit: a touch and an end in one group cancel |
| what the band hides | a block just activated (also inside the fluid, where the edges into it would count), ghosts at the edge of the band that change sign on its east and north sides, a block inactive only diagonally (a corner cell that a read of it would change by a known area) |
| the volumes | to the bit in the plane, on dyadic fronts, on saddles symmetric or not and on single nodes (their areas from their triangles, by hand); within the rounding in the meridian plane |
| the swept volume | open and closed chains, a side that does not burn, two chains, in the plane and in the meridian plane, a slanted side at its mean radius |
| the events | the touches, the islands gone and the ends dead, each event with its count, face and stroke, in order and after the events already there; an end dead before the sub-step not counted; none where nothing happened |
| the spans | a quarter exactly gives no event and the double below it one; held at either end, across a closed chain's start, after chains of both kinds, both spans of a closed chain, the last of an open chain, a span of one side, each against its own reference; none from a held node that is not an anchor, nor in a closed chain without anchors, every node held |
| the faces that become inert | on the wall nodes' flags at the start and at the end of a sub-step: a node alone, two inert neighbours (`FACE_INERT` with its count, face and stroke), a side already inert, the side across a closed chain's start, a side of the second chain (the sides counted across the chains), a node no longer inert, nothing new |
| the fin pairs and the fins | the pairs of runs of nearly straight sides that face each other across the propellant: a whole fin with parallel flanks, one tapered within the margin of `fin_angle` and one past it, one flank upright and the other leaning, half a fin against a mirror plane (none against an inert one), runs too short or that do not overlap, a slab and its two pairs, a slot and a port of many short sides (none), a port between the flanks (none); `FIN_CONSUMED` an ulp below and at half a cell from vanishing, by the gap, by the mean of the largest displacement along each run, by the half-angle against `fin_angle`, with its count, face and stroke |
| the contacts | the groups of the fluid, each its change and nodes, a saddle alone at its corner, the same set on 2 to 4 simulated ranks; a group kept by an island's wall, by two sides that face each other within 2 degrees, or by the half-angle of its feet on the wall of the start, each alone; the feet read on the distance that remains to be burnt, from each side's displacement and limited slope, the place moved to where as much remains to be burnt from either foot, half a cell off each; the slopes cut to $\pm 0.95$ (in the runs that check the rule against an independent port, 0 sides above the cut, and of 20146 groups judged 0 with a foot on such a side); a group judged false, no event, counted in `nfalse`; the scenes of the rule, the 12-sided port over a face, two faces that burnt different thicknesses |
| the refusals | each refusal of the eight routines; an exchange that fails at each of its calls in turn; on two simulated ranks a refusal on one rank, taken by both |
| the ranks | 2 to 4 simulated ranks (block $b$ on rank $5b \bmod n$), with three blocks inactive, a join, an island burnt out and a saddle in a block's north-east cell at once, then a straight front in the meridian plane, then changed nodes in one block alone, the other ranks having none: the touches, the islands gone, $\Delta V$ and $n_\text{back}$ with the bits of one rank |

<figure>
  --8<-- "docs/vv/regression/images/checks-limit.svg"
  <figcaption>The test's limit of the counts, node by node: in one sub-step the last node of an island turns to fluid (lower ring), and so does the corner of the solid between two fluid regions (upper ring), which joins them across a saddle. The zero levels show an island gone and a touch, but the two nodes are diagonal neighbours, one group whose χ does not change, and Morph_LS_Checks_Fluid gives ntouch = 0 and ngone = 0.</figcaption>
</figure>

The cross-check against an emulation: a Python emulation in the same order of operations, against which the Fortran
built with `-ffp-contract=off` must give the same bits, on 1 and on 3 simulated ranks; and labellings of the nodes
before and after, which check what the numbers mean. Neither is part of the ctest suite.

## Results

Measured with gfortran 13.3.0 on x86_64, with the release flags and with the bounds checked: the 233 checks pass at
1 and 8 threads with the same output; built without OpenMP, 225 pass, the simulated ranks skipped. The 112 checks
before the faces that become inert were measured the same way with gfortran 13.3 on aarch64.

In the run of the whole suite on this machine (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, OpenMP; 114 of
114 tests passed), the 233 checks pass at 1 and 8 threads and the two outputs are the same bytes. The failing
exchange counts the collective calls of `Morph_LS_Checks_Fluid`: 4 allgathers, 2 swaps and 2 ordered sums in a
sub-step where two regions join, 3 allgathers, 2 swaps and 2 ordered sums in one where no node changes (no gather of
changed nodes).

Against the emulation, the Fortran gives the same bits on 1 and 3 simulated ranks in these cases:

| Case | Steps | Events |
|---|---|---|
| two ports that merge | 125 | one touch, at $t = 0.146853$, $0.325\,h$ before the first contact of the exact solution |
| the two axisymmetric grains with their wall nodes | 197 and 190 | no touch and no island burnt out; the end the stepped grain consumes |
| 32 drawn sections: round ports, ring ports that leave an island, straight walls | the 256 steps with an event among the 8567 | 71 steps with a touch and an end both, up to 6 touches and 5 ends in one |
| 240 pairs of random fields with blocks inactive or just activated | | |

What the numbers mean is checked against labellings of the nodes before and after:

| Check | Sample | Result |
|---|---|---|
| the index $\chi$ | 4000 random fields | against the labelling |
| the two counts, group by group | 6000 random pairs whose nodes only turn to fluid | a group with both a touch and an end, 331 of 23281, loses the same number of each; the others none |
| the sections burnt to their end | 400 drawn sections, 105384 steps, 3154 with an event | the index over the whole grid, one number, is 0 in 341 of these steps, and the two counts are both 0 in one. The counts miss a touch or an end in 7 (that one included; none is a section's first touch, two cavities that join, or an island that ever had a node $2h$ from the front) and give a lower number in 7 more |

After each step of the wall nodes, the emulation gives the spans' events with the same bits:

| Cases | First event |
|---|---|
| the grains with anchors held (open chains) | steps 151, 100 and 140 |
| four of the closed fronts round solids with every anchor held: the two trapezoids, the strip and the rounded edge | steps 9, 12, 10 and 15; the last two of two spans, one of them across the chain's start |
| the fourteen cases that hold other nodes | events in 8, from the spans beside a held node that is an anchor by then: first at steps 150, 167, 167 and 189 of the slotted grain, 109, 133 and 163 of the stepped one, 11 of the strip; none in the others |
| the 19 cases without hold: the 13 of the wall nodes' emulation that hold no node, and the six burnt onto a symmetry plane | no span is held, and none gives an event |

Each first event of the held anchors is the one the emulation alone had found before the Fortran ran the case; on the
four closed fronts the nodes too give their bits at every step, and the held anchors stay anchors. The events of the
fourteen cases are those of the emulation alone.

## Strength of the test

Each of the 233 checks fails under at least one of 853 deliberate changes of the module, 25 of them of
`Morph_LS_Checks_Inert`, 270 of `Morph_LS_Checks_Fin_Pairs` and `Morph_LS_Checks_Fins` and 275 of
`Morph_LS_Checks_Contacts`, and the test catches 846 of them:

| Changes | Caught | by a failed check | by a crash | by the time limit | Not caught |
|---|---|---|---|---|---|
| 853 | 846 | 817 | 24, and 2 that fail a check or stop by the run | 3 | 7: 1 equivalent; 4 survive at -O2: 3 fail a check under the build that initialises the locals (`-finit-real=snan`, `-finit-integer=-987654321`, `-finit-logical=true`), 1 stops with the bounds checked; in the contacts 2: 1 explained below; 1 stops with the bounds checked |

- **A failed check**: among them the verdict taken on one rank only, and each of the seven returns after a
  collective call dropped; in `Morph_LS_Checks_Inert`, each half of each refusal's test and each return after a
  refusal dropped; in the fins' two routines, each statement made a comment, each condition negated, each bound of a
  loop lowered, each refusal's code and message, and each of their constants.
- **The crashes**: the return after its refusals dropped: the step goes on with what it refused; in the fins' two
  routines, 17 changes after which a step writes or reads outside an array or one not made (with the bounds checked
  16 stop there and 1 fails a check), on an Intel Xeon Gold 6230, in each of 3 runs; in two runs on another x86_64
  machine, before `Morph_LS_Checks_Contacts` was added, 19 (17 stop there and 2 fail a check). In the fins' two
  routines 2 more fail a check in some runs and stop in others, by the value they read, in the 3 runs on an Intel
  Xeon Gold 6230: the count of the sides of an open chain left unset, which bounds a loop and sizes an array whose
  allocation fails under an 8 GB cap on the address space (run by run: a failed check, a stop, a failed check; with
  the bounds checked, run where it stopped (run 2): a failed check); and the count of the pairs found left unset
  before the pairs are copied out (run by run: a stop, a failed check, a failed check; with the bounds checked, it
  passes in each). In the contacts, 6 changes crash with the release flags (with the bounds checked 6 stop there and
  0 fail a check). Whether such a change ends in a crash or in a failed check depends on the layout of the memory:
  on the compiler, on the code built around it and on the run.
- **The time limit**: the gather of the changed nodes skipped by a rank that has none: the ranks no longer make the
  same calls; in the fins' two routines, 2 changes after which a loop does not end (each the time limit again when
  run alone), on an Intel Xeon Gold 6230, in each of 3 runs; in two runs on another x86_64 machine, before
  `Morph_LS_Checks_Contacts` was added, 3.
- **Not caught**: the early return of a cell with no fluid corner. It passes the whole suite and the guards and is
  equivalent: without it, such a cell takes the saddle's branch, whose two triangles then have zero area, so its
  volume is 0 either way. In the fins' two routines, 4 changes survive with the release flags: 3 dropped assignments
  that leave a local scalar unset, which fail a check under the build that initialises the locals
  (`-finit-real=snan`, `-finit-integer=-987654321`, `-finit-logical=true`), and 1 that stops with the bounds
  checked. With the bounds checked and no such initialisation the outcome of those 3 follows the run: in two runs on
  another x86_64 machine, before `Morph_LS_Checks_Contacts` was added, one failed a check in both, one in one, one
  in neither; on an Intel Xeon Gold 6230, in each of 3 runs, 1 of the 3 failed a check. The 4 are counted apart, not
  among the 846 caught with the release flags. In the contacts, 1 change passes: the exit at an open chain's last
  node made a comment: the side is then read from that node to itself, of length zero, and skipped, so nothing
  changes, and a chain of one node is refused before it (the check «contacts refused: an open chain of 1 node, a
  closed one of 2»). In the contacts, 1 stops with the bounds checked: the return after «the groups are not
  allocated» made a comment: no conforming input reaches it, since the next refusal would read the sizes of
  components that are not allocated (with the release flags it passes; with the bounds checked: crash; with the
  locals initialised as well: crash). In the contacts, the drop of `a = 1` before the read of `dm(a)` leaves an
  index never set, so its class follows the value read; on an Intel Xeon Gold 6230, in each of 3 runs: a crash; with
  the bounds checked, a crash in each.

The module has no OpenMP clause to change: its one parallel loop has its index as its only variable, private by
OpenMP's rule, and each block writes its own partials and its own list of changed nodes. Some parts have no change
in the list, being equivalent: which of the changed nodes of an edge or of a cell takes its term (they are
neighbours, in one group either way); in `Morph_LS_Checks_Spans`, the return after its refusal of no chain (the
first failure is kept, and with no chain there is no span to give an event) and the face's 0 at the start (read only
once a span has set it); in `Morph_LS_Checks_Inert`, the return after its refusal of no chain (the first failure is
kept, and with no chain no side gives an event).

## Assessment

The counts are checked against an independent labelling of the nodes, case by case and on thousands of random
fields, and the volumes to the bit in the plane; the groups, the band and the collectives each have cases written
for them, and every change of the module but 2 that change nothing is caught, 5 of them only by the build that
initialises the locals or with the bounds checked. The labellings also show how far the method goes: on 400 sections
burnt to their end, the index of the whole grid does not change in 341 of the 3154 steps with an event, while the
counts read place by place are both 0 in one; they miss a touch or an end in 7 steps and give a lower number in 7
more. The unit test shows where the method stops: a touch and an end in one group cancel. The spans' events agree
with the emulation in every case that holds nodes, and where anchors are held the emulation had found the first
event before the Fortran ran the case.
