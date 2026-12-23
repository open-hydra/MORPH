# Wall Nodes

The unit program `test_morph_ls_nodes`
([`test/unit/test_morph_ls_nodes.f90`](https://github.com/open-hydra/MORPH/blob/main/test/unit/test_morph_ls_nodes.f90))
verifies the wall nodes ([Wall Nodes](../../theory/regression/wall-nodes.md)): their start, a step onto a front, the
passing of nodes across the anchors and the unions, the held nodes, and the crests. ctest runs it at 1 and at 8
threads (`unit_test_morph_ls_nodes_omp1`, `unit_test_morph_ls_nodes_omp8`, each stopped after 300 s) and compares
the two outputs byte for byte (`unit_test_morph_ls_nodes_threads_identical`), all three with the label `unit`:

```bash
ctest --test-dir build -R test_morph_ls_nodes
```

## Setup

Every case runs on one grid of 40 $\times$ 32 nodes, 5 $\times$ 4 blocks of 8 $\times$ 8, spacing $h = 1/32$, first
node $(-3/4, -5/8)$, every block active, on one rank; the stroke of a step is $ds = 0.3\,h$. Each case writes $\phi$
on the whole grid, takes its zero level, the tree and the gather, and starts its chains of nodes by hand. The corner
$(X_C, Y_C) = (-0.2421875,\ 0.1171875)$ lies off the grid lines.

| $\phi$ | What it is for |
|---|---|
| the straight front $y = 1/64$ | open chains along it between two planes, nodes 1/16 apart: $u$ and $r_0$, the passing, the unions (beside the open ends too), hold |
| the same front moved up by 1/64 and by 1/32 | a step by less and by more than $3\,ds$; unions beside ends that die in the step |
| $(y - Y_C + t)(x - X_C - t)$: a convex corner of the solid moved along its bisector by $t = 5h/8$, at rest ($t = 0$), and by $3h/4$ | the crests: the crossing, $k_p$, the feet, the gate, the windows, $d_0$, a capped anchor |
| the line $y = Y_C$ turning at $x = X_C$ by the slopes 1/128, 1/126 and 7.8541835e-3 | lines that turn by 0.4476, 0.4547 and 0.4500023 degrees |
| a pillar $5h$ wide, $(y - Y_C)(x - X_C)(x - X_C - 5h)$ | a convex bend $5h$ after the anchor; two anchors |
| the corner's top edge turning by the slope 1/144 (0.398 degrees) at $X_C + 4.5h$ | a window across a turn under the threshold |
| a step: the corner's top $2.5h$ long to a concave bend, then a face rising by 1 in 10 | a node past a concave bend |
| the circle $r - 1/4$ | a closed chain of 16 nodes with anchors at positions 0 and 4: passings across the chain's start; with one side a tenth of the 15 others, unions beside free anchors at the first and the last node of its list |
| half a tooth beside the symmetry plane $x = X_T$, its top $y = Y_T$: $\max\bigl(y - Y_T,\ 0.8\,(\lvert x - X_T\rvert - W_T) + 0.6\,(y - Y_T)\bigr) + t$, after the stroke $t$ | a union beside an open end alive, as the edge burns onto the plane in 16 steps: the flat top $W_T = 97h/64$ wide, the flank's normal $(4/5, 3/5)$, the plane $h/4$ past a grid line, the bodies the plane and a base $12h$ below the top; a chain of 2 sides on the top and 12 of $5h/4$ on the flank, its anchor at the edge |

On the products of lines (the corner, the pillar, the step) the bicubic is exact. The expected values are written from the geometry, except where the
rule leaves a place to Newton or to the spread: there they come from those public kernels (`Morph_LS_Nodes_Newton`,
`Morph_LS_Nodes_Spread`). The tolerances:

| Tolerance | Where | Why |
|---|---|---|
| 1e-13 | the straight front and the corner | the rounding of the Catmull-Rom on linear data and of the spread's divisions; of the bicubic of a bilinear $\phi$, of Newton's divisions and of the lines' sums and crossing |
| 1e-12 | $u$ on the circle's chain | the rounding of the chords of a regular polygon ($u$ from their sums at the start) |
| 1e-5 | the places on the circle | the Catmull-Rom error of $r - 1/4$ at the nodes, through Newton and the crossing of the anchors' neighbours' lines; the rule's emulation computes at most 9.33e-6, 5.62e-6 at the anchors |
| 1e-3 to 2e-3 inside | the two nodes of the circle on their sides' lines (the feet) | they lie 1.36e-3 inside the circle in the emulation |
| 1e-4 | $u$ after a union on the circle | $u = L_A/(L_A + L_B)$ from the chords, with the places within 1e-5 of the circle |
| a tenth; $0.21h$ | the tooth: the two sides beside the plane, one over the other; the nodes from the front | the rule's emulation keeps the two sides within 1.0051 of each other, and the nodes within $0.2063h$ of the front, at the end, where the bicubic rounds the tip on the plane |

What the test checks:

| Group | Checks |
|---|---|
| the start | $u$ and $r_0$ (sides of 1/16 and 1/8, a side of length zero); the bends and $d_0$ (concave and convex, turns of 0.4 and 0.5 degrees, a side of length zero, a chain turning back, a curved side, places whose squares overflow) |
| the passing | with the passing off, and with the ratio inside the band either way, nothing passes; one node passing each way, with the places, $u$, the anchor, $r_0$, $d_0$, $k_p$ and the bend after it; three passing in one step until the giver has one side, and no union in that step |
| the unions | the union of a span of one side, either side of the anchor, with the $d_0$ and the bends it passes |
| two anchors on a chain | the second sees the span the first left; $6h$ apart, their windows empty |
| held anchors | one that would pass, and one that would unite, stays where it is: the bits and counts of the step with the passing off; of two anchors that both pass, the one held stays while the other passes |
| held nodes that are not anchors | a passing that stops on one after one node and after two, each way, with the bits of the step whose ratio asks for no more, and passes nothing in the next; held nodes it does not reach change no bit; two anchors about one: the first stops on it and the second unites with it a step later; a union beside a held node, each way ($u$ and the places by hand; held at the far end of the span that receives, it changes no bit) |
| unions beside the open ends | five chains on the straight front, $u$ by hand: a union beside the first end of an open chain and beside the last, that end alive: the last node passes too, the receiving span's $u$ taken on three sides; in a chain of two sides the node goes halfway; that end dead (set by hand) or dying in the step: every node keeps its place, as beside free anchors at the first and the last node of a closed chain's list |
| half a tooth | its edge burnt onto the symmetry plane: the top gives one node to the flank by step 8 and unites with it at step 9, the ends alive to the last step; from the union on, every node below the one before it, none inert, the side beside the plane as long as the next within a tenth, every node within $0.21h$ of the front |
| an inert anchor | no crest, nothing counted |
| the front moved | by less and by more than $3\,ds$ (capped, the ends consumed) |
| the corner | the crossing, $k_p$, the feet, the gate, an empty window, the line along $d_0$, $d_0$ turned and zero, the least-squares line, a plane that cuts the crossing (the foot refused), a capped anchor |
| about 0.45 degrees | lines turning by 0.4476, 0.4500023 and 0.4547 degrees: refused, crossed, crossed |
| windows and bends | a window ending $3h$ before a convex bend, a node within $3h$ of two crossings, a window across a turn under the threshold, a node past a concave bend |
| the closed chain | an anchor that passes a node across the chain's start, both anchors crossed, the bits of its places, $u$ and $r_0$ after the step printed folded (so that the comparison of the 1- and 8-thread outputs compares them); the anchor held, passing nothing (the bits of the step with the passing off); across that start too, a passing that stops on a held node, each way, and a union beside one |
| the refusals | each refusal of the start and of the step with its message, the nodes and the counts untouched: among them $h$ not finite and positive, a gather of another spacing, one hold flag too many or too few, hold at an open end (the first node, the last, each end of an open chain after a closed one held at its own) |

<figure>
  --8<-- "docs/vv/regression/images/wall-nodes-tooth-checks.svg"
  <figcaption>The test's half tooth, rerun step by step: the longer of the two sides beside the plane over the shorter (left) and the largest distance of a node from the burnt tooth (right). The test bounds both from the union at step 9 on (dashed); there the sides stay within 1.0051 of each other and the nodes within 0.2063h of the front, the farthest being the end on the plane, where the bicubic rounds the tip. Before the union the top's last side shrinks against the flank's first.</figcaption>
</figure>

The cross-check against an emulation: a Python emulation does every step node by node in the same order, the crests
included, and the Fortran built with `-ffp-contract=off` must give its bits at every step: the places, the counts,
$d_0$, $k_p$ and the bends. It is not part of the ctest suite.

## Results

Measured with gfortran 13.3 on aarch64, with the release flags and with the bounds checked: the 152 checks pass at 1
and 8 threads, with the same output.

In the run of the whole suite on this machine (gfortran 13.3 on x86_64, `-O3 -march=native -flto`, OpenMP; 102 of
102 tests passed), the 152 checks pass at 1 and 8 threads and the two outputs are the same bytes, with the closed chain's
places, $u$ and $r_0$ folded to `BFB87662AEEA056A` in both.

Against the emulation the Fortran gives its bits at every step in 36 cases. The first 13 hold no node:

| Cases | Steps | What happens |
|---|---|---|
| the regression of a slotted grain in a casing, without and with the passing | 197 of $0.3\,h$ | with the passing, 108 nodes passed |
| the regression of a stepped grain in a casing, without and with the passing | 190 of $0.3\,h$ | with the passing, 277 nodes passed and 2 unions |
| a 7-point star shrinking | 284 | a closed chain with an anchor at each crest |
| 8 closed fronts round solids with crests | 27 of $0.3\,h$ | below |

The 8 closed fronts: two trapezoids whose two crests unite; a strip $8h$ wide whose crests unite as it is consumed
(13 steps); a right-angled crest whose side bends by 25 degrees $6h$ away, convex and concave; an edge rounded with a
radius of $8h$, whose front runs out after 18 steps (the 9 steps after it refused, the nodes unchanged); straight
crests of 140 and 60 degrees. Four of the 8 have a burning rate that varies linearly along the wall, so that their
sides turn.

Three more cases hold anchors: the slotted grain with both its anchors held (no node passed; at every step the bits
and counts of its run without the passing), and the stepped grain with one of its three anchors held, then another
(207 and 315 nodes passed at the others, one union each). The held anchors stay anchors at every step. Fourteen more
cases hold other nodes, 25 held nodes in all, 2 of them anchors at the start: five cases of the slotted grain, three
of the stepped one, four of the trapezoids and two of the strip. A passing stops on a held node 19 times, in 12 of the
14, and at 4 unions the last node passes too (one from the span before the anchor, three from the span after it).

Six more burn a wall whose edge reaches a symmetry plane: half a point of a 7-point star, its top flat, with the plane
on a grid line and with the plane between two lines (133 steps each); a rectangular fin burnt past the step at which it
vanishes (27 steps); half a tooth (the test's, 16 steps); and the second star and the fin mirrored. There, and in one
case of the stepped grain, whose edge reaches the casing, the edge's anchor goes beside an open end alive: seven
unions, four at the first end of a chain and three at the last. While the wall is there (the fins up to step 17), no
two consecutive sides of these six chains turn by more than 90 degrees. With the node left at its place, as before the
rule, the emulation folds the star between two lines at all 107 steps from the union on, and the tooth at 7 of its 8
steps from the union on; on that star one of the two sides at the plane was up to 377 times the other, and with the
rule they are within 1.012 (on the star with the plane on a grid line, 12.6 times before and 1.03 with the rule). Two
unions on the stepped grain are beside a consumed end. Of the 30 cases of before, the rule changes the bits of one,
that case of the stepped grain.

In all, 7505 crossings in these 36 cases, and none refused. The branches that no case reaches are the test's: a side
of length zero or a chain turning back at the start, $d_0$ none, turned or zero, lines nearly parallel, a crossing
beyond the gate, the near nodes stopped at a bend or taken by a nearer anchor, the foot refused.

## Strength of the test

Each of the 152 checks fails under at least one of 270 deliberate changes of the module, 85 of them written before
the crests, 48 for hold and 21 for the open ends. The test catches 259:

| Changes | Caught | by a failed check | by a crash | Not caught |
|---|---|---|---|---|
| 270 | 259 | 255 | 4 | 11 |

The four crashes: the casing empty, not refused (the nearest segment of a casing with none is then read; a change
of the refusal's message fails its check); hold read without asking whether the caller passed it, in a passing and in
a union (the step reads an absent argument); and the far end of a span across a closed chain's start taken without
the chain's length: the span has $-12$ sides, and its resampling writes outside an empty array. What that write hits
depends on the build and on where the output goes, and elsewhere a check fails.

The 5 changes that drop a variable from a loop's private list or remove a reduction were each run 20 times at 8
threads. Of these, 2 are among the 255 caught, in these runs of 20 over eight rounds:

| Change | Rounds 1 to 8: runs of 20 that fail |
|---|---|
| the capped flag shared | 3, 8, 3, 3, 6, 7, 3, 2 |
| the first loop's counts not reduced (the capped one) | 15, 16, 18, 18, 13, 17, 16, 18 |

The 11 others pass the whole suite and the guards. `test_morph_regression_init` calls the start through
`Morph_Regression_Init`, and the three sharing changes among them were run 20 times at 8 threads with both tests.

| Change | Why no test fails |
|---|---|
| the missed flag shared in two loops, and the count of missed nodes not reduced | no node of the test misses, in any of its 91 steps |
| the inert nodes | no node of the test is inert: where one lies on a body, $\phi$ there is never above $10^{-3}\,h$; the emulation catches it on the stepped grain |
| the ban on turning back within a step | in the test the condition for turning back never holds, and the emulation's cases pass without the ban |
| the last anchor of an open chain taken as an anchor | equivalent: its contact side after reads the first node's $u$, 0, and the anchor is skipped |
| the crests' guard against a side of length zero | equivalent: that side's direction is then 0/0, a NaN, and so is the turn: no bend either, as none of this repository's builds traps invalid operations. Dropped together with the threshold written as "not at most", a NaN turn is a bend, and its check fails |
| the window's lowest place started from 0 | equivalent: the places are taken from their mean, so the lowest is at most 0; where rounding puts every one above 0, the extent stays under $3h$ either way |
| the return where a window has no principal direction | equivalent: the direction is then $(0, 0)$, every place 0, and the line stays refused |
| the line along a $d_0$ of zero | equivalent: along $(0, 0)$ its determinant with any line is 0, and the crossing refuses it: uncrossed either way |

## Assessment

The test checks each rule of the wall nodes on fronts where the expected places are known: to the rounding on
straight fronts and on products of lines, within the Catmull-Rom error on the circle. Every branch of the crests that
the emulation's 36 cases do not reach has a case of its own here, and the emulation carries the same bits through
whole regressions: the slotted and stepped grains, the 7-point star, the closed fronts, the held nodes and the walls
burnt onto a symmetry plane. The union beside an open end is checked by hand at both ends, alive, dead and dying, and
on the tooth through the steps after it, where a node left at its place would fold the chain. Of the
changes the test does not catch, five are equivalent; the others touch paths that no case of the test reaches: nodes
that miss the gather (the three sharing changes among them), inert nodes, which the emulation catches on the stepped
grain, and turning back within a step, which no case of the emulation needs.
