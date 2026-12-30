# Wall Nodes

Two unit programs verify the wall nodes ([Wall Nodes](../../theory/regression/wall-nodes.md)): `test_morph_ls_nodes`
([`test/unit/test_morph_ls_nodes.f90`](https://github.com/open-hydra/MORPH/blob/main/test/unit/test_morph_ls_nodes.f90))
their start, a step onto a front, the passing of nodes across the anchors and the unions, the held nodes, and the
crests; `test_morph_ls_nodes_end`
([`test/unit/test_morph_ls_nodes_end.f90`](https://github.com/open-hydra/MORPH/blob/main/test/unit/test_morph_ls_nodes_end.f90))
the end of a wall. ctest runs each at 1 and at 8 threads (`unit_test_morph_ls_nodes_omp1`,
`unit_test_morph_ls_nodes_omp8`, `unit_test_morph_ls_nodes_end_omp1`, `unit_test_morph_ls_nodes_end_omp8`, each
stopped after 300 s) and compares the two outputs of each byte for byte (`unit_test_morph_ls_nodes_threads_identical`,
`unit_test_morph_ls_nodes_end_threads_identical`), all six with the label `unit`:

```bash
ctest --test-dir build -R test_morph_ls_nodes
```

## Setup

In `test_morph_ls_nodes` every case runs on one grid of 40 $\times$ 32 nodes, 5 $\times$ 4 blocks of 8 $\times$ 8,
spacing $h = 1/32$, first node $(-3/4, -5/8)$, every block active, on one rank; the stroke of a step is $ds = 0.3\,h$.
Each case writes $\phi$ on the whole grid, takes its zero level, the tree and the gather, and starts its chains of
nodes by hand. The corner $(X_C, Y_C) = (-0.2421875,\ 0.1171875)$ lies off the grid lines.

| $\phi$ | What it is for |
|---|---|
| the straight front $y = 1/64$ | open chains along it between two planes, nodes 1/16 apart: $u$ and $r_0$, the passing, the unions (beside the open ends too), hold |
| the same front moved up by 1/64 and by 1/32 | a step by less and by more than $3\,ds$: beyond it the anchor lost and put back on the front, the ends on their inert planes left alive where they are, and unions beside such ends |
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
| 1e-12 | $u$ on the circle's chain, at the start and after a union | the rounding of the chords of a regular polygon ($u$ from their sums at the start) |
| 1e-5 | the places on the circle | the Catmull-Rom error of $r - 1/4$ at the nodes, through Newton and the crossing of the anchors' neighbours' lines; the rule's emulation computes at most 9.33e-6, 5.62e-6 at the anchors |
| 1e-3 to 2e-3 inside | the two nodes of the circle on their sides' lines (the feet) | they lie 1.36e-3 inside the circle in the emulation |
| a tenth; $0.21h$ | the tooth: the two sides beside the plane, one over the other; the nodes from the front | the rule's emulation keeps the two sides within 1.0051 of each other, and the nodes within $0.2063h$ of the front, at the end, where the bicubic rounds the tip on the plane |

What `test_morph_ls_nodes` checks:

| Group | Checks |
|---|---|
| the start | $u$ and $r_0$ (sides of 1/16 and 1/8, a side of length zero); the bends and $d_0$ (concave and convex, turns of 0.4 and 0.5 degrees, a side of length zero, a chain turning back, a curved side, places whose squares overflow) |
| the passing | with the passing off, and with the ratio inside the band either way, nothing passes; one node passing each way, with the places, $u$, the anchor, $r_0$, $d_0$, $k_p$ and the bends on both sides (convex and not); three passing in one step until the giver has one side, and no union in that step |
| the unions | the union of a span of one side, either side of the anchor, with the $d_0$ and the bends it passes; a union between two anchors, each way, with an end of the chain dead away from the side that vanished: the last node passes too, halfway by arc between the anchor left and the chain's end beyond it, and the anchor left takes its reference anew |
| two anchors on a chain | the second sees the span the first left; $6h$ apart, their windows empty |
| held anchors | one that would pass, and one that would unite, stays where it is: the bits and counts of the step with the passing off; of two anchors that both pass, the one held stays while the other passes |
| held nodes that are not anchors | a passing that stops on one after one node and after two, each way, with the bits of the step whose ratio asks for no more, and passes nothing in the next; held nodes it does not reach change no bit; two anchors about one: the first stops on it and the second unites with it a step later; a union beside a held anchor, each way ($u$ and the places by hand, the held anchor's reference taken anew; without hold, the bits and counts of the step with it; held at the far end of the span that receives, the bits and counts of the step without hold) |
| unions beside the open ends | five chains on the straight front, $u$ by hand: a union beside the first end of an open chain and beside the last, that end alive: the last node passes too, the receiving span's $u$ taken on three sides; in a chain of two sides the node goes halfway; that end dead (set by hand): every node keeps its place; ends that the front left behind on their inert planes, alive: the last node passes too, as beside free anchors at the first and the last node of a closed chain's list (its end flags, set to dead, are not read), whose anchor at the giver's far end takes its reference anew |
| half a tooth | its edge burnt onto the symmetry plane: the top gives one node to the flank by step 8 and unites with it at step 9, the ends alive to the last step; from the union on, every node below the one before it, none inert, the side beside the plane as long as the next within a tenth, every node within $0.21h$ of the front |
| an inert anchor | no crest, nothing counted |
| the front moved | by less and by more than $3\,ds$ (capped: the anchor lost and put on the front above it, the inner nodes on the front in order, the ends left in place, alive) |
| the corner | the crossing, $k_p$, the feet, the gate, an empty window, the line along $d_0$, $d_0$ turned and zero, the least-squares line, a plane that cuts the crossing (the foot refused), a capped anchor |
| about 0.45 degrees | lines turning by 0.4476, 0.4500023 and 0.4547 degrees: refused, crossed, crossed |
| windows and bends | a window ending $3h$ before a convex bend, a node within $3h$ of two crossings, a window across a turn under the threshold, a node past a concave bend |
| the closed chain | an anchor that passes a node across the chain's start, both anchors crossed, the bits of its places, $u$ and $r_0$ after the step printed folded (so that the comparison of the 1- and 8-thread outputs compares them); the anchor held, passing nothing (the bits of the step with the passing off); across that start too, a passing that stops on a held node, each way, and a union beside one |
| the refusals | each refusal of the start and of the step with its message, the nodes and the counts untouched: among them $h$ not finite and positive, a gather of another spacing, one hold flag too many or too few, hold at an open end (the first node, the last, each end of an open chain after a closed one held at its own) |

<figure>
  --8<-- "docs/vv/regression/images/wall-nodes-tooth-checks.svg"
  <figcaption>The test's half tooth, rerun step by step: the longer of the two sides beside the plane over the shorter (left) and the largest distance of a node from the burnt tooth (right). The test bounds both from the union at step 9 on (dashed); there the sides stay within 1.0051 of each other and the nodes within 0.2063h of the front, the farthest being the end on the plane, where the bicubic rounds the tip. Before the union the top's last side shrinks against the flank's first.</figcaption>
</figure>

`test_morph_ls_nodes_end` runs on the same grid, every block active, on one rank, and takes one step in each scene (two
where the table says so), the passing on. Each scene writes $\phi$ as the largest of some signed distances from lines,
$\mathbf n\cdot\mathbf p - c$ with $\lvert\mathbf n\rvert = 1$, or as the distance from a circle; it takes the zero
level, the tree and the gather, and starts one open chain by hand. On lines $\phi$ is linear, so that the bicubic and
Newton are exact, except within two cells of an edge where two lines meet; the places after the step are written by
hand from the geometry. Lengths are in $h$. Half a tooth stands on the symmetry plane $X = 0$ and on a base at
$Y = -12$, from a point $8.25h$ and $27.5h$ from the grid's first node; a whole tooth has its axis on a grid line, where
$\phi$ is exact across the edge. The tips have the half angle of the triangle 7-24-25, 16.26 degrees: a tip recedes by
$25/7 = 3.57$ strokes per stroke, beyond the 3 that Newton may move. Every scene but the refusals runs as it is and
reflected about a grid line, its chain turned round, so that what happens at a chain's first end happens at its last;
each check names the end it was run at. Some scenes run again turned about their origin, by the angle of the triangle
3-4-5 (36.87 degrees), where no plane lies along a grid line, or by a right angle.

| $\phi$ | What it is for |
|---|---|
| half a tooth's flank, normal $(24/25, 7/25)$, burnt by $h/2$: its crossing with the symmetry plane goes $1.79h$ down the plane | the end on the symmetry plane beyond Newton, walked along the front to the crossing; the two nodes next to it, whose Newton ends behind the plane, lost; every node in its place after the end, none inert; the same with the base given before the symmetry plane, and turned by 36.87 degrees |
| the same flank burnt by $4h$, the end's stencil not gathered | the end walked from its neighbour, counted missing too; the same turned by 36.87 degrees |
| a circle of radius $8h$ at rest, crossing the symmetry plane; the end $1.5h$ above the crossing, beyond 3 strokes of $0.3h$ | the end walked along the front's segments to the plane, then by Newton along the plane onto the level of the bicubic |
| a flat floor $0.2h$ over the base, burnt by $0.3h$ through it, between two symmetry planes $10h$ apart; the base an inert plane, then a casing with a vertex below one plane and a sloped last side below the other | the ends stop on the base, every node on it, inert; on the casing at its vertex and on its slope |
| the same floor over other bodies: an inert plane falling by 7 in 24 over the base; a casing whose side meets a symmetry plane below the lines of two other sides, and that folds back across the plane twice; a trough | the end stops where its way leaves the propellant's side of the first body, not at its nearest point from where Newton ends; on the casing at the first side it leaves by, also turned by 36.87 degrees; on the trough's walls the ends slide past the corners and are cut back to them, not stopped |
| a face $0.2h$ from a symmetry plane, burnt by $0.3h$ past it, its ends on two inert planes, then on an inert plane and a casing | the ends stop on the symmetry plane, the inner nodes lost behind it, every node on the plane, none inert between the ends |
| the same face burnt past the plane, nodes unevenly spaced up it and two anchors, $3h$ from the first end and $3h$ from the last | both anchors behind the plane: each goes with its side toward the end nearer to it, every node even on the plane; the same turned by a right angle |
| a face along the symmetry plane, $4h$ from it; a circle $2h$ off it; the flank of the first row with a node of the grid set to 0, so that four segments meet on the way | the walk ends at the front's end, comes round, or stops at that vertex: the end finished in its place, dead, and in a second step still dead and not counted again; on the inert plane that touches the circle the other end alive; without that node of the grid, a long walk from a node $9h$ down the flank; with the first node kept above that vertex, the walk starts from it and arrives; the face along the plane with an anchor at its corner that goes in a union beside the end finishing in the same step: every node keeps its place |
| the flank down to a base $4h$ below, burnt by $1.2h$ in one step | every inner node behind the plane: no node to walk from, the end finished; the other end slides on the base and stops on the plane; the same with an inert node on the flank, not walked from |
| a floor that falls by $h$ in a step of $0.3h$, its ends on the casing (a trough), then on two inert planes | the ends that Newton does not find stay, alive; the inner nodes, capped, on the front after the spread |
| half a tooth with a flat top $0.5h$ wide, burnt by $h$: the top's edge passes the plane; its anchors carry bends far beyond the windows | the edge's anchor behind the plane, then also one on the top: free, they go, the nodes of their sides to the flank, spaced as the flank's, and no node keeps a reference, a direction or a bend; the edge held: it takes the end's place; both held: both there; the one on the top held alone: it takes the end's place, and the free edge goes and hands it its flank's direction, its bend beyond and a reference anew, keeping none |
| the same tooth in strokes of $0.3h$, its front $h$ away: every node capped | one anchor behind the plane and one in front of it, lost: the first goes with its side toward the end, the second is put on the front between the end, walked to the crossing, and the flank's next node |
| a sharp whole tooth burnt by $h$: its tip recedes $3.57h$ | the anchor lost (capped) and put on the tip, crossed, with 8 sides per flank; with two nodes per flank $2h$ and $4h$ down, its windows empty: not crossed, the nodes within $3h$ on the chord; the anchor alone between the chain's two ends: on the highest of the front's vertices from one to the other |
| a whole tooth with a flat top $0.5h$ wide between two anchors, burnt away by $h$ | the first anchor on the tip, crossed, or the held one, the other's side gone to its flank, both flanks spaced; both held: both at one place near the tip |
| the second chain of the sharp tooth with the two nodes beside the anchor on the other's side of the tip | the walk between them does not arrive; from the next nodes out it does, and the two come back in their order |
| the sharp tooth on the floor of a bore, the gas inside four lines, one closed chain round both, the nodes beside the anchor $2.02h$ and $2h$ down one flank from the tip, the first beyond the second along the front; a triangular island with the tooth's apex, nodes at the apex, the base's corners and its middle; the island inside the bore, the node after the anchor on the bore's wall | the walk round the bore is refused, and the tip is found from the next nodes out (without the rule the anchor went to the bore's top wall, $18.9h$ from the tip); the island's walk, over 0.78 of it as the chain's from corner to corner, is kept; to the bore's wall the walk does not arrive, and from the next nodes out the anchor is put on the tip; the island's chain closed through four lost nodes far in the gas, $f$ set $0.012$ below and $0.013$ above $w - 1/2$ ($w = 0.7503$, the walk's share): kept, then refused, the anchor left lost |
| sharp teeth at rest, half angles of sine 33/65, 3/5, 7/25 and 7/25, a node per flank $h$, $h$, $2.9h$ and $3.5h$ from the tip and the next $12h$ away | thin tips, nodes within $3h$ (33/65, 7/25 at $2.9h$): the node stays on the chord; not thin (3/5): Newton moves it off the flank; thin, the node at $3.5h$: Newton moves it, and the tip is crossed |
| a front rising from the bare base by 3 in 4; five nodes inert before the step, three on the base and two on the chord over it | the node nearer to the base goes onto it, inert; the one nearer to the front onto the front; the others stay; that first node an anchor: it stays where it is, not inert |
| a floor at rest between two symmetry planes, its middle node $7h$ above it, then $1.3h$ and $1.6h$ above it | capped and $6.1h$ from the front: lost, left out of the polyline, back on the floor by its $u$, and none lost in the next step; capped $0.4h$ from the front: not lost; $0.7h$: lost |
| the flank of the first row | the refusals of the mirror flags: without planes, one too many, one too few, each with its message, the nodes and the counts untouched |

Each scene checks the counts (most of them, that nothing else was counted), with the places after the step, the ends alive or
dead, the anchors and the inert flags its row names. The tolerances:

| Tolerance | Where | Why |
|---|---|---|
| 1e-13 | every place written from the geometry | a few ulps of quantities near 1, through Newton on linear data and the spread's sums |
| $10^{-3}h$ | along the floor, the nodes over the casing's slope | the nearest point on the slope moves them along it |
| $0.2h$ | the two held anchors of the burnt top, from the tip | they take the tip found from the top's corner, off the axis |
| between $0.01h$ and $0.2h$ off the flank | the node $h$ from the tip of sine 3/5 | Newton moves it on the bicubic, which the edge bends: the check is that it moves |
| between $10^{-5}h$ and $0.2h$ off the flank; the anchor within $2\times10^{-3}h$ of the tip | the node $3.5h$ from the tip of sine 7/25 | Newton moves it by $3.7\times10^{-4}h$ there, $0.98h$ from the tooth's axis, and the lines through the two nodes then cross $1.3\times10^{-3}h$ from the tip: figures of the test's run |
| $10^{-3}h$ | the walked end's distance from the circle | the bicubic's level lies off a circle of radius $8h$ |

The cross-check against an emulation: a Python emulation does every step node by node in the same order, the crests
and the end of a wall included, and the Fortran built with `-ffp-contract=off` must give its bits at
every step: the places, the counts, $d_0$, $k_p$ and the bends. It is not part of the ctest suite.

## Results

Measured with gfortran 13.3 on x86_64. Each program built on its own with the bounds checked (`-O0 -fcheck=all`), with
`-O2 -ffp-contract=off`, with `-O2` without OpenMP and with the release flags: the 155 checks of `test_morph_ls_nodes` and
the 131 of `test_morph_ls_nodes_end` pass at 1 and 8 threads, with the same output.

In the run of the whole suite on this machine (the release flags, `-O3 -march=native -flto`, OpenMP; 114 of 114
tests passed), both programs pass at 1 and 8 threads and the two outputs of each are the same bytes, with the closed
chain's places, $u$ and $r_0$ folded to `BFB87662AEEA056A` in both.

Against the emulation the Fortran gives its bits at every step in 106 cases, 7285 steps in all. The first 40
are the cases of the passing, the crests and the held nodes; the first 13 hold no node:

| Cases | Steps | What happens |
|---|---|---|
| the regression of a slotted grain in a casing, without and with the passing | 197 of $0.3\,h$ | with the passing, 108 nodes passed |
| the regression of a stepped grain in a casing, without and with the passing | 190 of $0.3\,h$ | with the passing, 204 nodes passed and 2 unions |
| a 7-point star shrinking | 284 | a closed chain with an anchor at each crest |
| 8 closed fronts round solids with crests | 27 of $0.3\,h$ | below |

The 8 closed fronts: two trapezoids whose two crests unite; a strip $8h$ wide whose crests unite as it is consumed
(13 steps); a right-angled crest whose side bends by 25 degrees $6h$ away, convex and concave; an edge rounded with a
radius of $8h$, whose front runs out after 18 steps (the 9 steps after it refused, the nodes unchanged); straight
crests of 140 and 60 degrees. Four of the 8 have a burning rate that varies linearly along the wall, so that their
sides turn.

Three more cases hold anchors: the slotted grain with both its anchors held (no node passed), and the stepped grain
with one of its three anchors held, then another (165 and 147 nodes passed at the others). Four of the closed
fronts run again with every anchor held, and no node passes. Fourteen more cases hold other nodes, 25 held nodes in
all, 2 of them anchors at the start: five cases of the slotted grain, three of the stepped one, four of the trapezoids
and two of the strip. A passing stops on a held node 16 times, in 10 of the 14, and 6 unions happen beside an anchor
or an open end.

Six more burn a wall whose edge reaches a symmetry plane: half a point of a 7-point star, its top flat, with the plane
on a grid line and with the plane between two lines (133 steps each); a rectangular fin burnt past the step at which it
vanishes (27 steps); half a tooth (the test's, 16 steps); and the second star and the fin mirrored. In these 40 cases
an edge's anchor goes beside an open end alive 7 times, the last node passing too, and beside another anchor 10 times.

The other 66 cases end walls ([the end of a wall](../../theory/regression/wall-nodes.md#the-end-of-a-wall)). Lengths in $h$;
the counts are the step's, summed over the steps of the cases of a row:

| Cases | Steps | Lost | Tips | Walked | Stopped | Finished | Unions |
|---|---|---|---|---|---|---|---|
| 9: half a tooth on a mirror plane, its flank leaning from the plane by 0, 2, 5, 16.36 and 25 degrees, with a flat top and sharp; turned on the grid; mirrored, the plane at the chain's last end; a placement in which the end takes the front's crossing itself | 438 | 341 | 0 | 101 | 22 | 0 | 7 |
| 2: a wall with half a tooth at each end, half angles of 16.36 and 10, then 5 and 20 degrees | 83 | 149 | 0 | 41 | 3 | 1 | 4 |
| 11: a whole tooth inside the chain, half angles from 0 to 45 degrees, with a flat top and sharp, turned on the grid, mirrored, and with the passing off | 544 | 829 | 165 | 0 | 20 | 0 | 6 |
| 4: grains on a casing, 40 and 16 long, whose ends slide on it to the end of the propellant; the bore level or leaning by 5 and 30 degrees | 178 | 127 | 22 | 0 | 0 | 0 | 0 |
| 4: half a grain on a casing, to a plane through its middle: the end on the casing slides until the plane stops it; the plane a mirror, and inert | 126 | 228 | 4 | 0 | 5 | 2 | 0 |
| 2: half a point of an 11-point star between its two mirror planes, to a round slot end | 159 | 63 | 0 | 66 | 4 | 0 | 0 |
| 9: teeth and grains of the rows above with one or both corners held | 445 | 806 | 105 | 38 | 20 | 0 | 0 |
| 1: the section of an 11-point star grain between two planes of symmetry, on a grid of 5 mm, two nodes held | 363 | 286 | 0 | 240 | 2 | 0 | 0 |
| 4: closed chains round thin rhombs of propellant, half angles of 10 to 45 degrees at the tips, the numbering starting on a tip or away from it, a corner held; two rhombs in one call | 76 | 1845 | 110 | 0 | 0 | 0 | 0 |
| 2: a wall and a rhomb of propellant apart from it, its closed chain before the wall's or after it | 117 | 4092 | 21 | 28 | 3 | 0 | 1 |
| 3: half a tooth whose planes are inert, flagged so and without flags, and with one plane of each kind | 183 | 31 | 0 | 28 | 7 | 0 | 3 |
| 2: a vertex of the front where four segments meet, on the walk to the plane and on the walk round a whole tip | 80 | 261 | 4 | 0 | 3 | 1 | 2 |
| 3: a slot of fluid opened at a whole tip of 45 degrees, and on the plane of half of it | 120 | 39 | 4 | 2 | 4 | 0 | 3 |
| 5: two anchors on a top $0.5$ wide that pass the mirror plane together, the plane at the chain's last end and at its first: free, both held, either held | 195 | 411 | 0 | 102 | 13 | 0 | 0 |
| 5: an end finished on its plane, then a union beside it, 1, 4 and 7 steps later, with a stroke of $0.5\,h$, and mirrored: every node keeps its place | 89 | 306 | 5 | 0 | 0 | 5 | 0 |
| all 66 | 3196 | 9814 | 440 | 646 | 106 | 9 | 26 |

In the 106 cases the anchors cross 8591 times and 1949 nodes pass; a step whose front is empty is refused, the
nodes unchanged, 49 times. The branches that no case reaches are the unit programs': a side of length zero at the start, a chain turning back at the start, a capped anchor at its crest, lines nearly parallel, $d_0$ zero, $d_0$ none, the near nodes taken by a nearer anchor, the near nodes stopped at a bend, the foot refused.

## Strength of the tests

Each of the 286 checks of the two programs (155 and 131) fails under at least one of 564 deliberate changes of the
module, 296 of them written for the end of a wall and 260 for the passing, the unions, the crests, hold and the open
ends, and 8 for the walk on a closed piece of the front. The two programs catch 494; of the 8 of the walk, 2 pass
them and the node step's cross-check against the emulation catches each:

| Changes | Caught | by a failed check | by a crash | by the time limit | Not caught |
|---|---|---|---|---|---|
| 564 | 494 | 488 | 5 | 1 | 70 |

The 5 crashes: the casing empty, not refused (the nearest segment of a casing with none is then read); plane points given without normals, not refused (the normals, absent, are then read); hold read without asking whether the caller passed it (the step reads an absent argument); mirror flags given without planes, not refused; that refusal without its return (the planes, absent, are then read).
A change of each of these refusals' code or message fails its check. The time limit: a lost anchor that goes but keeps its flag: the walk from the end inward then finds it again, without end.
One more change is caught by a check here and by a crash in other builds: the far end of a span across a closed
chain's start taken without the chain's length, after which the resampling writes outside an empty array; what that
write hits depends on the build and on where the output goes.

The 6 changes that drop a variable from a loop's private list or remove a reduction were each run 20 times at 8
threads. 3 are among the 488 caught, in these runs of 20 over 20 rounds (1 to 16 on another x86_64 machine, 17 to 20
on an Intel Xeon Gold 6230):

| Change | Rounds 1 to 20: runs of 20 that fail |
|---|---|
| the capped flag shared | 10, 18, 19, 20, 20, 20, 19, 19, 20, 19, 20, 20, 19, 20, 20, 20, 20, 19, 19, 20 |
| the first loop's counts not reduced | 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20 |
| the lost flag shared | 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20 |

Where the gather carries a field given at any point (the sub-steps of the start), the module reads it in place of
the bicubic. The two programs of this page give none: the 5 deliberate changes of those lines are in the list of the
sub-steps' program, where each fails a check ([Regression Sub-Steps](substep.md#strength-of-the-test)).

Three other programs of the suite reach the module. With its four public routines made to stop at their first
statement, 98 of the suite's 114 tests and the guards of the other pieces still pass: they call none of them, and no
change inside the module's procedures can show there. The 16 that do not are the five unit programs that use the
wall nodes, the two of this page, `test_morph_regression_init`, which calls the start through
`Morph_Regression_Init`, `test_morph_regression_advance`, which calls the sub-steps through
`Morph_Regression_Advance`, and `test_morph_regression_state`, which restarts regressions through both, each at 1
and 8 threads with the comparison of its two outputs, and the guard that forbids a stop in the library, which reads
the stop itself. Each of the 70 passes the two programs of this page and the start's at 1 and 8 threads, with the
outputs of the unchanged module; the three sharing changes among them were also run 20 times at 8 threads with each
of the three, and failed no run in the rounds before; in round 17 the three failed no run; in round 18 the missed
flag shared in the loop after the spread and the count of the nodes missed in that loop not reduced failed no run,
and the missed flag shared in the first loop, which that round's tally had among the caught, was not run through
them; in round 19 the three failed no run; in round 20 the missed flag shared in the loop after the spread and the
count of the nodes missed in that loop not reduced failed no run, and the missed flag shared in the first loop,
which that round's tally had among the caught, was not run through them.

The sub-steps' program, which takes the wall nodes through whole regressions, catches 4 of the 70. Each was run 20
times at 8 threads, over 18 rounds: the first 5 on the program as it was before the sub-steps of the start, the next
2 before the speed read from the sides of the wall:

| Change | Rounds 1 to 18: runs of 20 that fail | What fails |
|---|---|---|
| the missed flag shared in the first loop | 18, 20, 20, 16, 19, 18, 19, 20, 20, 20, 19, 20, 20, 20, 19, 20, 20, 20 | checks of its island: while the island burns out, nodes miss the gather in that loop. In the two programs of this page one node of `test_morph_ls_nodes_end` misses it there, and of 20 rounds of 20 runs at 8 threads, 1 run failed in round 18; 1 run failed in round 20: it is counted with the changes these two programs do not catch, which caught it in 2 runs of the 400 |
| the missed flag shared in the loop after the spread | 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20 | checks of its island: nodes miss the gather in that loop too, which no node of the two programs of this page does (a stop put there is never reached) |
| the count of the nodes missed in that loop not reduced | 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20 | the same checks |
| the spread without the lost nodes, the span's last node left out with them | 14, 9, 18, 14, 14, 20, 20, 18, 20, 20, 19, 20, 20, 20, 20, 13, 19, 20 | checks fail, the program crashes or the ranks wait for each other until the time limit: where every node of a span after the first is left out, the polyline has one point and the step reads a second, never set. At 1 thread, in rounds 2 to 4: 20, 20, 20 runs of 20 |

The other 66 pass the whole suite. In the sub-steps' program 65 of them give the output of the unchanged module; the
other 1, of the tip of the front, fails no check and changes only bits that it prints folded: those of half the
grain.

Of the 66, 7 are changes of the rules before the end of a wall, which the emulation's cases do not catch either:

| Change | Why no test fails |
|---|---|
| the ban on turning back within a step, forward and backward | in the programs the condition for turning back never holds, and the emulation's cases pass without the ban |
| the last anchor of an open chain taken as an anchor | equivalent: its contact side after reads the first node's $u$, 0, and the anchor is skipped |
| the crests' guard against a side of length zero | equivalent: that side's direction is then 0/0, a NaN, and so is the turn: no bend either, as none of this repository's builds traps invalid operations. Dropped together with the threshold written as "not at most", a NaN turn is a bend, and its check fails |
| the window's lowest place started from 0 | equivalent: the places are taken from their mean, so the lowest is at most 0; where rounding puts every one above 0, the extent stays under $3h$ either way |
| the return where a window has no principal direction | equivalent: the direction is then $(0, 0)$, every place 0, and the line stays refused |
| the line along a $d_0$ of zero | equivalent: along $(0, 0)$ its determinant with any line is 0, and the crossing refuses it: uncrossed either way |

2 are the changes of the walk that only the node step's cross-check catches; the other 57 are changes of the end of
a wall. The emulation's cases catch 29 of them, each in 1 to 49 of the 106 cases: no check of the unit programs
differs on them.

| Where | Changes that only the emulation's cases catch |
|---|---|
| the lost nodes | 2 |
| the end's walk | 3 |
| the front's crossing with the plane | 5 |
| the stop | 1 |
| the lost anchors at a tip | 2 |
| the tip of the front | 4 |
| the thin tips | 11 |
| the inert nodes | 1 |

The last 28 are caught by neither. Read from the code, each can change a result only where its row says: a place that no
scene of the programs and no case of the emulation has, or that the stages after it bring to the same bits.

| Change | It differs only |
|---|---|
| the inert test without "within $10^{-3}h$ of the body" | nowhere: it asks $\phi > 10^{-3}h$ first, so a node within $10^{-3}h$ of the body is also nearer to it than to the front |
| the inert test's return where there is no inert body | nowhere: the distance from no body is huge, and no node is inert either way |
| "there are inert bodies" taken as "there are planes" | nowhere: with mirror planes alone the distance from the inert bodies is huge, as above |
| the anchor put on the tip left marked as capped | nowhere: it is on the level, and the capped mark is read only where an anchor is not |
| the stop at a casing segment crossed beyond the end's new place | nowhere: the share is then above 1, and the end takes a stop only up to 1 |
| "every anchor beyond is behind the plane" asked without the first of them | nowhere: that one is the anchor being judged, already found behind the plane |
| the stop at a plane the end nears without passing | where the end arrives on another plane to the bit: it is then counted as stopped, in the same place |
| the stop at a plane the end is behind and moves away from | where the end, behind another plane, moves exactly parallel to it |
| the front's nearest point taken as beyond the plane only where its distance is below 0 | where that point is on the plane to the bit |
| a vertex of the front on the plane to the bit not taken as the crossing | where the front ends at such a vertex: the next segment gives the same place |
| of the vertices equally far out, the last | where two vertices of the front are equally far out to the bit |
| the walk started even where the front's nearest point is already beyond the plane | where that point is beyond the plane |
| a stencil not gathered at the last place of a Newton along a body, not refused | where the six steps before it were gathered and that place is not |
| the stop at a casing segment crossed from its right | where the end's way crosses a segment from the side without propellant |
| the stop at a casing segment crossed behind the end's start | where the line of the end's way crosses a segment, from its left, before the start |
| a capped anchor behind a mirror plane given its crest | where an anchor is still behind the plane after stage 2a: one beyond an anchor that is not |
| the anchors behind a mirror plane taken from the ends of a closed chain too | where an anchor of a closed chain is behind a mirror plane |
| the nearer end asked from the last end too | where the anchor next to the last end, behind the plane, is nearer to the first end, and the walk from the first end stopped before it |
| the nearer end asked where any anchor beyond is behind the plane | where an anchor behind the plane is nearer to the last end while another anchor of the chain is not behind it |
| the nearer end asked of every anchor but the first | where a held anchor has taken the first end's place, every other is behind the plane and the next is nearer to the last end |
| a held node that is not an anchor kept at the tip | where a held node that is not an anchor is among the lost nodes of a tip |
| of the held anchors at a tip, the last taken as the one that stays | where two held anchors and a free one are among the lost nodes of one tip |
| a held anchor put on the tip left marked as behind a mirror plane | where a held anchor behind a mirror plane is among the lost nodes of a tip |
| the walk widened past an open chain's first node | where the front walked from the chain's first node does not arrive |
| the walk widened past an open chain's last node | where the front walked to the chain's last node does not arrive |
| a node that passes across an anchor left out of the polyline | where a node passes in the step in which it is lost or within $3h$ of a thin tip |
| an inert anchor taken as a thin tip | where an inert anchor has two directions $d_0$ under the thin angle |
| the chord kept at a crossed thin tip | where a node within $3h$ of a crossed thin tip is refused its foot |

## Assessment

`test_morph_ls_nodes` checks each rule of the wall nodes on fronts where the expected places are known: to the rounding on
straight fronts and on products of lines, within the Catmull-Rom error on the circle. Every branch of the crests that
the emulation's 106 cases do not reach has a case of its own here, and the emulation carries the same bits
through whole regressions: the slotted and stepped grains, the 7-point star, the closed fronts, the held nodes and the
walls burnt onto a symmetry plane, and the ends of walls. The union beside an open end is checked by hand at both
ends, alive, dead and left behind by the front, away from the ends too, and on the tooth through the steps after it,
where a node left at its place would fold the chain. The end of a wall has a program of its own: each of its rules,
at both ends of a chain, on fronts of straight lines and circles where the places after the step are known to the
rounding or within the bicubic's error, some of them turned off the grid lines. The changes the two programs do not catch are counted and explained in [the strength of the tests](#strength-of-the-tests): equivalent ones, and paths that no scene of the two
programs reaches, most of which the sub-steps' program or the emulation's cases catch.
