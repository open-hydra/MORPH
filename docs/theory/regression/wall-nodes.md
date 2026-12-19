# Wall Nodes

The wall nodes follow the burning surface on the zero level of $\phi$: points of the wall, in chains, that move with
it from step to step. `Morph_LS_Nodes`
([`src/lib/levelset/Morph_LS_Nodes.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_Nodes.f90))
places them on the initial wall and moves them at each step onto the new zero level: Newton on the interpolant of
$\phi$, a spread that keeps their spacing along the wall, the ends of open chains slid along the inert bodies, and
the anchors, the sharp edges of the solid, kept on their crests.

<figure>
  --8<-- "docs/theory/regression/images/wall-nodes-tooth.svg"
  <figcaption>Half a tooth of propellant beside a symmetry plane, the unit test's case, burnt in 16 steps of 0.3h: the wall nodes at steps 0, 4, 8, 12 and 16 on the zero level of φ. The ends slide down the plane and along the base, and the anchor (diamond) marks the edge between the flat top and the flank until step 9, when the top, left with one side, unites with the flank. φ is the exact burnt tooth at each step; its zero level, tree and gather feed the step of the nodes in the order their contracts fix, MORPH having no regression loop yet.</figcaption>
</figure>

## The nodes

| Term | Meaning |
|---|---|
| wall node | a point of the burning wall, `x(2, nn)` its place |
| chain | nodes in order: chain $c$ runs from node `first(c)` to `first(c+1) - 1`, open or closed, with the fluid on its left and the solid on its right |
| side | the segment between two consecutive nodes of a chain |
| open end | the first or the last node of an open chain: a contact node, on an inert body (the casing or a plane), alive until its patch is consumed |
| anchor | a fixed node at a sharp edge of the solid, such as a corner of the grain; never at an open end |
| span | the part of a chain between two ends: an open chain's from its first node to its first anchor, from anchor to anchor and from its last anchor to its last node; a closed chain's from anchor to anchor, the last one through the end of the list; a closed chain without anchors from its first node round to it |
| inner node | a node of a span other than its two ends |
| $u$ | the arc coordinate of a node in its span, from 0 at its first end toward 1 at its last, set at the start |
| inert node | a node on an inert body where the propellant is gone: it moves only with its span |
| $h$ | the grid's spacing, given at the start |
| $ds$ | the stroke since the last step: how far the wall has burnt |

The nodes (`morph_ls_nodes_t`) keep their places `x`, $u$, `alive` (the two ends of each open chain), `inert` and
$h$, and at each anchor its reference ratio $r_0$ (the passing, below), its $k_p$ and, per side, its bend and $d_0$
(the crests, below): what a restart keeps.

The nodes read $\phi$ through the Catmull-Rom bicubic of the gathered $\phi$ (`Morph_LS_Fill_Gather`,
`Morph_LS_Fill_Eval`: [Fill of New Blocks](fill.md)), the same on every rank. Where the bicubic would read a node
that is not gathered, far from the zero level, $\phi$ takes the signed distance from the front (the zero level and
the tree built from it: $\phi$ only grows at a fixed point, so its sign there is the front's). That value serves only
to tell inert nodes.

## The start

`Morph_LS_Nodes_Init` takes the places `x(2, nn)`, the chains (`first(nch + 1)`, `closed(nch)`), the anchor
flags `anchor(nn)` and $h$. It sets:

- $u$ in each span from the places: the cumulated arc over the span's length, $u_k = s_k / s_m$ for the node $k$ of a
  span of $m$ sides, $s_k$ the arc from its first end; $u_k = k/m$ for a span of length zero;
- $r_0$ at each anchor: the side before it over the side after it; 0 where either has length zero;
- every open end alive, no node inert;
- at each anchor its bends and $d_0$ (the crests, below), and $k_p = x$.

## A step

`Morph_LS_Nodes_Step` moves the nodes onto a new zero level. It takes:

| Argument | What it is |
|---|---|
| `gath` | the gather of $\phi$ (`Morph_LS_Fill_Gather`), whose bicubic the nodes read |
| `front`, `tree` | its zero level (`Morph_LS_Contour`, [Front and Distance](front.md)) and the tree built from it (`Morph_AABB_Build`) |
| `ds` | the stroke since the last step, above 0 |
| `merge` | whether nodes pass across the anchors (below) |
| `cnt` | the counts of what happened, added to by each call |
| `casing`, `plane_p`, `plane_n` | the inert bodies, as `Morph_LS_Inert_Field` takes them ([Inert Bodies and Start-Up](startup.md)); `Morph_LS_Inert_Unit` makes the normals unit |
| `hold` | optional: one flag per node, the nodes an anchor stays on once there (below) |

The stages run in this order, numbered as in the module header:

```mermaid
flowchart TD
    S1["Stage 1, Newton: from the place, an anchor from kp, 5 steps, the move capped at 3 ds"]
    S2["Stage 2, the open ends: they slide along their body, or die"]
    S2b["Stage 2b, the crests: an anchor may go to the crossing of its sides' lines, kp = K cut"]
    S3["Stage 3, the cut: a node behind an inert body goes to its nearest point on it"]
    S4["Stage 4, the spread: inner nodes at u S along each span, then with merge the passing"]
    S5["Stage 5, the inner nodes: onto the body, onto the foot or 2 Newton steps, the cut again"]
    S6["Stage 6: the inert flags at the final places"]
    S1 --> S2 --> S2b --> S3 --> S4 --> S5 --> S6
```

**1. Newton.** Each node that is neither inert nor an open end starts from $S$, its place $X$ (an anchor from $k_p$,
its $K$ of the step before), and takes 5 Newton steps on the zero level of the bicubic:

$$
p \leftarrow p - \frac{v}{g_2}\,\mathbf g, \qquad g_2 = g_x g_x + g_y g_y,
$$

with $v$ the bicubic at $p$ and $\mathbf g$ its gradient; a step is skipped where $g_2 \le 10^{-14}$. The result $Y$
is the node on the level. Where a stencil node is not gathered, $Y = X$, counted (missing). Where
$\lvert Y - S\rvert > 3\,ds$, the move is cut back, $Y = S + (Y - S)\,\bigl(3\,ds / \lvert Y - S\rvert\bigr)$, counted
(capped).

**2. The open ends.** Each alive open end slides along the tangent $\mathbf t$ of the body that gives $\phi_I$ at its
place (`Morph_LS_Inert_Value`: the unit tangent of the casing's nearest segment, or $(-u_y, u_x)$ for a plane of unit
normal $u$). With $q = X + s\,\mathbf t$ and $s$ from 0, it takes six steps
$s \leftarrow s - v / (\mathbf g\cdot\mathbf t)$, each where $\lvert \mathbf g\cdot\mathbf t\rvert > 10^{-7}$, with
$s$ kept in $[-3\,ds,\ 3\,ds]$. The end stays alive if then $\lvert v\rvert < 10^{-3}\,h$, and takes $q$; else it
stays at $X$ and dies, counted (consumed): its patch is gone, and it moves no more. A stencil not gathered: it stays,
counted (missing).

**2b. The crests.** Each anchor that reached the level or was capped in stage 1 may go to the crossing of its two
sides' lines ([the crests](#the-crests), below). Each of these anchors then keeps $k_p = K$, its $Y$ of stages 1 and
2, cut onto the bodies as in stage 3.

**3. The cut.** Each node with $\phi_I < 0$, behind an inert body, goes to its nearest point on the body that gives
$\phi_I$.

**4. The spread.** Each span puts its inner nodes at the points $u\,S$ of the polyline of its nodes, $S$ its length;
the span's two ends stay. Along the polyline $Y_0, \ldots, Y_m$ of a span of $m$ sides, the cumulated arc is
$s_0 = 0$, $s_k = s_{k-1} + \sqrt{\Delta x_k \Delta x_k + \Delta y_k \Delta y_k}$, and $S = s_m$. The inner node of
coordinate $u$ goes to the arc $\tau = u\,S$, on the first side $j$ whose end arc $s_{j+1}$ is at least $\tau$:

$$
x = \frac{x_{j+1} - x_j}{s_{j+1} - s_j}\,(\tau - s_j) + x_j, \qquad y \text{ likewise},
$$

as `numpy.interp` does; a side of length zero gives $Y_j$. Every side of a span scales with its length, so a
stretching given to the nodes is kept. With `merge`, the passing ([below](#passing-nodes-across-the-anchors)) runs
at the anchors of each chain after the spread of that chain.

**5. After the spread.** Each inner node, at its place $Z$ after the spread:

- is inert if $\phi_I \le 10^{-3}\,h$ and $\phi > 10^{-3}\,h$ there: it goes to its nearest point on the body;
- else, near a crossed anchor, goes onto its foot on its side's line (the crests, below), unless the foot is farther
  from $Z$ than the anchor's $Y$;
- else takes 2 more Newton steps (a stencil not gathered: it stays at $Z$, counted missing);

and then goes through the cut again. The ends of the spans (the anchors, the open ends, the first node of a closed
chain without anchors) take their $Y$ of stages 1 to 3: an anchor at its crest from there.

**6. Inert.** The inert flag of every node is computed again at its final place.

The counts (`morph_ls_nodes_count_t`) are added to by each call:

| Count | One for each |
|---|---|
| `missing` | Newton (stages 1, 2 or 5) that read a stencil node not gathered |
| `capped` | node whose first Newton moved more than $3\,ds$ |
| `consumed` | open end that did not reach the zero level, and died |
| `passed` | node passed across an anchor |
| `merged` | union: an anchor that went |
| `crossed` | anchor moved to the crossing of its sides' lines |
| `uncrossed` | anchor left at $K$: a side without a line, lines nearly parallel, or a crossing beyond the gate |

## Passing nodes across the anchors

An anchor divides its chain into the span before it, $A$, and the span after it, $B$. The sides that touch the anchor
change as the spans grow and shrink: every side of a span scales with it in the spread, so a stretching given to the
nodes is kept. The passing (rule 7 in the module header) moves nodes from one span to the other so that the two sides
that touch the anchor keep the ratio they had.

At each anchor, with $n_A$ and $n_B$ the sides of $A$ and $B$ and $L_A$, $L_B$ their lengths from the spread, the
contact sides are

$$
d_A = (1 - u_{A})\,L_A, \qquad d_B = u_{B}\,L_B,
$$

with $u_A$ the coordinate of the last inner node of $A$ and $u_B$ that of the first inner node of $B$ ($d_A = L_A$
where $A$ has one side, $d_B = L_B$ where $B$ has one). Their ratio $R = d_A / d_B$ is compared with the anchor's
reference $r_0$, the ratio at the start or at its last passing. One node moved from $B$ to $A$ changes $d_A/d_B$ by
about $g_A$, since the anchor stays where it is on the wall ($d_A$ goes from about $L_A/n_A$ to $L_A/(n_A + 1)$, $d_B$
from $L_B/n_B$ to $L_B/(n_B - 1)$):

$$
g_A = \frac{n_A}{n_A + 1}\cdot\frac{\max(n_B - 1,\ 1)}{\max(n_B,\ 2)}, \qquad
g_B = \frac{n_B}{n_B + 1}\cdot\frac{\max(n_A - 1,\ 1)}{\max(n_A,\ 2)}.
$$

The rule:

- $R / r_0 > 1/g_A$: a node passes from $B$ to $A$;
- $R / r_0 < g_B$: a node passes from $A$ to $B$;
- in between, nothing passes.

$R$ is computed again after each node, and the passing repeats, in one direction only within a step, until the ratio
is back in the band $[g_B,\ 1/g_A]$. For two spans of 4 sides each, $g_A = g_B = 3/5$: nothing passes while
$0.6 \le R/r_0 \le 5/3$. With $r_0 = 1/2$ and equal sides, $R/r_0 = 2$ and one node passes from $B$ to $A$; the spans
then have 5 and 3 sides, $R = 0.6$, $R/r_0 = 1.2$, below the new $1/g_A = 1.8$, and the passing stops.

A passing:

1. leaves the anchor where it is on the wall and moves its role to the next node in the chain, toward the span that
   gives; the nodes passed go to the anchor's place;

2. resamples the $u$ of both spans on their new number of sides, so that each keeps its shape: the node $k$ of a span
   of $n'$ sides takes the old $u$ at $\tau = (k\,n)/n'$, $n$ the old sides,

    $$
    u'_k = u_j + (u_{j+1} - u_j)\,(\tau - j), \qquad j = \lfloor \tau \rfloor,\quad u_0 = 0,\quad u_n = 1,
    $$

    and the new anchor takes $u = 0$, the start of the span after it;

3. is counted (passed), one per node.

After the passings at an anchor, its reference $r_0$ becomes the last $R$; the new anchor and the nodes passed take
the old anchor's $Y$, the anchor flag moves, and both spans are spread again from $Y$. The new anchor takes the old
one's bends, $d_0$, $k_p$ and lines (the crests, below); the old one keeps none. An anchor whose $d_A$ or $d_B$ is not
above 0 is skipped; a reference not above 0 is set to $R$, and nothing passes.

**The union.** Where the span that would give a node has one side left (before any passing at that anchor in this
step), the anchor goes instead and the two spans become one, every node keeping its place:

$$
u \leftarrow \frac{u\,L_A}{L_A + L_B}\ \text{in } A, \qquad
u_\text{anchor} = \frac{L_A}{L_A + L_B}, \qquad
u \leftarrow \frac{L_A + u\,L_B}{L_A + L_B}\ \text{in } B.
$$

Where the giver's other end is a held node ([hold](#hold), below) or an open end of the chain still alive after stage 2
(the slide comes first), the last node passes too: the node of the anchor that went moves into the merged span. The
$u$ of the span that receives are resampled on one side more, as in a passing ($\tau = k\,n/(n + 1)$), and become the
$u$ of the merged span, which is spread again from $Y$ in the same step. Left at its place, that node would stay a
sliver away from the held node or the end, across which no node passes. Beside a symmetry plane it can do worse:
where the edge between the flat top of a star's point and its flank burns onto the plane, the top is left with one
side and its anchor goes, and the node left at its place may land on the plane on the gas side, where it is taken as
inert, and fold the chain along the plane. Beside an end consumed, before the step or in its stage 2, every node keeps
its place; a closed chain has no end.

<figure>
  --8<-- "docs/theory/regression/images/wall-nodes-passing.svg"
  <figcaption>The top of the tooth of the first figure at steps 6 to 9, its nodes numbered from the plane. At step 7 a node passes from the top to the flank: the anchor's role moves from node 3 to node 2, which takes the edge, and node 3 is spread along the flank. At step 9 the top, left with one side, unites with the flank, and node 2 passes into the merged span too, the end on the plane being alive.</figcaption>
</figure>

The union is counted (merged), and the chain's other anchors wait for the next step. A giver of one side after
passings in the same step does not unite in that step. The anchors left take the removed one's crest data: the anchor
at the far end of $A$ takes its bend after it where it has none, the anchor at the far end of $B$ its bend before it;
where $A$ has one side, the anchor at its far end takes the removed anchor's $d_0$ and bend after it, likewise where
$B$ has one side ($d_0$ and bend before it). An open end at the far end takes nothing, and the removed anchor keeps
nothing.

**The order** is the chain's, anchor after anchor: an open chain's anchors from the first; a closed chain's from the
end of its first span, the last one at the start of the first span. The next anchor sees the span the one before it
left.

## Hold

The caller may hold nodes: `hold`, an optional flag per node, such as the corners of its mesh blocks. Hold is refused
at an open end.

- An anchor on a held node stays on it: no node passes across it, it does not go in a union, and its reference
  $r_0$ is left as it is.
- A held node that is not an anchor moves with its span like the others, until a passing brings an anchor onto it:
  the passing stops there, and the anchor stays on it from then on.
- Where the span of one side whose anchor goes ends on a held node, the last node passes too, as beside an open end
  alive ([the union](#passing-nodes-across-the-anchors), above): the other span, resampled on one side more, is spread
  over both, and the node of the anchor that went moves with it in that step.
  Left at its place, that node would stay a sliver away from the held one, which no node crosses. Where the held node
  ends the span that receives, the union is the same as without hold.

## The crests

The bicubic rounds a sharp edge of the solid, and Newton alone leaves an anchor inside the rounding, off the edge.
The crest rule (rule 8 in the module header) puts the anchor back at the crossing of the lines of its two sides, read
from the nodes on either side of it.

### At the start

Each anchor keeps, per side (before it, after it):

- **its bend**: walking from the anchor toward the span's other end, the first vertex where the wall turns by more
  than 0.45 degrees,

    $$
    \theta = \operatorname{atan2}\bigl(\lvert \mathbf a \times \mathbf b\rvert,\ \mathbf a\cdot\mathbf b\bigr) >
    0.45^\circ,
    $$

    with $\mathbf a$ and $\mathbf b$ the unit directions in and out of the vertex along the walk and
    $\mathbf a\times\mathbf b = a_x b_y - a_y b_x$; a vertex with a side of length zero is no bend. $V$ is its place,
    and its line through $V$ has the normal $\mathbf n = \mathbf a$ where the vertex is concave for the solid
    ($s\,(\mathbf a \times \mathbf b) > 0$, $s = -1$ before the anchor and $+1$ after it, as a chain runs with the
    fluid on its left), else $\mathbf n = (\mathbf a + \mathbf b)/\lvert \mathbf a + \mathbf b\rvert$ (convex; as
    concave where $\mathbf a + \mathbf b$ has length zero). A point $Z$ is on or past the bend's line when
    $(Z - V)\cdot\mathbf n \ge 0$;

- **$d_0$**, the direction of that side: the principal direction of the anchor, its first neighbour and the next
  nodes within an arc of $8h$, up to the span's other end and the bend (both included); $(0, 0)$ where they have
  none.

The principal direction of points: their mean $\mathbf c$, the sums $s_{xx}$, $s_{xy}$, $s_{yy}$ of the products of
their offsets from it,

$$
\lambda = \frac{s_{xx} + s_{yy}}{2} + \sqrt{\delta\,\delta + s_{xy}\,s_{xy}}, \qquad
\delta = \frac{s_{xx} - s_{yy}}{2},
$$

and the longer of $(s_{xy},\ \lambda - s_{xx})$ and $(\lambda - s_{yy},\ s_{xy})$ (the first where they are as long),
over its length; none where that length squared is not above 0 or not finite.

### In a step

At each anchor that reached the zero level or was capped in stage 1, with $K$ its place after stages 1 and 2:

1. **The windows.** Each side takes, walking from the anchor, the nodes on the level after stage 1 (neither capped
   nor missing) with $3h \le \lvert Y - K\rvert \le 8h$. The walk ends at the first node beyond $8h$, at a node on or past the bend's
   line ($(Y - V)\cdot\mathbf n \ge 0$, or $\ge -3h$ where the bend is convex: the window stops $3h$ before a convex
   bend), or at the span's other end. Where that other end is an anchor, a node within $3h$ of its $Y$ is left out.

2. **The lines.** A window whose nodes extend at least $3h$ along their principal direction gives the line through
   their mean along it (the least-squares line), and that direction becomes the side's $d_0$ (turned where its dot
   product with the old $d_0$ is negative). A shorter window gives the line through its mean along $d_0$, and no line
   where $d_0$ is $(0, 0)$. Where a window is empty on either side, the anchor stays at $K$, and nothing is counted.

3. **The crossing.** With a line on each side, $(\mathbf c_1, \mathbf t_1)$ before the anchor and
   $(\mathbf c_2, \mathbf t_2)$ after it (point and unit direction),

    $$
    \det = \mathbf t_2 \times \mathbf t_1, \qquad
    s_1 = \frac{\mathbf t_2 \times (\mathbf c_2 - \mathbf c_1)}{\det}, \qquad
    X = \mathbf c_1 + s_1\,\mathbf t_1.
    $$

    The anchor goes to $X$, counted (crossed), where $\lvert\det\rvert \ge \sin 0.45^\circ$ (the lines turn by at
    least 0.45 degrees) and $\lvert X - K\rvert \le 3h$ (the gate). Otherwise, and where a side has no line, it stays
    at $K$, counted (uncrossed).

4. **$k_p$.** $K$, cut onto the bodies, is kept as $k_p$: the anchor's next Newton starts there, not from the crossing
   beyond the rounded level.

5. **The feet**, after the spread. Walking each span from a crossed anchor (from its $Y$), the inner nodes $Z$ with
   $\lvert Z - Y\rvert < 3h$ are near it; the walk ends at the first node $3h$ or more away, at a node on or past the
   bend's line ($(Z - V)\cdot\mathbf n \ge 0$), or at the span's other end. Where two anchors reach a node, the nearer
   takes it (the first visited where they are as near). In stage 5 such a node goes onto the side's line, to its foot
   $P = \mathbf c + \bigl((Z - \mathbf c)\cdot\mathbf t\bigr)\,\mathbf t$, unless
   $\lvert P - Z\rvert^2 > \lvert Y - Z\rvert^2$: a foot farther from the node than the crossing is refused.

<figure>
  --8<-- "docs/theory/regression/images/wall-nodes-crest.svg"
  <figcaption>The crest rule in one step at a right-angled edge of the solid burnt by 0.3h: the unit test's corner chain, φ the larger of the distances from the two edges. Newton from the anchor's kp stops at K, inside the corner that the bicubic rounds (right: the box, enlarged); the nodes 3h to 8h from K give the two lines (blue), the anchor goes to their crossing X, the burnt corner, and the nodes within 3h of X go onto the lines (teal) rather than onto the bicubic's level.</figcaption>
</figure>

A passing gives the new anchor the old one's bends, $d_0$ and $k_p$; a union gives the anchors left the removed one's
bends where they have none, and its $d_0$ and bend across a span of one side, as
[the union](#passing-nodes-across-the-anchors) says.

### The constants

| Constant | Value | Name in the code |
|---|---|---|
| Newton steps, first / after the spread | 5 / 2 | `NEWTON1`, `NEWTON2` |
| steps of an open end | 6 | `NCONTACT` |
| least $g_2$, least $\lvert \mathbf g\cdot\mathbf t\rvert$ | $10^{-14}$, $10^{-7}$ | `G2MIN`, `GTMIN` |
| largest first move | $3\,ds$ | |
| an open end on the level | $\lvert v\rvert < 10^{-3}\,h$ | |
| an inert node | $\phi_I \le 10^{-3}\,h$ and $\phi > 10^{-3}\,h$ | |
| least turn of a bend and of two lines | 0.45 degrees (its sine for the lines) | `BEND`, `SBEND` |
| arc of $d_0$ at the start | $8h$ | `RARC` |
| window | $3h$ to $8h$ from $K$ | `RIN`, `ROUT` |
| stop before a convex bend | $3h$ | `RCVX` |
| least extent of a least-squares window | $3h$ | `RLSQ` |
| gate of the crossing | $3h$ from $K$ | `RGATE` |
| near nodes, and a node near the other anchor | $3h$ | `RIN` |

## The contract

The contract that all the level-set modules share is on the [Surface Regression](index.md) page. For this module:

- **Order of operations.** The parentheses of the formulas are part of the contract, as in `Morph_LS_HJ`: built
  without fused multiply-adds (`-ffp-contract=off`), the code gives the bits of any implementation of the same
  formulas in the same order.
- **Ranks and threads.** Nothing here talks to another rank: with the same gather (and the same `hold`) on every
  rank, every rank moves the nodes to the same bits. Within a step each node is computed on its own (stages 1, 3, 5
  and 6 are OpenMP loops over the nodes; the open ends, the crests, the spread and the passing go chain after chain
  in order), so the nodes do not depend on the threads.
- **Refusals.** The routines never stop and write nothing. A refused call returns its status and leaves the nodes and
  the counts untouched. The refusals, in the order they are tried:

| Routine | Refused | Status |
|---|---|---|
| `Morph_LS_Nodes_Init` | places not `(2, nn)`, chain starts not `nch + 1`, anchor flags not one per node | `MORPH_ERR_SHAPE` |
| | a place that is not finite | `MORPH_ERR_INPUT` |
| | $h$ not finite and positive | `MORPH_ERR_INPUT` |
| | no chain | `MORPH_ERR_INPUT` |
| | chains that do not cover the nodes $1 \ldots nn$ in order | `MORPH_ERR_INPUT` |
| | an open chain of fewer than 2 nodes, or a closed one of fewer than 3 | `MORPH_ERR_INPUT` |
| | an anchor at an open end | `MORPH_ERR_INPUT` |
| `Morph_LS_Nodes_Step` | nodes not initialised | `MORPH_ERR_SHAPE` |
| | plane points without normals, or normals without points | `MORPH_ERR_SHAPE` |
| | planes that are not `(2, n)` arrays of the same size | `MORPH_ERR_SHAPE` |
| | a plane point or normal that is not finite | `MORPH_ERR_INPUT` |
| | `hold` not one flag per node | `MORPH_ERR_SHAPE` |
| | `hold` set at an open end | `MORPH_ERR_INPUT` |
| | $ds$ not finite and positive | `MORPH_ERR_INPUT` |
| | a gather whose spacing is not the nodes' $h$ | `MORPH_ERR_INPUT` |
| | an empty front | `MORPH_ERR_INPUT` |
| | a tree not built, or not built from a front of this size | `MORPH_ERR_INPUT` |
| | an empty casing | `MORPH_ERR_INPUT` |
| | a normal of length zero | `MORPH_ERR_INPUT` |
| | an open chain without casing or planes for its ends | `MORPH_ERR_INPUT` |

The caller gives the same gather and zero level on every rank, the stroke, whether nodes pass, the held nodes and the
inert bodies; the counts add up over its calls. The status codes are listed in
[Status Codes and Events](../../user/reference/status-codes.md).

## Public routines

| Routine | What it does |
|---|---|
| `Morph_LS_Nodes_Init` | the nodes from their places, chains, anchors and $h$: $u$, $r_0$, the bends, $d_0$ and $k_p$ |
| `Morph_LS_Nodes_Step` | one step of the nodes onto the zero level of a gather (the stages above) |
| `Morph_LS_Nodes_Newton` | Newton on the bicubic's zero level from a point, a given number of steps |
| `Morph_LS_Nodes_Spread` | the inner nodes of a span at the points $u\,S$ of a polyline, and its length |

The types are `morph_ls_nodes_t` (the nodes) and `morph_ls_nodes_count_t` (the counts).
[Regression Start](start.md) starts the nodes on the wall's vertices, and [Checks of a Sub-Step](checks.md) reads
their spans next to the held anchors.

Verification: [Wall Nodes](../../vv/regression/wall-nodes.md).
