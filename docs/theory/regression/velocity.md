# Speed in the Band

The speed of the wall is known on the front, one value per segment, or on the wall itself, one value per side; the
level-set step needs a speed at every node of the band. `Morph_LS_Velocity`
(`src/lib/levelset/Morph_LS_Velocity.f90`) makes the speed linear along each segment of the front, with a slope
taken from the neighbouring segments or from the sides of the wall, and gives every node of the band the speed at
its nearest point on the front, as the speed $V$ of the level-set equation.

**Terms.** The *front* is a set of oriented segments joined at vertices, with the fluid ($\phi > 0$) on their left
([Front and Distance](front.md)). Along the front, $\text{prev}(s)$ and $\text{next}(s)$ are the segments before and
after segment $s$, where the shared vertex has exactly one segment in and one out. A *break vertex* is a vertex
across which a quantity carried by the segments has no slope: an anchor, the edge of a patch, an interface between
materials. The *band* is the set of active blocks of the grid of blocks; each *rank* holds its own active blocks in
its *slots* ([Grid of Blocks](blocks.md)).

## The speed on the front

Each segment $s$ carries a value $\bar u_s$, the mean of the speed along it, and a slope $g_s$ along the arc
(`Morph_LS_Velocity_Slopes`): the difference of its two neighbours' values over the arc between their centres,
one-sided with one neighbour, 0 with none. With $p = \text{prev}(s)$, $n = \text{next}(s)$ and $L$ the lengths:

| Neighbours that count | $g_s$ |
|---|---|
| $p$ and $n$ | $\dfrac{\bar u_n - \bar u_p}{(\frac12 L_p + L_s) + \frac12 L_n}$ |
| $n$ only | $\dfrac{\bar u_n - \bar u_s}{\frac12 L_s + \frac12 L_n}$ |
| $p$ only | $\dfrac{\bar u_s - \bar u_p}{\frac12 L_p + \frac12 L_s}$ |
| none | $0$ |

A neighbour counts when it exists and the vertex it shares with $s$ is not a break vertex. Nothing is smeared across
a break: a slope never crosses an anchor, the edge of a patch or an interface between materials.

At the point of parameter $t$ on $s$ (`Morph_LS_Velocity_At`) the speed is the value plus the slope times the arc
from the segment's centre:

$$
u_s(t) = \bar u_s + g_s\,\bigl((t - \tfrac12)\,L_s\bigr), \qquad 0 \le t \le 1 .
$$

It is linear in $t$ and symmetric about the centre, so its mean along the segment is $\bar u_s$. A value per segment
held constant would jump at every vertex; with the slope, a speed that varies linearly along a straight front is
reproduced. For a segment index outside $1 .. n_s$ (an empty front gives 0) the speed is a NaN, which shows
wherever it is used.

## The limited slopes

The slopes above take the values for smooth along the arc. For values that may jump from one segment to the next
where no break vertex marks it (the displacement of the start, [Regression Sub-Steps](substep.md)),
`Morph_LS_Velocity_Slopes` gives *limited* slopes when asked (`limited`). A value is taken at its segment's middle.
With both neighbours, $d_l = \bar u_s - \bar u_p$ and $d_r = \bar u_n - \bar u_s$, the slope of the table is cut:

$$
g_s = 0 \ \text{ where } d_l \text{ and } d_r \text{ have not the same sign}, \qquad
|g_s| \le \frac{2 \min(|d_l|, |d_r|)}{L_s} \ \text{ elsewhere} .
$$

The segment's line then stays between its two neighbours' values: it is flat at an extremum and beside a jump, and
unchanged where the values are linear.

A segment that ends a chain has one neighbour $j$, and one difference cannot tell a slope from a jump. With $m$ the
other neighbour of $j$ (not across a break vertex), and $d_1$, $d_2$ the arcs between the middles of $s$ and $j$ and
of $j$ and $m$,

$$
q_1 = \frac{\bar u_s - \bar u_j}{d_1}, \qquad q_2 = \frac{\bar u_j - \bar u_m}{d_2}, \qquad
q = q_1 + (q_1 - q_2)\,\frac{d_1}{d_1 + d_2} ,
$$

where $q$ is the slope at the middle of $s$, toward the end, of the parabola through the three values. The slope is 0
where there is no $m$ or where $q_1$, $q_2$ and $q$ have not the same sign (a jump after a flat stretch, a parabola
that turns before the end); elsewhere it is $q$ cut to

$$
|q| \le 2 \min\Bigl( |q_2|,\ \frac{|\bar u_s - \bar u_j|}{L_s},\ \frac{|\bar u_s|}{L_s} \Bigr) .
$$

The three cuts keep it within twice the slope before it (a jump after a slope is cut to that), keep the line's inner
end between $\bar u_j$ and $\bar u_s$, and keep every value of the line from the other sign than $\bar u_s$. Toward
the end the line leaves $\bar u_s$ by $|\bar u_s - \bar u_j|$ at most. Linear values that do not change sign on the
last segment keep their slope there too.

## The speed from a wall

Once the front has left the wall's first place, the speed is still asked per side of the wall, not per segment of
the front. `Morph_LS_Velocity_Wall` gives each segment of the front a value, a slope and two bounds from the wall as
it is now.

The wall is chains of nodes. A *side* joins two consecutive nodes of a chain, in a closed chain also the last node
to the first; side $k$ has the length $L_k$ and carries $V_k$, the speed at its middle. A side whose two nodes
coincide is left out of all that follows: the sides before and after it are neighbours of each other. With $p$ and
$n$ the sides before and after $k$ in its chain, and $d_p = \tfrac12 (L_p + L_k)$, $d_n = \tfrac12 (L_k + L_n)$ the
arcs between the middles,

$$
q_l = \frac{V_k - V_p}{d_p}, \qquad q_r = \frac{V_n - V_k}{d_n}, \qquad q_c = \frac{V_n - V_p}{d_p + d_n},
$$

the side has a slope $\sigma_k$ along the wall, limited, and two bounds $w^-_k \le V_k \le w^+_k$, the least and the
largest of $V_k$ and of the values of the neighbours it has:

| Side $k$ | $\sigma_k$ |
|---|---|
| two neighbours, $q_l > 0$ and $q_r > 0$ | $\min(2 q_l,\ 2 q_r,\ q_c)$ |
| two neighbours, $q_l < 0$ and $q_r < 0$ | $\max(2 q_l,\ 2 q_r,\ q_c)$ |
| two neighbours, otherwise | $0$ |
| one neighbour or none | $0$ |

The side's line at the parameter $t$ is

$$
V_k + \sigma_k\,\bigl((t - \tfrac12)\,L_k\bigr), \qquad 0 \le t \le 1,
$$

raised to $w^-_k$ where it is below it, then lowered to $w^+_k$ where it is above it. Where the two one-sided
differences agree within a factor of two the slope is the central difference $q_c$, and a speed linear along the
wall is reproduced. The slope is never more than twice either one-sided difference, and is 0 at an extremum: with
equal sides the line then ends at most at its neighbours' values; with unequal sides it could pass them, and the
bounds cut it. So where the speed jumps from one side to the next, between two materials or beside a face that does
not burn, each side's line stays between the values of its neighbours: the jump makes no overshoot beside it, and
nothing has to mark it. Between two stretches of constant speed the two sides beside the jump are flat. The end side
of an open chain is flat: one difference cannot tell a slope from a jump.

Segment $s$ of the front takes the side nearest to its middle (`Morph_LS_Seg_Closest`: the least squared distance,
the first among equal ones in the order of the sides), with $t$ the parameter of the foot on it:

- its value $\bar u_s$ is the side's line at $t$;
- its slope is $g_s = \sigma_k\,(\hat{\boldsymbol\tau}_s \cdot \hat{\mathbf e}_k)$, the side's slope as seen along the
  segment, with $\hat{\boldsymbol\tau}_s$ and $\hat{\mathbf e}_k$ the unit vectors of the segment and of the side, where
  $0 < t < 1$; where the foot is an end of the side, $g_s = 0$;
- its bounds are $u^-_s = w^-_k$ and $u^+_s = w^+_k$.

Given the bounds, `Morph_LS_Velocity_At` returns $u_s(t)$ raised to $u^-_s$ where it is below it, then lowered to
$u^+_s$ where it is above it, and `Morph_LS_Velocity_Extend` reads the speed of every node so: the speed at a node
never leaves the values of one side of the wall and of the two beside it, and has their sign. Without bounds both
routines are as described above and below.

Every segment is computed on its own (the search of the side is an OpenMP loop), so the bits do not depend on the
number of threads. The search reads every side of the wall for every segment of the front.

## The vertex rule

The nearest point of many nodes is a vertex: near a vertex, the nodes in the wedge between the normals of the two
segments that meet there all have that vertex as their nearest point. Both segments give it at the same distance,
and the tie goes to the lower index ([Front and Distance](front.md)), so without a rule every node of the wedge would
take the speed of the same segment. Where the two segments carry different speeds, at a break, the jump of the speed
would then lie on the normal of one segment instead of between the two.

`Morph_LS_Velocity_Vertex` applies the rule to a nearest point at a vertex $\mathbf v$ where the segment
$s_\text{in}$ comes in and $s_\text{out}$ goes out ($t = 1$ on $s_\text{in}$ with a next, or $t = 0$ on $s_\text{out}$
with a prev). With $\mathbf q$ the node and $\mathbf t$ the unit tangents:

$$
q' = (q_x - v_x)\,(t_{x,\text{in}} + t_{x,\text{out}}) + (q_y - v_y)\,(t_{y,\text{in}} + t_{y,\text{out}})
$$

| $q'$ | The nearest point goes to |
|---|---|
| $> 0$ | $s_\text{out}$, $t = 0$ |
| $< 0$ | $s_\text{in}$, $t = 1$ |
| $= 0$ | the lower of the two indices |

The line $q' = 0$ through $\mathbf v$ is perpendicular to $\mathbf t_\text{in} + \mathbf t_\text{out}$: it bisects
the corner that the two segments make at $\mathbf v$, and the wedge between their normals. A node on the side of
$s_\text{out}$'s normal takes $s_\text{out}$'s speed at its start, a node on the side of $s_\text{in}$'s normal takes
$s_\text{in}$'s at its end, and a node on the bisector the lower index's. Where two segments carry different speeds,
each node takes its own side's. Elsewhere (an open end, a vertex without exactly one segment in and one out, a segment
index outside $1 .. n_s$) the point stays where it is.

## The extension to the nodes

`Morph_LS_Velocity_Extend` gives every node of the rank's active blocks, node $(i, j)$ at
$\mathbf x_0 + (i-1, j-1)\,h$ as in the contour:

1. its nearest point on the front, segment $s$ and parameter $t$, from the tree of boxes (`Morph_AABB_Nearest`: the
   brute force's point, bit for bit, ties included);
2. the vertex rule;
3. $V = -u_s(t)$, within the bounds of $s$ where bounds are given.

$V$ is the speed of the level-set step, $\phi_t + V\,\lvert\nabla\phi\rvert = 0$ with $\phi > 0$ the fluid, in which a
regressing wall has $V = -(\text{regression rate}) \le 0$ ([The Level-Set Step](level-set.md)). The result,
`vls(nbn, nbn, slot)`, has the layout of $\phi$.

Each node is computed on its own (the loop over the rows of a block is an OpenMP loop), and nothing talks to another
rank: the bits of $V$ do not depend on the split of the blocks among ranks or threads.

The tree must be built from the front given (`Morph_AABB_Build`): a tree of another number of segments is refused,
but one built from another front of the same size is not seen.

<figure>
  --8<-- "docs/theory/regression/images/velocity-extension.svg"
  <figcaption>A front of two materials, the fluid inside: a straight base of 4 segments and a dome of 12, with break vertices at the two corners where they meet (dots). Left: the value of each segment and the speed along it, linear with the slope from its neighbours: one straight line along the base, joined pieces along the dome, a jump at each break. Right: −V at the 1536 nodes of the 24 blocks within 7h of the front, the speed at each node's nearest point on the front: constant along the normals, and split along the bisector of each corner by the vertex rule.</figcaption>
</figure>

## Contract

The contract that the level-set modules share is on [Surface Regression](index.md). What is specific here:

- **Order of operations.** The parentheses of the formulas are part of the contract, as in `Morph_LS_HJ`: a build
  without fused multiply-adds gives the bits of any implementation of the same formulas in the same order.
- **The other ranks.** Nothing here talks to another rank. The front and its values are the same on every rank (the
  front of `Morph_LS_Contour` is), so every verdict that depends on them is the same on every rank. A `vls` of
  another shape is refused on its rank only: the step checks the shapes of all the ranks together.
- **Refusals** leave the results untouched; nothing stops, nothing is written.
- **Left to the caller.** The value of each segment, the break vertices of the front, and the tree built from the
  front given; for the speed from a wall, the wall's nodes in chains and one value per side.

| Routine | Status | Refused |
|---|---|---|
| `Morph_LS_Velocity_Slopes` | `MORPH_ERR_SHAPE` | values or slopes not as long as the front |
| | `MORPH_ERR_INPUT` | a value that is not finite |
| `Morph_LS_Velocity_Wall` | `MORPH_ERR_SHAPE` | values, slopes or bounds not as long as the front; a wall whose arrays do not agree (nodes not $2 \times n$; chain starts not one more than the chains, not from 1 to $n + 1$ or going back; values not one per side) |
| | `MORPH_ERR_INPUT` | a node or a value that is not finite; a segment of the front that finds no side (no side with a length, or a distance that is not finite) |
| `Morph_LS_Velocity_Extend` | `MORPH_ERR_SHAPE` | a grid not initialised; a `vls` that is not the grid's on this rank; values, slopes or a bound given not as long as the front |
| | `MORPH_ERR_INPUT` | an empty front; a tree not built or of another size; a value or a slope that is not finite |

The slopes of an empty front, and the speed from a wall on an empty front, have nothing to do: no refusal.

## Public routines

| Routine | What it does |
|---|---|
| `Morph_LS_Velocity_Slopes` | the slope of each segment from its neighbours' values; limited when `limited` is given true |
| `Morph_LS_Velocity_Wall` | the value, the slope and the bounds of each segment from the sides of a wall |
| `Morph_LS_Velocity_At` | the speed at the point of parameter $t$ on segment $s$, within its bounds where given |
| `Morph_LS_Velocity_Vertex` | the vertex rule: the nearest point moved to the segment on the node's side |
| `Morph_LS_Velocity_Extend` | $V$ at every node of the rank's active blocks |

The start-up gives the displacement of a node by the same linear reconstruction
([Inert Bodies and Start-Up](startup.md)).

Verification: [Speed in the Band](../../vv/regression/velocity.md).
