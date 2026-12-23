# The Line Law

Under `nodeshift`, the nodes of one block face move by a given displacement (in FUSS, the recession of an ablating
wall over the step), the opposite face stays put, and the nodes between them follow the deformation. With
`interior = line`, the default, each grid line between the two faces is compressed uniformly, on its own.
`morph_motion_nodeshift_t` is in `src/lib/motion/Morph_Motion_Nodeshift.f90`.

## The receding face

The face is named by `dir`, the grid direction of the lines that end on it (1 = $i$, 2 = $j$, 3 = $k$), and `side`
(1 = the low-index face, 2 = the high-index face). `disp(a, b)` is the displacement of the surface node of the line at
the transverse node indices $(a, b)$: $(j, k)$ for `dir` 1, $(i, k)$ for 2, $(i, j)$ for 3. The caller supplies it at
every step; the driver's `Morph_Run` computes it once from a velocity and an optional bump
([Receding Face](../../user/nodeshift.md)).

## The law

Let the line have the nodes $\mathbf{x}_0, \dots, \mathbf{x}_n$ from the pinned end, with the arc lengths, summed
over the previous positions,

$$
s_m = \sum_{l=1}^{m} \lvert \mathbf{x}_l - \mathbf{x}_{l-1} \rvert,
\qquad L = s_n .
$$

Node $m$ moves by

$$
\boldsymbol\delta_m = \mathbf{d}\,\frac{s_m}{L}.
$$

Every cell of the line therefore shrinks by the same fraction $\lvert\mathbf{d}\rvert/L$: a graded mesh keeps its
grading, and no cell can invert before the whole line is consumed. $s_m$ and $L$ come from the same sum, so
$s_n/L = 1$ bit for bit: the surface node moves by exactly $\mathbf{d}$, and the pinned node by exactly nothing. Each
line moves on its own: a displacement that varies across the face is imprinted, scaled by $s/L$, on every node plane
between the two faces.

<figure>
  --8<-- "docs/theory/images/line-law-cell-ratios.svg"
  <figcaption>Each cell's length after the 20 steps of the driver's bump case over its length as read, along the seven grid lines of block 1's middle k plane. The line law shrinks every cell of a line by the same fraction, to four digits, from 0.49 on the centre line to 0.72 on the edges; the smoothed interior shrinks the cells next to the face more, to 0.23 on the centre line.</figcaption>
</figure>

The law displaces incrementally, from `node_old`, like the translation law, so a restart needs nothing beyond the mesh
in the solution file.

## A line consumed

A line whose length would drop to $\lvert\mathbf{d}\rvert$ or less,

$$
L - \lvert\mathbf{d}\rvert \le 0,
$$

stops the step with `MORPH_ERR_NEGVOL` and the message `nodeshift: the displacement consumes a whole grid line`. The
law returns a status and never stops; the caller decides. The status points at the first such line: its two
transverse node indices and its direction, in place of a cell.

## Exact zeros

A displacement that is zero everywhere leaves every node bit-identical: the law returns before computing anything.
The swept-volume fill needs that to give exact zeros, and a line whose surface node does not move is skipped.

## FUSS's law, unchanged

The line law is FUSS's law since its plan 08, and the default, so that FUSS's regression references hold bit for bit.
The smoothed interior did not change its arithmetic (only the search for the consumed line moved into a procedure of
its own): a build of the commit before it, `ae699fc`, writes the same bytes for the `nodeshift` driver case and for the
output of `test_morph_nodeshift` (checked on 2026-10-27), up to the cell volume evaluated with FUSS's expression,
which since moves the volumes in their last digits; the GCL residuals of both move with them, staying at round-off
(`test_morph_nodeshift`, face i-high: 4.04e-16 to 3.27e-16); the nodes are the same bits.

See also: [Smoothed Interior](smoothing.md), and the tests in [Geometry and GCL](../../vv/geometry.md) and
[Driver Cases](../../vv/driver.md).
