# Reinitialisation

The safety reinitialisation moves the level-set field $\phi$ toward a signed distance near the front,
where $\lvert\nabla\phi\rvert = 1$, and its trigger, the mean eikonal error $E$ near the front,
decides when it runs: every run moves the zero level by a small amount, so it must not run at every
step. Both work on a whole 2-D grid and on the [grid of blocks](blocks.md), every block active or a
[narrow band](narrow-band.md). Module `Morph_LS_Reinit`
([`src/lib/levelset/Morph_LS_Reinit.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_Reinit.f90)).

## The measure E

$$
E = \frac{1}{n}\sum_{\lvert\phi_{ij}\rvert \le b} \Bigl\lvert\, \lvert\nabla\phi\rvert_{ij} - 1 \Bigr\rvert
$$

- $b$ is the band width, an argument: the sum runs over the nodes with $\lvert\phi\rvert \le b$, a
  node on the edge of that band included. (This band of values of $\phi$ is not the narrow band of
  blocks.)
- $n$ is the number of those nodes. $E = 0$ when $n = 0$, and on a grid with a single node along an
  axis, where there is no gradient to take.

The gradient takes central differences, one-sided on the nodes of an edge. Along $x$,

$$
(\partial_x\phi)_{ij} = \frac{\phi_{i+1,j} - \phi_{i-1,j}}{2h}\ \text{ inside},
\qquad
\frac{\phi_{2,j} - \phi_{1,j}}{h}
\ \text{ and }\
\frac{\phi_{n_x,j} - \phi_{n_x-1,j}}{h}\ \text{ on the edge nodes},
$$

likewise along $y$, and $\lvert\nabla\phi\rvert = \sqrt{(\partial_x\phi)^2 + (\partial_y\phi)^2}$.
The sum runs in a fixed node order, $i$ fastest, so $E$ does not depend on the number of threads.
`Morph_LS_Eikonal_Error(phi, h, band)` returns $E$ on a whole grid.

## The trigger

`Morph_LS_Reinit_If_Needed_Full` computes $E$ and reinitialises only when $E$ is above the threshold,
strictly: at $E$ equal to the threshold it does nothing. It returns $E$ and `done`; when it does not
run, $\phi$ is untouched and `done` is false. The band width, the threshold, the number of iterations
and the weight $\beta$ of the correction are the caller's.

The step alone lets $\phi$ drift from a distance where the front changes shape: in the burn-back of
[The Level-Set Step](level-set.md), where the tips of a bore round off.

<figure>
  --8<-- "docs/theory/regression/images/reinitialisation-tip.svg"
  <figcaption>The burn-back of the star-shaped bore of The Level-Set Step, the trigger called after each step: E first exceeds the threshold 0.03 after step 15 (t = 0.0625), at 0.0302, as the tips of the bore round off and the step leaves |∇φ| as low as 0.48 in the band, on their fluid side. Colour: |∇φ| at the nodes that E sums over, near the tip at the top, before and after the 4 iterations (β = 0.5), which bring E to 0.0107 and move the zero level by 0.024 h at most. The step and the trigger are chained for this figure in the order their contracts fix; MORPH has no regression loop yet.</figcaption>
</figure>

## The reinitialisation equation

The reinitialisation takes `iters` pseudo-time steps of length $\Delta\tau = 0.45\,h$ of

$$
\frac{\partial\phi}{\partial\tau} = S(\phi^0)\,\bigl(1 - \lvert\nabla\phi\rvert\bigr),
\qquad
S(\phi^0) = \frac{\phi^0}{\sqrt{(\phi^0)^2 + \lvert\nabla\phi^0\rvert^2\,h^2}}
$$

(Sussman, Smereka and Osher 1994).

- $\tau$ is a pseudo-time: $\phi$ changes, the zero level should not. Where $S \ne 0$ the steady state
  is $\lvert\nabla\phi\rvert = 1$.
- $\phi^0$ is $\phi$ when the reinitialisation starts; it does not change during the run.
- $S$ is the sign of $\phi^0$, smoothed by the grid. The gradient of $\phi^0$ in $S$ takes the
  central differences of the measure (one-sided on the edge nodes), and the code adds $10^{-30}$ under
  the root.

Each pseudo-time step is one forward-Euler step,

$$
\tilde\phi_{ij} = \phi_{ij} + 0.45\,h\,R_{ij},
\qquad
R_{ij} = -S_{ij}\,\bigl(\lvert\nabla\phi\rvert_{ij} - 1\bigr),
$$

the plain update. Here $\lvert\nabla\phi\rvert$ is Godunov's gradient on the WENO-Z derivatives of
[the level-set step](level-set.md), in the branch of a front moving along $+\mathbf n$ where
$S \ge 0$ and in the other where $S < 0$. Two corrections act at the cut nodes.

## Cut nodes and the subcell fix

A node is **cut** when $\phi^0$ changes sign, or vanishes, between it and one of its four neighbours:

$$
\phi^0_{ij}\,\phi^0_{i\pm1,j} \le 0
\quad\text{or}\quad
\phi^0_{ij}\,\phi^0_{i,j\pm1} \le 0 .
$$

The nodes of an edge are never cut. At a cut node the plain update gives way to the subcell fix of
Russo and Smereka (2000):

$$
R_{ij} = -\frac{\phi_{ij} - D_{ij}}{h},
\qquad
D_{ij} = \frac{\phi^0_{ij}}{\sqrt{g_x^2 + g_y^2}},
$$

$$
g_x = \max\left(
\frac{\lvert\phi^0_{i+1,j} - \phi^0_{i-1,j}\rvert}{2h},\
\frac{\lvert\phi^0_{i+1,j} - \phi^0_{ij}\rvert}{h},\
\frac{\lvert\phi^0_{ij} - \phi^0_{i-1,j}\rvert}{h}
\right),
$$

and $g_y$ likewise, with $10^{-30}$ under the root. $D$ estimates the signed distance of the node
from the zero level of $\phi^0$, and each step takes a cut node 45 % of the way from $\phi$ to $D$:
the zero level stays where $\phi^0$ put it.

## The correction of the zero level

With a weight $\beta > 0$, a correction follows each step at the cut nodes: the correction of the
residual displacement of the zero level of Hartmann, Meinke and Schröder (2008). Let $\tilde\phi$ be
the values of the step before any correction. For each neighbour $j$ of a cut node $i$ across a sign
change of $\phi^0$ ($\phi^0_i\,\phi^0_j < 0$), the old zero lies on the grid edge between them, and
the line through the new values $\tilde\phi_i$ and $\tilde\phi_j$ takes there the value

$$
f_j = \frac{\phi^0_j\,\tilde\phi_i - \phi^0_i\,\tilde\phi_j}{\phi^0_j - \phi^0_i},
$$

zero when the step did not move the zero level. With $n_c > 0$ such neighbours,

$$
\phi_i^{\text{new}} = \tilde\phi_i - \beta\,\lvert\nabla\tilde\phi\rvert_i\,\frac{1}{n_c}\sum_j f_j ,
$$

the gradient of $\tilde\phi$ by central differences (one-sided on the edge nodes, $10^{-30}$ under the
root). Elsewhere, and at a node cut only by a zero of $\phi^0$ ($n_c = 0$), the step stands:
$\phi^{\text{new}} = \tilde\phi$. $\beta = 0$ turns the correction off.

## One iteration

On a whole grid, `Morph_LS_Reinit_Full(phi, h, iters, beta, status)`:

1. once, from $\phi^0$: $S$, its branch, the cut nodes and $D$ (`Morph_LS_Reinit_Setup`);
2. at each of the `iters` steps:
    1. the ghosts of $\phi$, by linear extrapolation;
    2. $\tilde\phi$ at every node: the plain update, or the subcell fix at the cut nodes
       (`Morph_LS_Reinit_Advance`);
    3. with $\beta > 0$, the correction at the cut nodes from $\tilde\phi$ before any correction and
       from $\phi^0$ (`Morph_LS_Reinit_Correct`);
    4. $\phi$ takes the result.

Zero iterations leave $\phi$ untouched. The order of operations is fixed by the parentheses of the
source, as in the step: a build without fused multiply-adds (`-ffp-contract=off`) gives the bits of
any implementation of the same formulas in the same order.

## The edges of the grid and of the band

The computations at the nodes are kernels on one block with its three ghost layers,
`w(1-NG:nx+NG, 1-NG:ny+NG)`, and a flag for each of its sides W, E, S, N. A side is an **edge** when it
faces the edge of the grid or an inactive block, and there the kernels work as on the edges of the
whole grid:

- the central differences (of $S$, of the measure and of the correction's gradient) become one-sided;
- the nodes of the side are never cut, and take the plain update;
- the WENO-Z stencils of Godunov's gradient read the ghosts, extrapolated linearly.

Across the other sides the ghosts hold the neighbour's nodes. The routines on the whole grid call the
same kernels on one block with four edges; the routines on the grid of blocks call them on each active
block.

## On the grid of blocks

`Morph_LS_Reinit_Grid(grid, exch, phi, iters, beta, status)` runs the kernels of
`Morph_LS_Reinit_Full` on each active block of this rank. `Morph_LS_Halo_Fill` fills the ghosts without
the speed: the nodes of the block beyond, and the linear extrapolation toward an inactive block and at
the edge of the grid. It fills those of $\phi^0$ once, then at every step those of $\phi$ and, with the
correction, those of the step $\tilde\phi$. $\phi$ is assigned at the end only, so a refusal or a
failed exchange leaves it untouched on every rank.

With every block active, the reinitialisation on blocks gives the bits of the whole grid's, for any
blocks, any split among ranks and any number of threads.

## The reach of a band

On a band, a node's value after $k$ steps depends only on the nodes within L1 distance $4k$ of it,
counted in nodes ($\lvert i - i'\rvert + \lvert j - j'\rvert \le 4k$): WENO-Z reads 3 nodes along each
axis, the correction one more. So the nodes farther than $4k$ from every inactive node get the bits of
the whole grid started from the same $\phi$.

This bounds the number of iterations. Suppose the band has just been updated to the blocks within a
distance $M$ of the front. A node within $2h$ of the front is then farther than $M - 2h$ from every
inactive node (the L1 distance is at least the distance), so it keeps the whole grid's bits while

$$
4\,\text{iters} \le \frac{M}{h} - 2 .
$$

With the band's margin of $18.5\,h$ (the margin of the band study on
[Narrow Band](narrow-band.md#why-two-kinds-of-ghosts)), that allows up to 4 iterations.

These are distances, not values of $\phi$. Where $\lvert\nabla\phi\rvert$ is $g$ rather than 1, a band
and nodes chosen by $\lvert\phi\rvert$ reach $M/g$ and $2h/g$, and the bound becomes

$$
4\,\text{iters} \le \frac{1}{g}\left(\frac{M}{h} - 2\right).
$$

## The measure on blocks

`Morph_LS_Eikonal_Error_Grid(grid, exch, phi, band, e, status)` takes the part of each active block:
the sum $s_b$ and the count $n_b$ of its nodes in the band, in node order
(`Morph_LS_Eikonal_Terms`, the ghosts from `Morph_LS_Halo_Fill`, the edge sides as edges). Then the
exchange's ordered sum adds the parts of the active blocks in block order:

$$
E = \frac{\sum_b s_b}{\sum_b n_b},
$$

and $E = 0$ when no node is in the band. $E$ has the same bits on every rank, for any split and any
number of ranks and threads, and on one block covering the grid the bits of the whole grid. On several
blocks the additions come in another order than on the whole grid, which moves the last bits:

$$
\lvert E_{\text{blocks}} - E_{\text{whole grid}}\rvert \le 2\,(n + 1)\,u\,E,
\qquad u = 2^{-53},
$$

$n$ the number of nodes in the band. The two recursive sums of the same $n$ non-negative terms are
each within $(n-1)\,u$ of their exact value, relative, and the two divisions each within $u$: $2nuE$
at first order, below the bound by $2uE$.

## The other ranks

The three routines on blocks are collectives ([Grid of Blocks](blocks.md)): every rank calls them, in
the same order, outside any OpenMP region.

- **Shared verdicts.** Every rank checks its own arguments, and all share their verdicts in one
  allgather. When one rank refuses, every rank refuses: the refusing rank with its own message, the
  others with the code of the first refusing rank.
- **The same arguments.** `iters` and $\beta$ (`Morph_LS_Reinit_Grid`) and the threshold
  (`Morph_LS_Reinit_If_Needed_Grid`) are compared between the ranks bit for bit (the same NaN is the
  same argument). A rank given other `iters` would make another number of exchanges and leave the
  others waiting, so a rank whose values differ from rank 0's makes every rank refuse with
  `MORPH_ERR_INPUT`.
- **A shared decision.** $E$ has the same bits on every rank, so either every rank reinitialises or
  none does.

The collectives each call makes:

| Call | Allgathers | Swaps (ghost fills) | Ordered sums |
|---|---|---|---|
| `Morph_LS_Eikonal_Error_Grid` | 1 | 1 | 2 |
| `Morph_LS_Reinit_Grid`, `iters` = 0 | 1 | 0 | 0 |
| `Morph_LS_Reinit_Grid`, $\beta = 0$ | 1 | 1 + `iters` | 0 |
| `Morph_LS_Reinit_Grid`, $\beta > 0$ | 1 | 1 + 2 `iters` | 0 |

`Morph_LS_Reinit_If_Needed_Grid` makes those of the measure, one allgather for the threshold, then, when
$E$ is above the threshold, those of `Morph_LS_Reinit_Grid`. A refusal stops every rank after the
allgather of the verdicts; an exchange that fails returns its status.

## Refusals

A refused call leaves $\phi$ untouched and `done` false; a refused measure returns $E = 0$.

| Routine | `MORPH_ERR_SHAPE` | `MORPH_ERR_INPUT` | `MORPH_ERR_EXCHANGE` |
|---|---|---|---|
| `Morph_LS_Reinit_Full` | fewer than 3 nodes along an axis | $h \le 0$, `iters` < 0, $\beta < 0$ (a NaN $h$ or $\beta$ too) | |
| `Morph_LS_Reinit_If_Needed_Full` | fewer than 3 nodes along an axis, when $E$ is above the threshold | those of `Morph_LS_Reinit_Full`, when $E$ is above the threshold | |
| `Morph_LS_Eikonal_Error_Grid` | a grid not initialised; $\phi$ not of the grid's shape | | an exchange that is not the grid's |
| `Morph_LS_Reinit_Grid` | as above | `iters` < 0, $\beta < 0$ or NaN; `iters` or $\beta$ not the same on every rank | as above |
| `Morph_LS_Reinit_If_Needed_Grid` | as above | a threshold not the same on every rank; when $E$ is above the threshold, those of `Morph_LS_Reinit_Grid` | as above |

A grid not initialised (its Init refused or never called) is refused before any size of its arrays is
taken. `Morph_LS_Eikonal_Error` refuses nothing. None of the routines stops or does I/O; the codes are
listed on [Status Codes and Events](../../user/reference/status-codes.md).

## Public routines

| Routine | What it does |
|---|---|
| `Morph_LS_Eikonal_Error(phi, h, band)` | $E$ on a whole grid (a function) |
| `Morph_LS_Reinit_Full(phi, h, iters, beta, status)` | `iters` steps on a whole grid |
| `Morph_LS_Reinit_If_Needed_Full(phi, h, band, threshold, iters, beta, done, e, status)` | $E$, and the reinitialisation when $E$ is above the threshold |
| `Morph_LS_Eikonal_Terms(w, h, band, edge, s, n)` | the sum and the count of one block (kernel) |
| `Morph_LS_Reinit_Setup(p0w, h, edge, s, pos, cut, dd)` | $S$, its branch, the cut nodes and $D$ of one block, from $\phi^0$ (kernel) |
| `Morph_LS_Reinit_Advance(w, pos, s, cut, dd, h, st)` | one step of one block without the correction (kernel) |
| `Morph_LS_Reinit_Correct(stw, p0w, cut, h, beta, edge, corr)` | the correction at the cut nodes of one block (kernel) |
| `Morph_LS_Eikonal_Error_Grid(grid, exch, phi, band, e, status)` | $E$ on the grid of blocks (collective) |
| `Morph_LS_Reinit_Grid(grid, exch, phi, iters, beta, status)` | `iters` steps on the grid of blocks (collective) |
| `Morph_LS_Reinit_If_Needed_Grid(grid, exch, phi, band, threshold, iters, beta, done, e, status)` | $E$, and the reinitialisation when $E$ is above the threshold, on the grid of blocks (collective) |

The reinitialisation on a whole grid is verified on [Level-Set Kernels](../../vv/regression/level-set.md),
on blocks on [Reinitialisation on Blocks](../../vv/regression/reinitialisation.md).

## References

1. M. Sussman, P. Smereka, S. Osher, "A level set approach for computing solutions to incompressible
   two-phase flow," 1994.
2. G. Russo, P. Smereka, "A remark on computing distance functions," 2000.
3. D. Hartmann, M. Meinke, W. Schröder, "Differential equation based constrained reinitialization for
   level set methods," 2008.
