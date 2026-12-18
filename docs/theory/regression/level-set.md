# The Level-Set Step

One step of the level-set equation over a whole 2-D grid of nodes, which moves the front, the zero
level of the level-set field, at the speed given at each node: fifth-order WENO-Z one-sided
derivatives, Godunov's upwind Hamiltonian and the three-stage strong-stability-preserving (SSP)
Runge-Kutta step of Shu and Osher. With the [reinitialisation](reinitialisation.md), these kernels are
the first pieces of the surface regression: the step is how it moves the burning wall. They are in
`Morph_LS_HJ`
([`src/lib/levelset/Morph_LS_HJ.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/levelset/Morph_LS_HJ.f90)),
and the [grid of blocks](blocks.md) calls them stage by stage.

## The equation

$$
\frac{\partial \phi}{\partial t} + V\,\lvert\nabla\phi\rvert = 0
$$

- $\phi$ is the level-set field, known at the nodes: $\phi < 0$ in the solid, $\phi > 0$ in the
  fluid. The **front** is its zero level: the burning wall.
- $\mathbf n = \nabla\phi/\lvert\nabla\phi\rvert$ is the normal of the level sets. It points into
  the fluid.
- $V$ is the speed of the level sets along $\mathbf n$, given at each node. A regressing wall has
  $V = -(\text{regression rate}) \le 0$: it moves along $-\mathbf n$, into the solid.

The nodes form a uniform grid of $n_x \times n_y$ nodes and spacing $h$. The step reads no node
position, only $h$.

<figure>
  --8<-- "docs/theory/regression/images/level-set-burnback.svg"
  <figcaption>The zero level of φ every 0.05 in time, from blue (t = 0) to amber (t = 0.30), as Morph_LS_HJ_Step_Full moves the wall of a tube of propellant (grey) with a star-shaped bore, burning on the bore and on its outer surface at a uniform rate: V = −1 at every node of the whole grid, 160 × 160 nodes, h = 1/64, the outer radius 1. The tips of the bore round off, the notches between them stay sharp, and between t = 0.20 and 0.25 the two walls meet at the tips and leave five islands of propellant, which burn out (at t = 0.30 two of them also leave a speck round a single node at a cusp); every vertex lies within 0.53 h of the exact front, the wall moved by t along its normal, the farthest on the rounded tips.</figcaption>
</figure>

## The arrays and their ghosts

The kernels work on one array of interior nodes $1 \dots n_x$, $1 \dots n_y$ with
`MORPH_LS_NG` = 3 ghost layers on each side of each axis, `u(1-NG:nx+NG, 1-NG:ny+NG)`: the WENO-Z
stencil reaches three nodes. The kernels do not care who fills the ghosts.

On a whole grid the ghosts are the linear extrapolation of the last two nodes of each line
(`Morph_LS_Ghosts_Extrap` for one side, `Morph_LS_Ghosts_Extrap_All` for all four). Along $x$,
for $k = 1, 2, 3$,

$$
u_{1-k} = u_1 - k\,(u_2 - u_1),
\qquad
u_{n_x+k} = u_{n_x} + k\,(u_{n_x} - u_{n_x-1}),
$$

and likewise along $y$. Only the lines across the interior are filled: the corner ghosts are left as
they are, since no stencil reads them. The extrapolation needs at least two nodes along the axis.

Elsewhere the ghosts come from other places. Between two stages a grid of blocks copies them from the
neighbouring blocks ([Grid of Blocks](blocks.md)). Toward a block that does not move,
`Morph_LS_Ghosts_Upwind` builds them from the block's own nodes and the speed
([Narrow Band](narrow-band.md)).

## One-sided derivatives: WENO-Z

At a node $i$ of a line, with the backward differences $D_m = (u_m - u_{m-1})/h$, the derivative
from the left, $\phi_x^-$, and the derivative from the right, $\phi_x^+$, are

$$
\phi_x^- = W\bigl(D_{i-2},\,D_{i-1},\,D_i,\,D_{i+1},\,D_{i+2}\bigr),
\qquad
\phi_x^+ = W\bigl(D_{i+3},\,D_{i+2},\,D_{i+1},\,D_i,\,D_{i-1}\bigr).
$$

$\phi_x^-$ reads the nodes $i-3$ to $i+2$, $\phi_x^+$ the nodes $i-2$ to $i+3$: three nodes on each
side, the depth of the ghosts. The same holds along $y$ with $\phi_y^\pm$.

$W(v_1, \dots, v_5)$, with $v_3$ the central difference, combines three third-order candidates,

$$
p_1 = \frac{2v_1 - 7v_2 + 11v_3}{6},
\qquad
p_2 = \frac{-v_2 + 5v_3 + 2v_4}{6},
\qquad
p_3 = \frac{2v_3 + 5v_4 - v_5}{6},
$$

with the weights of WENO-Z (Borges et al. 2008). The smoothness indicators of the candidates are

$$
\begin{aligned}
\beta_1 &= \tfrac{13}{12}\,(v_1 - 2v_2 + v_3)^2 + \tfrac14\,(v_1 - 4v_2 + 3v_3)^2,\\
\beta_2 &= \tfrac{13}{12}\,(v_2 - 2v_3 + v_4)^2 + \tfrac14\,(v_2 - v_4)^2,\\
\beta_3 &= \tfrac{13}{12}\,(v_3 - 2v_4 + v_5)^2 + \tfrac14\,(3v_3 - 4v_4 + v_5)^2,
\end{aligned}
$$

and the weights and the value are

$$
\alpha_k = c_k\left[1 + \left(\frac{\tau_5}{\beta_k + \varepsilon}\right)^{2}\right],
\qquad
c = (0.1,\ 0.6,\ 0.3),
\qquad
\tau_5 = \lvert\beta_1 - \beta_3\rvert,
\qquad
\varepsilon = 10^{-6}\,\max_k v_k^2 + 10^{-40},
$$

$$
W = \frac{\alpha_1 p_1 + \alpha_2 p_2 + \alpha_3 p_3}{\alpha_1 + \alpha_2 + \alpha_3} .
$$

- **Weights free of units.** $\varepsilon$ scales with the data, as the $\beta_k$ do, so the weights
  do not depend on the units of $\phi$. A fixed $\varepsilon$ would change them when $\phi$ is
  rescaled.
- **Flat data.** When the five differences vanish, the $10^{-40}$ keeps $\varepsilon$ positive, and
  $W = 0$ rather than $0/0$.
- **Cubic data.** Each candidate is exact on a cubic, so on a cubic $W$ returns the exact derivative,
  up to rounding.

## Godunov's Hamiltonian

From the four one-sided derivatives of a node,

$$
\lvert\nabla\phi\rvert = \sqrt{G\bigl(\phi_x^-,\,\phi_x^+\bigr) + G\bigl(\phi_y^-,\,\phi_y^+\bigr)},
$$

$$
G(a, b) =
\begin{cases}
\max\bigl(\max(a, 0)^2,\ \min(b, 0)^2\bigr) & \text{where the front moves along } +\mathbf n,\\[4pt]
\max\bigl(\min(a, 0)^2,\ \max(b, 0)^2\bigr) & \text{where it moves along } -\mathbf n.
\end{cases}
$$

The branch follows the direction of the motion, so that each axis takes its derivatives upwind. The
caller says which branch applies at each node (`pos`). The rate of the step takes the first branch
where $V > 0$ and the second elsewhere:

$$
L(\phi) = -V\,\lvert\nabla\phi\rvert .
$$

Where $V = 0$ the branch cannot matter: the rate is then a zero whose sign comes from $V$ alone, since
$\lvert\nabla\phi\rvert \ge 0$.

## The Runge-Kutta step

One step of length $\Delta t$ takes three stages (Shu and Osher):

$$
\begin{aligned}
u^{(1)} &= u^n + \Delta t\,L(u^n),\\
u^{(2)} &= \tfrac34\,u^n + \tfrac14\bigl(u^{(1)} + \Delta t\,L(u^{(1)})\bigr),\\
u^{n+1} &= \tfrac13\,u^n + \tfrac23\bigl(u^{(2)} + \Delta t\,L(u^{(2)})\bigr).
\end{aligned}
$$

Each stage evaluates $L$ at the interior nodes after the ghosts of the stage's state are filled.

- `Morph_LS_HJ_Step_Full` makes one step over a whole grid, the ghosts extrapolated before each
  stage.
- A grid of blocks fills its ghosts from the other blocks between the stages, so the stages are also
  exposed one by one: fill the ghosts, `Morph_LS_Rate` (the rate $L$), `Morph_LS_RK3_Combine`
  (stage 1, 2 or 3, in place on the stage's state, with $u^n$ kept aside).
- In the code $u^n/3$ is a division by 3, and the factor $2/3$ is the double nearest to two thirds.
- The time step $\Delta t \ge 0$ is the caller's choice: the step checks no stability limit.

## What the step guarantees

The contract shared by all the level-set modules is on [Surface Regression](index.md). For the step:

- **A fixed order of operations.** Every sum and product is written in the order the parentheses of
  the source show. A build without fused multiply-adds (`-ffp-contract=off`) gives the same bits as
  any other implementation that evaluates the same formulas in the same order; a build that fuses
  them differs in the last bits.
- **The same bits at any number of threads.** Every node is computed from the previous stage alone,
  with no reduction.
- **A zero velocity leaves $\phi$ untouched, bit for bit.** When $V = 0$ at every node (+0 or
  −0), `Morph_LS_HJ_Step_Full` returns before computing anything. The stage arithmetic alone would
  move the last bits of $\phi$, and a $V$ of −0 would make the rate +0 and turn the −0 of a node on
  the front into +0.
- **Refusals leave $\phi$ untouched.** `MORPH_ERR_SHAPE`: $\phi$ and $V$ of different shapes, or
  fewer than 2 nodes along an axis. `MORPH_ERR_INPUT`: $h \le 0$ or $\Delta t < 0$ (a NaN among
  them too). The kernels never stop and do no I/O.

## Public routines

| Routine | What it does |
|---|---|
| `MORPH_LS_NG` | the number of ghost layers, 3 (a parameter) |
| `Morph_LS_WenoZ(v1, v2, v3, v4, v5)` | the WENO-Z value of a derivative from five differences (elemental) |
| `Morph_LS_Ghosts_Extrap(u, axis, side)` | the ghosts of one side by linear extrapolation |
| `Morph_LS_Ghosts_Extrap_All(u)` | the ghosts of all four sides: those of a whole grid |
| `Morph_LS_Ghosts_Upwind(u, v, axis, side)` | the ghosts of one side toward a block that does not move ([Narrow Band](narrow-band.md)) |
| `Morph_LS_Derivs(u, axis, h, dm, dp)` | $\phi^-$ and $\phi^+$ along one axis at every interior node |
| `Morph_LS_Godunov(dmx, dpx, dmy, dpy, pos)` | Godunov's gradient norm from the one-sided derivatives (elemental) |
| `Morph_LS_Grad_Godunov(u, pos, h, g)` | Godunov's gradient norm at the interior nodes |
| `Morph_LS_Rate(u, vls, h, rate)` | the rate $L(u) = -V$ times the gradient norm, branch $V > 0$ |
| `Morph_LS_RK3_Combine(stage, u0, rate, dt, us)` | one stage of the step, in place |
| `Morph_LS_HJ_Step_Full(phi, vls, h, dt, status)` | one step over a whole grid |

The verification of these kernels is on [Level-Set Kernels](../../vv/regression/level-set.md), and
that of the step on blocks against this one on [Grid of Blocks](../../vv/regression/blocks.md).

## References

1. C.-W. Shu, S. Osher, "Efficient implementation of essentially non-oscillatory shock-capturing
   schemes," 1988.
2. R. Borges, M. Carmona, B. Costa, W. S. Don, "An improved weighted essentially non-oscillatory
   scheme for hyperbolic conservation laws," 2008.
