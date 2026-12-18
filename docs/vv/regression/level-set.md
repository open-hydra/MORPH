# Level-Set Kernels

`test_morph_ls` verifies the level-set kernels on whole 2-D grids: the WENO-Z derivatives, Godunov's
Hamiltonian and the Runge-Kutta step of `Morph_LS_HJ`, and the measure, the trigger and the
reinitialisation of `Morph_LS_Reinit`. The unit program is `test/unit/test_morph_ls.f90`. ctest runs it
at 1 and 8 threads (`unit_test_morph_ls_omp1`, `unit_test_morph_ls_omp8`) and compares the two outputs
byte for byte (`unit_test_morph_ls_threads_identical`), all three with the label `unit`:

```bash
ctest --test-dir build -R 'unit_test_morph_ls_(omp|threads)'
```

The method is on [The Level-Set Step](../../theory/regression/level-set.md) and
[Reinitialisation](../../theory/regression/reinitialisation.md); how the regression is verified in
general is on [Surface Regression](index.md).

## Setup

Every grid has the spacing $h = 1/32$, with origins and slopes that are powers of two. The data are
then dyadic, so the checks marked exact are exact by construction, in any build. Where a bound is not
exact, the test gives its mechanism next to it, with the measurement. A NaN fails every check.

**The step** (`Morph_LS_HJ`):

| Check | Data | Reference |
|---|---|---|
| WENO-Z, cubic | a cubic along $x$ with dyadic coefficients, 40 × 3 nodes | the exact derivative, at the nodes whose stencils reach no ghost: each candidate is exact on a cubic, so only rounding remains (below 4 eps of the derivative a priori); bound 8 eps of the largest derivative |
| WENO-Z, jump | the differences 0, 0, 0, 0, 1 | the closed form of the weights: the indicators are 0, 0 and 4/3, so $\tau_5 = 4/3$ and $\varepsilon = 10^{-6}$, and the value is the third candidate, −1/6, times $\alpha_3/(\alpha_1 + \alpha_2 + \alpha_3)$: $-8.04 \times 10^{-14}$; bound 32 eps relative |
| WENO-Z, flat | constant data | 0, not 0/0 |
| WENO-Z, scaled | five rough differences, then the same times $2^{20}$ and $2^{-20}$ | the value scaled, bit for bit: a power-of-two factor commutes with rounding once $\varepsilon$ scales with the data |
| Godunov, linear | slopes 2 and −1/2, 20 × 17 nodes | $\sqrt{4.25}$ at every node, edges included, in both branches, exactly: the extrapolated ghosts of a linear field are exact |
| Godunov, valley | $\phi = \lvert x - x_v\rvert$, the bottom on a node | at the bottom, 0 exactly for a front moving along $+\mathbf n$, and 1 for one moving along $-\mathbf n$ up to the weight of the stencils that cross the bottom; bound $10^{-12}$ |
| step, plane | a plane front of unit slope, $V = -1$, $\Delta t = h/4$ | $\phi + \Delta t$, up to the rounding of the last two stages; bound 4 eps of max $\lvert\phi\rvert$ |
| step, cubic | $p(s) = s^3/8 + s/2 - 1/16$ along $x$ and along $y$, $V = -1$, $\Delta t = h/4$ | $p(s + \Delta t)$: on a cubic the step applies $1 + \Delta t D + (\Delta t D)^2/2 + (\Delta t D)^3/6$, $D$ the exact derivative, the complete Taylor series of $p(s + \Delta t)$; at the nodes that the extrapolated ghosts do not reach within the step (9 from each edge); bound 8 eps of max $\lvert\phi\rvert$ |
| step, zero velocity | the circle below with $V = {+0}$, then with $V = -0$ and a node at −0 | $\phi$ untouched, bit for bit, the −0 included |
| circle | radius 1 (32 $h$), centred on a node away from the grid's centre, 117 × 113 nodes; solid inside, then fluid inside; $V = -1$ over a stroke of $h$ in sub-steps of $h/4$, $h/10$ and $h/100$ | the exact $\phi_0 + t$ at the nodes within $2h$ of the front: the error must not depend on the sub-step (bound $10^{-3}$, relative) and must stay below $10^{-6}\,h$ |

**The measure and the reinitialisation** (`Morph_LS_Reinit`), with the band width $2h$, the threshold
0.03, 4 iterations and $\beta = 0.5$ unless stated:

| Check | Data | Reference |
|---|---|---|
| $E$, linear | a linear field of unit slope | 0 exactly; 0 also with no node in the band |
| $E$, quadratic | $(x^2 - 1)/2$, flat in $y$, on $-2 \le x \le 2$ | 1/32 exactly: central differences are exact on a quadratic; also with the band's edge on a node ($\lvert\phi\rvert = 124/2048$), which counts |
| trigger | the quadratic, $E = 1/32$ | not run at a threshold of 1/32, run at 0.03 |
| reinitialisation, plane | the signed distance of a plane along $x$ and along $y$, a quarter of $h$ off a node | a fixed point, bit for bit: Godunov's gradient is 1 exactly, the subcell distance is $\phi$ itself, and the correction vanishes |
| reinitialisation, −0 | a valley in $y$, $\phi = \lvert y - y_0\rvert + (x - x_0)/2$, an edge node at the bottom set to −0 | the −0 stays: the branch of $S \ge 0$ sees a gradient of 1/2, so the update is −0 |
| reinitialisation, circle | the circle's signed distance | $E$ below the threshold: not run, $\phi$ untouched bit for bit |
| reinitialisation, distorted | the circle's distance times $1 + x/8$: the circle's zero level, a gradient between 0.78 and 1.23 | $E$ back below the threshold; the zero crossings along the grid edges moved by $5 \times 10^{-3}\,h$ at most; the $E$ and the sum of $\phi$ recorded when the kernels were written, within $10^{-10}$ relative |
| refusals | small fields | the step refuses a $V$ of another shape and a single node along an axis (`MORPH_ERR_SHAPE`), $h = 0$ and $\Delta t < 0$ (`MORPH_ERR_INPUT`); the reinitialisation refuses fewer than 3 nodes along an axis (`MORPH_ERR_SHAPE`), `iters` < 0, $h = 0$ and $\beta < 0$ (`MORPH_ERR_INPUT`), and leaves $\phi$ untouched with zero iterations; $E$ of a single node along an axis is 0 |

## Results

The measurements were made with gfortran 13.3 on aarch64 and the release flags. The last column comes
from the run of the suite made for these pages (gfortran 13.3 on x86_64, `-O3 -march=native -flto`): all
40 checks pass at 1 and 8 threads, and the two outputs (`build/test/unit/test_morph_ls.omp1.out` and
`.omp8.out`) are identical.

**The step:**

| Check | Bound | Measured (aarch64) | This run (x86_64) |
|---|---|---|---|
| WENO-Z, cubic: largest error | 8 eps of the largest derivative | 0.58 eps | $1.110 \times 10^{-16}$, 0.58 eps |
| WENO-Z, jump: against the closed form | 32 eps relative | within 1 eps | 0.71 eps |
| WENO-Z, flat | 0 | 0 | 0 |
| WENO-Z, data scaled by $2^{20}$ and $2^{-20}$ | bit for bit | the value scaled, bit for bit | the same |
| Godunov, linear field, both branches | exact | exact at every node | exact |
| Godunov, valley, front along $+\mathbf n$ | 0 exactly | 0 | 0 |
| Godunov, valley, front along $-\mathbf n$ | 1 within $10^{-12}$ | $1 - 2.08 \times 10^{-13}$ | $1 - 2.0828 \times 10^{-13}$ |
| step, plane front: $\phi + \Delta t$ | 4 eps of max $\lvert\phi\rvert$ | exact | 0 |
| step, cubic profile: $p(s + \Delta t)$ | 8 eps of max $\lvert\phi\rvert$ | exact; a second-order step misses $5.96 \times 10^{-8}$ | 0 |
| step, zero velocity, +0 and −0 | bit for bit | $\phi$ untouched | $\phi$ untouched |
| circle, solid inside: largest error within $2h$ | $10^{-6}\,h$ | $1.50 \times 10^{-8}\,h$ | $1.4999 \times 10^{-8}\,h$ |
| circle, fluid inside: largest error within $2h$ | $10^{-6}\,h$ | $1.75 \times 10^{-8}\,h$ | $1.7500 \times 10^{-8}\,h$ |
| circle: spread of the error over the three sub-steps | $10^{-3}$, relative | within $5.5 \times 10^{-6}$ | $4.856 \times 10^{-6}$ (solid inside), $5.456 \times 10^{-6}$ (fluid inside) |

On the circle, the spread of the error over the sub-steps is the time error, and the error itself is
the spatial error of the fifth-order derivatives.

**The measure and the reinitialisation:**

| Check | Bound | Measured (aarch64) | This run (x86_64) |
|---|---|---|---|
| $E$ of a linear field of unit slope | 0 exactly | 0 | 0 |
| $E$ of $(x^2 - 1)/2$ | 1/32 exactly | 1/32 | 1/32 |
| trigger | runs only strictly above the threshold | as required | as required |
| reinitialisation of a plane | bit for bit | a fixed point | a fixed point |
| reinitialisation, edge node at −0 | stays −0 | keeps its sign | keeps its sign |
| reinitialisation of the circle's distance | not run below 0.03 | $E = 1.22 \times 10^{-4}$: not run | $E = 1.2207 \times 10^{-4}$: not run |
| distorted field: $E$ after 4 iterations | below 0.03 | from 0.0799 to 0.0226 | from $7.9926 \times 10^{-2}$ to $2.2633461533705723 \times 10^{-2}$ |
| distorted field: largest move of a zero crossing | $5 \times 10^{-3}\,h$ | $1.074 \times 10^{-3}\,h$ | $1.0738 \times 10^{-3}\,h$ |
| distorted field: the recorded $E$ and sum of $\phi$ | $10^{-10}$, relative | within $10^{-10}$ | 0 and 0 |

**The recorded values.** The $E$ and the sum of $\phi$ after the reinitialisation of the distorted field
were recorded when the kernels were written (gfortran 13.3, aarch64, release flags). Other builds round
differently: five gfortran builds (`-O0` to `-O3`, fused multiply-adds on and off) moved them by
$3.1 \times 10^{-16}$ and 0, relative, and a compiler that sums in another order could move them by
$8.9 \times 10^{-14}$ and $2.1 \times 10^{-12}$ at worst ($(n-1)\,\text{eps}/2 \cdot \sum\lvert x\rvert / \lvert\sum x\rvert$, with $n$ = 800 and 13221
terms). The bound, $10^{-10}$, is 47 times the larger.

## Strength of the test

The test was tried against deliberate changes of the kernels, each a small edit of the code that a
good test should notice (the edge gradient zeroed, for instance):

| Checks | Deliberate changes | Fail the test | Cannot change any result |
|---|---|---|---|
| 40 | 67 | 66 | 1 |

- Each of the test's 40 checks fails under at least one of the 67 changes, and 66 of the 67 fail the
  test.
- This holds before and after the reinitialisation's kernels were shared with the grid of blocks, when
  the routines on the whole grid began to call the block kernels with four edges. One change had to be
  re-aimed: it took the correction's gradient from $\phi$ before the step, which the shared kernel no
  longer receives, and now takes it from $\phi^0$.
- 38 of the 67 move the two recorded values, the least by $5.8 \times 10^{-8}$ (the edge gradient
  zeroed), against the bound of $10^{-10}$.
- The other change cannot change any result: the Godunov branch at the nodes where $V = 0$, whose rate
  $-V\,\lvert\nabla\phi\rvert$ is a zero whose sign comes from $V$ alone
  ($\lvert\nabla\phi\rvert \ge 0$).

## Assessment

The kernels give every result that exact arithmetic fixes on this dyadic data: the derivative of a
cubic up to rounding, Godunov's gradient of a linear field in both branches, the step of a plane and of
a cubic profile (which only a third-order step gets right), the measure, and the signed distance of a
plane as a fixed point of the reinitialisation, bit for bit. The circle shows that the error of a
stroke of $h$ is the spatial error, the same within $5.5 \times 10^{-6}$ for sub-steps from $h/4$ to
$h/100$, and small: $1.75 \times 10^{-8}\,h$ at most. The distorted field shows that four iterations
bring $E$ back below the threshold while the zero crossings move by $1.074 \times 10^{-3}\,h$ at most.
Both are measured at one spacing,
$h = 1/32$: the test does not measure an order of convergence. The recorded values hold the
reinitialisation to $10^{-10}$, which every one of the 38 changes that move them exceeds, but not to the
last bit, which builds may move. The one deliberate change the test misses changes no result.
