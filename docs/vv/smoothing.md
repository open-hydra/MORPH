# Smoothed Interior

The smoothed interior of a receding block ([Smoothed Interior](../theory/motion/smoothing.md)) is tested beside the
line law on copies of the same mesh, by the unit program `test_morph_smooth`, and on the three warped blocks of the
driver by two of the [driver cases](driver.md). Every run is made at 1 and at 8 threads, and the two outputs (the sweep
counts and the checksums printed included) must be the same bytes.

```bash
ctest --test-dir build -R 'test_morph_smooth|driver_nodeshift'
```

---

## `test_morph_smooth`

Three blocks: a Cartesian one of 8 × 6 × 4 cells, a graded one, and a 2-D one of 8 × 6 × 1 cells.

| Case | Check | Result (this run) |
|------|-------|-------------------|
| Uniform displacement of the $i$-high face, Cartesian | The smoothed interior equals the line law within $10^{-13}$ m (on a straight line the linear blend **is** the spring equilibrium); the receding face is the line law's bit for bit; the pinned face unchanged; the GCL holds | $\max\lvert\text{smooth} - \text{line}\rvert = 0$ m; GCL $3.67 \times 10^{-16}$ |
| The same, graded | The same; the $1/\lvert e\rvert$ weights keep the grading | $1.39 \times 10^{-17}$ m |
| A bump on the $i$-low face | The field of a step is the spring equilibrium at every solved node (residual $\le 10$ times the tolerance); it lies between the prescribed values (the maximum principle); only the coordinate the face moves in moves; it differs from the line law | equilibrium $4.84 \times 10^{-13}$ of the displacement (tolerance $10^{-12}$); $\max\lvert\text{smooth} - \text{line}\rvert = 6.19 \times 10^{-3}$ m |
| The bump, two steps | The second step starts from the first and needs no more sweeps | interior sweeps 35, then 30 |
| 2-D bump | The two node planes in $k$ hold the same $x$ and $y$, bit for bit; the equilibrium | equilibrium $2.77 \times 10^{-13}$ |
| Zero displacement | The mesh and the swept volumes bit-identical | pass |
| A displacement equal to the line length | `MORPH_ERR_NEGVOL` under both interiors, with the same message and location | status 2 |
| One sweep allowed on the bump | `MORPH_ERR_SMOOTH`, with its message; the failed step left every node where it was | `smoothing: not converged in 1 sweeps: the last update is 1.88E-02 of the displacement, tolerance 1.00E-12 ...` |
| Two coincident interior nodes | `MORPH_ERR_SMOOTH` | `smoothing: two neighbouring nodes coincide (a spring of zero length) at 4 3 2` |

The law never stops the program.

## On the driver's mesh

The smoothed driver cases write a snapshot at every step, and `verify.py` checks every step's field:

| Case | Equilibrium (bound $10^{-11}$) | Maximum principle | Edges against the line law | Departure from the $s/L$ blend |
|------|--------------------------------|-------------------|----------------------------|--------------------------------|
| `input-nodeshift-smooth.ini`, uniform | $2.7 \times 10^{-13}$ | excess 0 | 0 m | up to $1.5 \times 10^{-7}$ m per step (the lines are not straight) |
| `input-nodeshift-bump.ini`, bump | $1.9 \times 10^{-13}$ | excess 0 | 0 m | up to $9.9 \times 10^{-4}$ m per step (the centre moves $4.5 \times 10^{-3}$ m per step) |

In both, the $y$ and $z$ coordinates, which no face node moves in, are untouched bit for bit, and the GCL gate holds
($3.9 \times 10^{-16}$ and $3.5 \times 10^{-16}$ in the run of these pages). With the warm start a steady recession
converges in about 15 to 20 interior sweeps and 12 per side face.

The edges are computed by the line law's closed form inside the smoothing; against the line path's own arithmetic,
which the compiler may contract into a fused multiply-add, one rounding can differ: $1.4 \times 10^{-17}$ m on 4 of
the 20 edge nodes of the test mesh.

## The one-call run

`test_morph_run` checks that `Morph_Run` carries the smoothing as a loop written out by hand does: `run%interior` and
the three controls reach the law (the nodes and the residuals bit for bit), and one sweep allowed stops step 1 with
`MORPH_ERR_SMOOTH`. See [Testing](../development/testing.md).

---

## Assessment

On straight lines the smoothed interior is the line law, to zero or one ulp, graded lines included; with a
displacement that varies across the face it is the spring equilibrium at every node of every step, within a fraction
of its tolerance, and obeys the maximum principle; it is bit-identical at 1 and 8 threads, and on the two node planes
of a 2-D mesh. What it does not give is bitwise agreement on a 3-D seam face with interior nodes, which the theory
page explains.
