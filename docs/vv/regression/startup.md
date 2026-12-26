# Inert Field and Start-Up

The unit program `test_morph_ls_startup`
([`test/unit/test_morph_ls_startup.f90`](https://github.com/open-hydra/MORPH/blob/main/test/unit/test_morph_ls_startup.f90))
verifies the inert field, the fluid region's level set and the start-up of the level set
([Inert Bodies and Start-Up](../../theory/regression/startup.md)). ctest runs it at 1 and at 8 threads
(`unit_test_morph_ls_startup_omp1`, `unit_test_morph_ls_startup_omp8`, each stopped after 300 s) and compares
the two outputs byte for byte (`unit_test_morph_ls_startup_threads_identical`), all three with the label `unit`:

```bash
ctest --test-dir build -R test_morph_ls_startup
```

## Setup

The grid has 40 $\times$ 32 nodes, 5 $\times$ 4 blocks of 8 $\times$ 8, spacing $h = 1/32$ and first node
$(-3/4, -5/8)$, with blocks 1, 7 and 20 inactive. With $h$ dyadic, every node coordinate is exact, and the lengths and
values of the cases are dyadic too: every operation is exact, so the expected values are written from the geometry,
not from the kernels, and compared bit for bit. The simulated ranks are OpenMP threads, block $b$ on rank
$5b \bmod n$ ([Ranks and Threads](../../development/parallel.md)).

| Case | What is checked |
|---|---|
| a straight casing, $y = 1/4$ from $x = 4$ to $x = -4$ | $\phi_I = 1/4 - y$ at every node, positive below, bit for bit |
| a stepped casing, $y = 1/2$ for $x > 0$ and $y = 1/4$ for $x < 0$ | $\phi_I$ the signed distance from the geometry (its three segments and its corner, computed in the test), bit for bit |
| two planes, $x \le 1$ with normal $(-2, 0)$ and $y \ge -1/2$ with normal $(0, 4)$ | $\phi_I = \min(1 - x,\ y + 1/2)$, bit for bit: normals of length 2 and 4 made unit |
| the casing and the two planes | the least of the three, bit for bit |
| no inert body | $\phi_I$ = `huge` everywhere |
| $\psi$ at three nodes | $\min(\max(\phi_{P0}, \phi), \phi_I)$ |
| a straight front $y = -1/8$ from $x = -2$ to $2$, 16 segments of 1/4, a break at the interface $x = 0$; material 1 ($x < 0$) with $D = 1/2 + x/4$, material 2 ($x > 0$) with $D = 1 - x/8$ | every node of either material on its own line: material 1 everywhere (the walk backward across the interface), material 2 everywhere (forward), the nodes on the interface vertex, the material of the side (no walk); a displacement uniform per material ($\phi_0 + c\,t_0$, bit for bit); material 0 (its own segment, not counted); a material on no segment (one fallback per node); that material on every other column (the fallbacks counted node by node) |
| a closed front of six equal segments of 1/4 round a rectangle, materials 1 2 2 2 1 1 | an equal arc both ways (backward wins); a shorter arc either way; the extended line both ways; a material absent (a fallback, the walk stopped after $n_s$ steps) |
| an open chain of four segments, materials 1 2 2 2 | material 1 only backward: its segment extended, though the forward arc to the open end is shorter |
| the field at a point (`Morph_LS_Startup_Point`), on the straight front | above, below and on the front: $\phi_0$ plus the segment's line, and as gradient the normal plus the slope along the segment; on a vertex and above it, no slope; a point of each material over the other's side: the line and the slope of the walk; material 0, and a material no segment has; with another line as the extended front, $\phi_0$ from it and $D$ from the initial one |
| the field at a point on a square corner, on a front folded back, on three stretches of two materials | in the vertex's fan, the value of the segment on the point's side of the bisector and the radial gradient; on the vertex, its pseudo-normal; on the front's first and last vertex, each one's own normal; on the middle of the segment after the corner, that segment's normal; inside the solid's corner, the nearer segment's normal reversed and its slope; on the folded front's vertex, whose pseudo-normal has length 0, a segment's normal; between two stretches of its material, the nearer one's line and slope, backward or forward |
| the field at a point without an extended front, without an initial front; at every node of the grid | $\phi_0$ `huge` and the slope alone; $\phi_0$ and its gradient; at every node, with its material, the value of `Morph_LS_Startup_Field`, bit for bit |
| the refusals of both routines | each with an input that no later refusal rejects, or its own message where the next refusal has the same code; $\phi$, $\phi_I$ and the count untouched; the unit normals of three planes, the second's normal infinite: `Morph_LS_Inert_Unit` names the second |
| 2, 3 and 4 simulated ranks | each rank's blocks have the bits of one rank, inert field and start-up |

The cross-check against an emulation: a Python emulation computes both routines node by node, in the same order of
operations, and the Fortran built with `-ffp-contract=off` must give its bits. It is not part of the ctest suite.

## Results

Measured with gfortran 13.3.0 on x86_64, with the release flags (`-O3 -march=native -flto`, OpenMP), with
`-ffp-contract=off` and with the bounds checked: the 77 checks pass at 1 and 8 threads, with the same output; built
without OpenMP, 74 pass, the simulated ranks skipped. The 53 checks of the two field routines were measured the same
way with gfortran 13.3 on aarch64. In the run of the whole suite on this machine (114 of 114 tests passed) the two
outputs of the test are the same bytes. The test prints the counts of its straight front:

| Case | Printed in this run |
|---|---|
| material 1 everywhere | 416 nodes through the walk backward across the interface |
| material 2 everywhere | 672 nodes through the walk forward across the interface |
| the interface vertex, material 2 | 32 nodes, their nearest point the end of a material-1 segment, an arc of 0: $D = 1$, the line of material 2 at $x = 0$, bit for bit |
| a material on no segment | 1088 fallbacks for 1088 nodes |
| that material on every other column | 544 fallbacks for 1088 nodes |

Against the emulation, built with `-ffp-contract=off`, the Fortran gives the emulation's bits in these cases:

| Case | Nodes | What it exercises |
|---|---|---|
| a 7-point star with a vertical interface between two materials, at three positions, two of them within 3.4e-7 of a vertex of the star | 135424 each | 2367 to 39012 nodes through the walk, no fallback; a displacement uniform per material, and one linear in $x$ per material (10 to 16 slopes not zero, so the walk extends lines that slope) |
| two circles with a displacement linear in $x$ | | 320 slopes, none zero |
| a casing and a plane over an axisymmetric grain | 38016 | |

On the star the start-up with a displacement uniform per material equals $\phi_0 + c\,t_0$, with $c$ the value of the
node's material, to the bit. With the displacement linear in $x$, the same formula with its parentheses moved changes
1 to 46 nodes there: the order of operations shows in the bits.

## Strength of the test

Each of the 77 checks fails under at least one of 111 deliberate changes of the two modules: 75 of the two field
routines (the inert value is now computed in `Morph_LS_Inert_Value`, which the wall nodes share) and 36 of the field
at a point. The test was run on 72 of them in three rounds with gfortran 13.3 on aarch64, and once more, on the tree
with the field at a point, with gfortran 13.3.0 on x86_64 (round 4); round 5 runs the 75, with three changes more of
the refusal of a normal whose length is zero or not finite in `Morph_LS_Inert_Unit`, with gfortran 13.3.0 on x86_64:

| Round | Caught | by a failed check | by the time limit | by a crash |
|---|---|---|---|---|
| 1 | 67 | 64 | 1 | 2 |
| 2 | 67 | 64 | 1 | 2 |
| 3 | 66 | 63 | 1 | 2 |
| 4 | 67 | 65 | 1 | 1 |
| 5 | 69 | 67 | 1 | 1 |

The time limit catches the walk without its bound on a closed front. The crashes are the shape of the nearest
segments and their upper bound not checked: they are then read out of bounds. In rounds 4 and 5 the upper bound of
the nearest segments, not checked, fails a check in place of the crash. Of the three changes added in round 5 to the
refusal in `Morph_LS_Inert_Unit`, the two that let an infinite normal through fail a check; the third, which
compares the length with `huge` strictly, is equivalent: a finite sum of two squares is at most `huge`, so a length
is at most its square root, far below `huge`, or not finite, and never `huge` itself. It passes. The field routine's
own refusal of a normal that is not finite, removed, is caught by its message: `Morph_LS_Inert_Unit` then refuses
the same normal with the same code.

The 11 changes that drop a variable from a loop's private list or remove a reduction were each run 20 times at 8
threads. Of these, 5 are caught in every round, in 3 to 20 runs of 20. The flag of a fallback shared is caught in 4,
1 and 0 runs of 20 in rounds 1 to 3, a race the test seldom shows there, and in 20 of 20 in rounds 4 and 5. The 5
others are not caught, in any round:

| Change | Why the test does not fail |
|---|---|
| the reduction of the count of nodes beyond the casing removed | each write is a value read plus one, so the count stays above 0 and the refusal holds; only the number in the message may change |
| the nearest point and the body of the inert value shared | the field does not use them |
| the flag of a point beyond the casing shared | a race between its assignment and its reading next to it, which the test did not show in 20 runs |

In rounds 4 and 5 the five caught in every round before are each caught in 20 runs of 20.

The 36 changes of the field at a point were run once each, with gfortran 13.3.0 on x86_64. The test catches 34: 33
by a failed check and 1 by a crash (without an initial front the routine goes on and reads a segment that is not
there). The 2 others change no result: the gradient reversed where $\phi_0 \le 0$ in place of $\phi_0 < 0$, in the
branch where the point is off the front and $\phi_0$ is not 0; and the test of an empty extended front removed,
where the nearest point of an empty front is the point itself, and its difference from the point 0.

## Assessment

On dyadic data every value of the inert field and of the start-up is checked bit for bit against the geometry, and
each rule of the walk (the direction, the tie, the bound on a closed front, an open end, the fallback) has a case
written for it; the refusals and the simulated ranks are checked too. The emulation carries the same bits to a
7-point star of 135424 nodes, with slopes that are not zero. The field at a point, which the wall nodes read in the
sub-steps of the start, is checked in closed form on dyadic data, value and gradient, at each kind of place (off the
front, on it, on a vertex and in its fan, inside a corner, between two stretches of a material), and against the
field routine at every node. Every change of the two field routines that is not an OpenMP clause is caught, in every
round, but the equivalent one added in round 5 (the length compared with `huge` strictly); and every change of the
field at a point but two that change no result. The limit is the threads: of the two shared flags that are races,
the test shows one in 0 to 20 runs of 20, by the round and the machine, and never the other; the reduction it does
not catch changes only the number in a refusal's message.
