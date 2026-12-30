# Restart State

`Morph_Regression_Pack` and `Morph_Regression_Unpack`
([`src/lib/regression/Morph_Regression_State.f90`](https://github.com/open-hydra/MORPH/blob/main/src/lib/regression/Morph_Regression_State.f90))
write the state of a regression into two arrays, one of integers and one of reals, and make the regression again from
them. A run interrupted between two calls of `Morph_Regression_Advance` ([Regression Sub-Steps](substep.md)), packed,
and later unpacked and continued gives the bits of the run that was not interrupted: the fields, the wall nodes, the
events and the fraction of every call that follows.

The library opens no file. The caller keeps the two arrays and writes them where and how it chooses, every real with
all its bits.

## The two calls

```fortran
call Morph_Regression_Pack   ( reg, exch, ints, reals, status )
call Morph_Regression_Unpack ( reg, ints, reals, owner, material_at, exch, status )
```

| Argument | | |
|---|---|---|
| `reg` | in (pack), inout (unpack) | the regression: packed as it is between two calls, nothing in it changed; made again by the unpack, which first frees what it held |
| `exch` | inout | the caller's exchange between ranks |
| `ints(:)`, `reals(:)` | out (pack), in (unpack) | the state; the pack allocates the two arrays |
| `owner(nb)` | in | the rank of each block of the level-set grid, as the start takes it; it need not be that of the run that packed |
| `material_at` | in | the caller's function that gives the material at a point, as the start takes it |
| `status` | out | `MORPH_OK`, or why the call was refused |

Both calls are collectives: every rank makes them, outside any OpenMP region.

## What the state holds

**What the start was given** ([Regression Start](start.md)): the wall (its vertices, segments, kinds and materials),
the level-set grid (`nbn`, `nblk`, $h$, $x_0$), the parameters, the casing, the planes with their mirror flags, the
vertices held (those that are nodes of the wall's chains: the start reads no other). A regression is restarted on the mesh as it has moved, where the wall of the start is no longer to be
found; with these in the state, a restart needs the two arrays and, of the first run, only its `material_at`.

**What the sub-steps changed since**:

- the blocks of the grid that are active;
- $\phi$, $\phi_{P0}$ and $\phi_I$ on those blocks, block by block;
- of the wall nodes their places, the anchors, the inert ones, the arc coordinates $u$, the reference ratios, the ends
  alive, and what an anchor keeps of its last step (the directions $d_0$ of its two sides, its point $K$, the bends
  beside it);
- the accumulated displacement $D$ of each wall segment;
- the sums: the fluid's volume gained and the volume swept, the sub-steps, the reinitialisations, the fallbacks, the
  nodes gone back, the last measure $E$ of the reinitialisation, and the counts of what fired in the nodes' steps;
- the parameters as they are now: the sub-steps read them at every call, and the caller may have changed them;
- whether the fields of the start are still there: they go at the first sub-step that ends beyond $t_0$.

The state holds no owner of a block. It is the same on every rank, and it does not depend on how the blocks are split
among the ranks: a run may be restarted on another number of ranks, or on another split.

It does not hold what a call returned to the caller (its events, its fraction), nor the mesh.

## How the regression is made again

1. **The start, again.** `Morph_Regression_Unpack` calls `Morph_Regression_Init` with what the first start was given,
   on the owners given now and with the caller's `material_at`, which must be that of the first run. The same code on
   the same values gives the same bits:
   the fronts of the start and their trees, the chains and their map to the wall, the fields of the start, on any
   split of the blocks and at any number of threads. The planes, their mirror flags and the held vertices are given
   to this start also where the first one had none, as arrays of no plane and flags all false, which it reads as none.
2. **The history, put back.** Where the start's stroke is over, the fields of the start are freed and the grid is made
   again with the active blocks of the state. Then $\phi$, $\phi_{P0}$ and $\phi_I$, the wall nodes, $D$, the sums, the
   counts and the parameters are those of the state.

The three fields are stored and not computed again. $\phi$ is the history itself. $\phi_{P0}$ and $\phi_I$ on a block
that the band activated after the start were computed then, by the sub-step; stored as they are, no bit of them
depends on which routine computes them.

Inside the start's stroke no sub-step changes the band or the start's fields ([A sub-step of the
start](substep.md#a-sub-step-of-the-start)): those of the start made again are the ones the run had, and the active
blocks of the state must be the start's.

!!! note "A step that failed"
    A call of `Morph_Regression_Advance` that returns a status other than `MORPH_OK` after its sub-step has changed
    $\phi$ leaves the regression not started. Such a regression is not packed: a state is always that of a regression
    between two calls.

## The arrays

A logical is an integer, 1 or 0. The integers begin with a header of 21:

| | |
|---|---|
| 1 | the mark, 1297240916 (the bytes of `MRST`) |
| 2 | the version, `MORPH_REG_STATE_VERSION` (3; a state of version 2, whose sums have no `nfalse`, or of version 1, whose reals have no `fin_angle`, is refused as any other version) |
| 3, 4 | the lengths of the integers and of the reals |
| 5 | the check value |
| 6 to 8 | `nbn`, `nblk(1)`, `nblk(2)` |
| 9, 10 | the wall's vertices and segments |
| 11, 12 | the wall nodes and their chains |
| 13 | the planes |
| 14, 15 | the casing's vertices and segments (0 without a casing) |
| 16 | the active blocks |
| 17 | 1 while the fields of the start are still there: no sub-step has yet ended beyond $t_0$ |
| 18, 19 | `axisym` and `reinit_iters` as the start was given them |
| 20, 21 | `axisym` and `reinit_iters` as they are now |

Then, in this order: the wall's segments, kinds and materials; the casing's `seg`, `prev`, `next` and `brk`; the mirror
flags; the held vertices; the active blocks; `nsub`, `nreinit`, `nfall`, `nback`, `nfell`, the 11 counts of `cnt` and
`nfalse`;
of the nodes `alive`, `anchor`, `inert`, `bend_on` and `bend_cvx`.

The reals, in this order: $h$ and $x_0$; `M`, `t0`, `m_off`, `anchor_angle`, `ds_sub`, `reinit_band`, `reinit_thr`,
`reinit_beta` and `fin_angle` as the start was given them, then as they are now; the wall's vertices; the casing's `x`, `slen`, `tu`
and `pn`; the planes' points, then their normals; $D$; `vol_fluid`, `vol_swept`, `e_last`; of the nodes `x`, `u`,
`r0`, `d0`, `kp`, `bend_x` and `bend_n`; then, for each active block in block order, $\phi$, $\phi_{P0}$ and $\phi_I$.

**The check value.** Starting from $f = 0$, every integer but the check value itself gives its low 16 bits and then
its high 16 bits, and every real its 64 bits, 16 at a time from the lowest; each 16 bits $b$ in turn:

$$f \leftarrow (65599\, f + b) \bmod (2^{31} - 1).$$

A state whose arrays were changed after it was packed is refused: a file cut, by its lengths; a value changed, by the
check value, which any change within one group of 16 bits moves. It guards against damage, not against an edit made
on purpose, which can write the value again.

**The lengths.** With $n_v$ vertices and $n_s$ segments of the wall, $n_n$ nodes in $n_c$ chains, $n_p$ planes,
$c_v$ vertices and $c_s$ segments of the casing, $n_a$ active blocks of the $n_1 \times n_2$ of the grid, each of
$n_b \times n_b$ nodes:

$$n_i = 37 + n_v + 4 n_s + 4 c_s + c_v + n_p + n_1 n_2 + 2 n_c + 6 n_n,$$

$$n_r = 22 + 2 n_v + n_s + 4 c_v + 3 c_s + 4 n_p + 18 n_n + 3\, n_b^2\, n_a.$$

An array of two or three dimensions is written in Fortran's order, the first index fastest.

## Several ranks

`Morph_Regression_Pack` shares the ranks' verdict, then one `allgather` brings the three fields of every active block
to every rank: each rank returns the same two arrays, and holds, while it packs, six reals per node of the active
blocks of the whole grid: the three gathered, and the three of the array it fills. `Morph_Regression_Unpack` is given the same two arrays on every rank; the ranks share their
lengths and check value, and all refuse when one was given another state.

## Refusals

The two calls never stop the program and write nothing. On every rank, when one refuses:

| Call | Refused | Status |
|---|---|---|
| pack | a regression that is not started | `MORPH_ERR_SHAPE` |
| pack | an exchange that is not that of the regression's grid | `MORPH_ERR_EXCHANGE` |
| pack | a regression a component of which has not the size the others give it | `MORPH_ERR_SHAPE` |
| pack | a state longer than an array can be, $2^{31} - 1$ values | `MORPH_ERR_SHAPE` |
| unpack | integers fewer than a header; another mark; another version | `MORPH_ERR_STATE` |
| unpack | lengths that are not those written in the header | `MORPH_ERR_STATE` |
| unpack | a size below 0; sizes that do not account for the lengths; active blocks that are not as many as the header counts | `MORPH_ERR_STATE` |
| unpack | a check value that is not that of the arrays | `MORPH_ERR_STATE` |
| unpack | ranks that were not given the same state | `MORPH_ERR_STATE` |
| unpack | a state that is not that of the regression started from it: its nodes, its chains, or, inside the start's stroke, its active blocks | `MORPH_ERR_STATE` |
| unpack | what `Morph_Regression_Init` refuses: owners that are not one a block, a rank that is not there, an exchange that fails | the start's own |

A refused unpack leaves the regression not started: `Morph_Regression_Unpack` frees the regression it is given before
it reads the state, so the one it held is lost also when the state is refused. A pack whose exchange fails returns
that status and allocates no array.

## What the caller answers for

- **The owners.** `owner` has one entry per block of the grid, `ints(7) * ints(8)` of them.
- **The same build.** The bits of the run that was not interrupted are those of the same library, built the same
  way: the version guards the layout of the arrays, not the arithmetic.
- **The same `material_at`**, and the same parameters on every rank: where a caller changes a parameter between
  calls on some ranks only, the pack compares nothing, and the difference shows at the unpack, as ranks that were
  not given the same state.
- **The parameters are not checked** when a state is unpacked: the next call of `Morph_Regression_Advance` checks
  them, as at every call.
