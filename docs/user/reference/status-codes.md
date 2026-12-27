# Status Codes and Events

MORPH never stops and never prints: every entry point returns a `morph_status_t`, and the calls that can see something
the caller must know about add **events** to a list. A status says that a call failed; an event says that something
happened while the call succeeded. Both are defined in `src/lib/base/`.

## The status

```fortran
type :: morph_status_t
  integer(I4)                 :: code = MORPH_OK
  character(len=MORPH_MSGLEN) :: message = ''     ! 256 characters
  integer(I4)                 :: i = 0, j = 0, k = 0   ! the offending cell, 0 if not cell-local
  integer(I4)                 :: b = 0                 ! the offending block, 0 if not block-local
contains
  procedure :: ok, fail, clear
end type
```

`status%ok()` is true when the code is `MORPH_OK`. `status%fail(code, message, i, j, k, b)` records a failure and keeps
the first one: a loop can call it without masking the earliest, and usually most telling, problem.

| Code | Name | Meaning |
|------|------|---------|
| 0 | `MORPH_OK` | Success |
| 1 | `MORPH_ERR_SINGULAR` | The determinant of a cell's metric tensor is zero |
| 2 | `MORPH_ERR_NEGVOL` | A cell turned against its block: its signed volume or metric determinant has the sign opposite to the block's (an inverted cell), or one of them is not finite; also a grid line that `nodeshift` would consume |
| 3 | `MORPH_ERR_JACOBIAN` | A corner Jacobian is not positive (a tangled cell) |
| 4 | `MORPH_ERR_SHAPE` | Array extents that do not agree, or a call out of order |
| 5 | `MORPH_ERR_GCL` | The discrete GCL residual of a step exceeds the tolerance of `Morph_Run` |
| 6 | `MORPH_ERR_INPUT` | Inconsistent input data: a boundary file, connections, planes, a law or its parameters |
| 7 | `MORPH_ERR_STATE` | A state that does not match: positions filled twice without an update, an update with nothing filled; a state of the regression that `Morph_Regression_Unpack` refuses ([Restart State](../../theory/regression/state.md)) |
| 8 | `MORPH_ERR_EXCHANGE` | The caller's exchange between ranks (MPI, or the simulated ranks of the tests) failed |
| 9 | `MORPH_ERR_SMOOTH` | The smoothed interior did not converge, or two neighbouring nodes coincide |

The driver turns them into exit statuses: `MORPH_ERR_INPUT` from `Morph_Run` is an input error (1), `MORPH_ERR_GCL` a
refused step (3), any other code a failure of the set-up or of a step (2). See [Run a Case](../run-a-case.md).

### Where a status points

`(i, j, k)` is a cell, except where the message says otherwise: for a line consumed by `nodeshift`, the line's two
transverse node indices and its direction; for `MORPH_ERR_SMOOTH`, the first node of the set that did not converge, or
the node whose neighbour coincides with it. The block-level calls do not know their block: the domain's procedures
return it apart, as `ib`, and `Morph_Run` puts it in `status%b`.

## Events

An event is not an error: the status stays `MORPH_OK`. Events with a code below `MORPH_EV_STOP_LIMIT` (100) stop the
call, which returns the fraction of the step it applied; the others are reported only.

```fortran
type :: morph_event_t
  integer(I4) :: code = 0
  logical     :: stops = .false.
  integer(I4) :: b = 0, i = 0, j = 0, k = 0, face = 0, count = 0
  real(R8)    :: stroke = 0.0_R8          ! the accumulated stroke when it happened
  character(len=MORPH_MSGLEN) :: message = ''
end type
```

Faces of one sub-step that share a code are given as one event, their number in `count`. A `morph_event_list_t`
grows as events are added (`add`), is emptied by `clear`, and `any_stop()` says whether one of them stops the call.

| Code | Name | Stops | Meaning |
|------|------|-------|---------|
| 1 | `MORPH_EV_FACE_INERT` | yes | Wall faces became inert: both their nodes on the casing or an inert plane, the propellant gone there (contact with the casing, end of burn) |
| 2 | `MORPH_EV_SPAN_BLOCKEDGE` | yes | A collapsed span is a block edge |
| 3 | `MORPH_EV_PATCH_CONSUMED` | yes | An island burnt out (face 0), or an open end finished on a symmetry plane (its face) |
| 4 | `MORPH_EV_FRONTS_MERGE` | yes | Two walls become one |
| 5 | `MORPH_EV_LINE_CONSUMED` | yes | A solid line below the minimum thickness |
| 6 | `MORPH_EV_BREAKTHROUGH` | yes | The wall reaches a fixed interface in front |
| 7 | `MORPH_EV_STEP_MIDWALL` | yes | A step born in the middle of the wall |
| 8 | `MORPH_EV_QUALITY` | yes | A scaled Jacobian below the threshold |
| 9 | `MORPH_EV_MATERIAL` | yes | A buried material uncovered (reserved for a follow-up) |
| 10 | `MORPH_EV_FIN_CONSUMED` | yes | A fin within half a cell of vanishing all at once: the wall needs a new mesh |
| 101 | `MORPH_EV_THIN` | no | A thickness below the resolution of the level set |
| 102 | `MORPH_EV_ANCHOR_BORN` | no | A convex corner born from a fillet |

The events belong to the surface regression. Today five of them are emitted, all by the checks of a sub-step
(`Morph_LS_Checks`): `FACE_INERT`, `FIN_CONSUMED`, `FRONTS_MERGE`, `PATCH_CONSUMED` and `SPAN_BLOCKEDGE`. See
[Checks of a Sub-Step](../../theory/regression/checks.md). `Morph_Regression_Advance` returns them, and ends its call
at the end of the sub-step that gave one ([Regression Sub-Steps](../../theory/regression/substep.md)). The other codes
are defined for the regression to come.
