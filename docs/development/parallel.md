# Ranks and Threads

MORPH links no MPI. The mesh-motion path is rank-agnostic: it moves whatever blocks its caller hands it. The level set
of the surface regression, whose grid of blocks is split among ranks, talks to the other ranks only through an
exchange that the library calls and the caller implements: `morph_exchange_t`
(`src/lib/parallel/Morph_Exchange.f90`). Inside a rank, the loops are shared among OpenMP threads.

## The exchange

```fortran
type, abstract :: morph_exchange_t
contains
  procedure(rank_i), deferred :: rank          ! this rank, 0 .. nranks-1
  procedure(rank_i), deferred :: nranks
  procedure(swap_i), deferred :: swap
  procedure(allg_i), deferred :: allgather
  procedure(osum_i), deferred :: ordered_sum
end type
```

| Call | Contract |
|------|----------|
| `swap(scount, sbuf, rcount, rbuf, status)` | The exchange of packed buffers of `MPI_Alltoallv`: `scount(q)` values go to rank `q`, taken from `sbuf` in rank order; `rcount(q)` values come from rank `q`, stored in `rbuf` in rank order |
| `allgather(mine, all, counts, status)` | The values of every rank, concatenated in rank order, on every rank; `counts(q)` is the number rank `q` gives |
| `ordered_sum(nblk, owner, partial, total, status)` | One partial value per block of the level-set grid, `owner(b)` the rank of block `b`, each rank giving the partials of its own blocks in block order; the total is summed **in block order**, so it has the same bits on every rank and for any number of ranks |

The rules the library keeps, and that an implementation can rely on:

- MORPH calls the exchange outside its OpenMP regions only: one thread per rank talks to the others, as
  `MPI_THREAD_FUNNELED` requires.
- It fills the buffers in an order it fixes (by block, then by node), so the result does not depend on the
  implementation.
- Every rank makes the same calls in the same order: a rank that skipped one would leave the others waiting. MORPH
  decides anything that changes its calls from data that every rank shares, and the collectives share their verdicts
  before they exchange anything, so that either every rank returns early or none does.
- A call whose arguments do not match returns `MORPH_ERR_EXCHANGE`; the exchange never stops.

### An implementation with MPI

`swap` maps onto `MPI_Alltoallv` (the displacements are the running sums of the counts) and `allgather` onto
`MPI_Allgatherv`. `ordered_sum` must add the partials in block order on every rank: gather every rank's partials (an
`MPI_Allgatherv`), place them by `owner` in block order, and add them one at a time. An `MPI_Allreduce` would not do:
its order of addition is the MPI library's, and the bits of the total would then depend on the number of ranks.

### One rank

`morph_exchange_serial_t` is the exchange of a single rank: `swap` and `allgather` copy, `ordered_sum` adds the
partials in block order. It refuses counts for more than one rank and a block owned by a rank other than 0.

### Simulated ranks, for the tests

`morph_exchange_sim_t` (`src/lib/parallel/Morph_Exchange_Sim.f90`) runs N ranks in one process, so that one machine
shows that the bits do not depend on the number of ranks. Each rank is a thread of an OpenMP parallel region of N
threads that the test opens; the level-set blocks are split among the ranks as a run on N processes would split them,
and the values pass by copy through mailboxes the ranks share.

```fortran
type(morph_sim_world_t), target :: world         ! the mailboxes the ranks share
type(morph_exchange_sim_t)      :: ex            ! one instance per rank-thread

call world%init ( n, status )                    ! made outside the parallel region
!$omp parallel num_threads(n) private(ex)
  ex%me    = omp_get_thread_num()
  ex%world => world
  ! ... MORPH's calls with ex ...
!$omp end parallel
```

A collective is: thread `t` writes mailbox `t` (its data, and whether its own arguments are consistent), barrier, every
thread reads every mailbox, barrier (nobody writes the next call's data before all have read). A thread that returned
before the first barrier would leave the others waiting there for ever, so every refusal is taken by all the ranks:

- the team must have `n` threads: `OMP_DYNAMIC`, `OMP_THREAD_LIMIT` or a call outside the region give fewer, and the
  missing ranks would leave their mailboxes stale; the team is the same for all its threads, which all refuse before
  writing anything;
- thread `t` must be rank `t`, and its counts must fit its buffers: written in mailbox `t`, read by every rank after
  the barrier;
- what two ranks must agree on (the counts one sends and the other expects, the counts of an allgather, the owners of
  the blocks) is compared after the barrier, by every rank on the same mailboxes.

Either every rank returns `MORPH_ERR_EXCHANGE` or none does. The world must be the same for all the instances: one
without it refuses alone. Without OpenMP there is one thread: a world of one rank works, a larger one is refused by
the team check, and the tests skip the simulated ranks and say so.

With these ranks, whatever MORPH runs between two exchanges runs on N threads at once: the library writes no module
variable and keeps no saved local (a local declared with an initial value is saved). The library's own OpenMP loops,
inside a rank's thread, are nested regions, inactive by default.

## Threads

| Path | What the threads share | Why the bits do not depend on their number |
|------|------------------------|---------------------------------------------|
| Mesh motion | The cells, faces and nodes of a block ([Parallel Execution](../user/parallel.md)) | Every value from the previous positions alone; minimum and maximum reductions; the smoothing reads only the other colour and stops on a max-norm |
| Level set | The nodes of a block, the blocks of a rank | Every node from the previous stage alone; no reduction in the step; the sums in a fixed order (node order in a block, then block order) |

The routines that open parallel regions must not be called from inside one. The tests run every unit program and
every driver case at 1 and 8 threads and compare the outputs byte for byte; the level-set programs also run 1 to 4
simulated ranks ([Testing](testing.md)).

See also: [Grid of Blocks](../theory/regression/blocks.md) for how the level set splits its grid and which strips its
messages carry, and [Surface Regression](../theory/regression/index.md) for the collectives.
