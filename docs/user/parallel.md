# Parallel Execution

The driver runs as one process. Built with `--use-openmp`, it shares the loops of each block among OpenMP threads;
there is no MPI build, because MORPH links no MPI.

```bash
export OMP_NUM_THREADS=8
/path/to/MORPH/bin/MORPH
```

```text
 MORPH: parallel execution
 -  Number of threads -->    8
```

A build without OpenMP prints ` MORPH: serial execution` instead.

## What runs on threads

The blocks are advanced one after the other; inside a block the threads share:

| Work | Loop |
|------|------|
| Cell volumes, metric tensors, cell lengths | Over the cells |
| Face normals and areas | Over the faces of each direction |
| Swept volumes | Over the cells |
| Quality check, GCL residual | Over the cells, with a min or max reduction |
| The motion laws | Over the nodes (`nodeshift`: over the grid lines) |
| The smoothed interior | Over the nodes of one colour, then of the other |

The swept-outflow ratio is taken serially: its reduction carries the location of the maximum, and it costs one pass
over the cells.

## The same answer on any number of threads

Every cell, face and node is computed from the previous positions alone, and the reductions are minima and maxima,
which do not depend on the order. The smoothing reads, for a node of one colour, only nodes of the other colour, and
stops on a max-norm. The output of a run is therefore the same at any number of threads: the tests run every driver
case and every unit program at 1 and at 8 threads, and compare the two outputs byte for byte
([Testing](../development/testing.md)).

## Ranks

The library is rank-agnostic: it moves whatever blocks its caller hands it, so a solver that distributes its blocks
over MPI ranks calls MORPH on the blocks of each rank. The level-set routines of the surface regression, whose grid of
blocks is split among ranks, talk to the other ranks through an exchange that the caller implements with its own MPI.
See [Ranks and Threads](../development/parallel.md).
