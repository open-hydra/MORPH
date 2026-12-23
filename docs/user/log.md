# The Log

The driver prints its set-up, a line every `shell-diter` steps, and a summary. A log of the `nodeshift` case of the
driver tests with the bumped face and the smoothed interior (`input-nodeshift-bump.ini`, 4 threads):

```text
 MORPH: parallel execution
 -  Number of threads -->    4
 -  Mesh              --> 3 block(s) from INPUT/mesh.p3d
 -  Motion law        --> nodeshift
 -  Interior          --> smooth
 -  Smoothing         --> tolerance  1.00E-12, maxit 100000, omega  0.00E+00 (0: 2/(1 + sin(pi/N)))
 -  Steps             --> 20 of  1.00000E-03 s
 step        5  t =  5.0000000E-03  GCL rel =  5.139E-16  outflow =  8.631E-02
          smoothing: sweeps 48 (faces) + 22 (interior), last update  9.63E-13 of the displacement, omega  1.333 /  1.333
 step       10  t =  1.0000000E-02  GCL rel =  3.832E-16  outflow =  1.012E-01
          smoothing: sweeps 50 (faces) + 22 (interior), last update  5.30E-13 of the displacement, omega  1.333 /  1.333
 step       15  t =  1.5000000E-02  GCL rel =  4.530E-16  outflow =  1.210E-01
          smoothing: sweeps 50 (faces) + 22 (interior), last update  9.28E-13 of the displacement, omega  1.333 /  1.333
 step       20  t =  2.0000000E-02  GCL rel =  3.924E-16  outflow =  1.472E-01
          smoothing: sweeps 54 (faces) + 23 (interior), last update  3.03E-13 of the displacement, omega  1.333 /  1.333
 MORPH: 20 steps, t =  2.0000000E-02 s
 MORPH: largest discrete GCL residual  5.255E-16 relative,  6.586E-20 m^3 absolute
 MORPH: mesh written to OUTPUT/mesh.p3d
 MORPH: done
```

## The set-up

| Line | Content |
|------|---------|
| `parallel execution` / `serial execution` | An OpenMP build, and its number of threads; or a build without OpenMP |
| `Mesh` | The number of blocks and the file read |
| `Motion law` | `law` |
| `Interior` | `nodeshift` only: `line` or `smooth` |
| `Smoothing` | `interior = smooth` only: `smooth-tolerance`, `smooth-maxit`, `smooth-omega` |
| `Steps` | `steps` and `dt` |

## The step lines

Every `shell-diter` steps, and at the last, one line: the step, the time at its end, its relative discrete-GCL
residual (the largest over all cells of all blocks) and its swept-outflow ratio (the largest fraction of its own
volume that a cell swept out). `gcl-log` has the same numbers for every step, with more digits
([Output](output.md)).

With `interior = smooth`, a second line reports the smoothing of the receding block in that step: the sweeps summed
over the four side faces and those of the interior, the last sweep's largest update relative to the largest face
displacement (at most `smooth-tolerance` once converged), and the relaxation used on the faces and in the interior.
With `smooth-omega = 0` it is Young's $2/(1 + \sin(\pi/N))$ for the longest extent $N$ of the set, in intervals: in
block 1 of the test mesh the longest is its 6 cells along $j$, and $2/(1 + \sin(\pi/6)) = 4/3$; the faces report the
largest of their four values ([Smoothed Interior](../theory/motion/smoothing.md)).

## The summary

The number of steps and the final time, the largest relative and absolute GCL residuals over the run, the file of the
final mesh, and `MORPH: done`. A run that stops prints instead an `[ERROR]` line and ends with exit status 1, 2 or 3
([Run a Case](run-a-case.md)).
