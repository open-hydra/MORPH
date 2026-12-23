# Compilers

MORPH is tested with gfortran. Its measurements were made with gfortran 12.2.1 (the driver cases) and gfortran 13.3 on
aarch64 (the level-set pieces); the CI builds with the gfortran of Ubuntu 24.04, and the suite was run for this site
with gfortran 13.3 on x86_64. Intel `ifx` builds MORPH, but part of the suite fails with it.

## gfortran

| Topic | What to know |
|-------|--------------|
| Flags | `RELEASE`: `-O3 -funroll-loops -finline-functions -flto`, and `-march=native` in every build type ([Installation](../getting-started/installation.md)) |
| Archiver | With `-flto` the archive must be indexed by `gcc-ar` and `gcc-ranlib`, which the top-level `CMakeLists.txt` selects; plain `ar` would leave `libMORPHL.a` with an empty symbol index |
| Exact round trip | ORION writes PLOT3D values with list-directed output: gfortran writes 17 significant digits, which read back to the same bits. The bit-for-bit checks of the driver tests rely on it |
| Fused multiply-adds | A release build may contract a multiply and an add into one instruction. The driver checks allow one ulp where it happens (the `prescribed` law, the line law); the level-set tests compare the kernels with themselves, or with a tolerance, where a release build may fuse, and with their Python emulations in builds with `-ffp-contract=off` |
| `-Wall` | The library compiles without a warning; the driver with one false positive of gfortran 12, which the guard drops ([Testing](testing.md)) |
| Trapping | No build of this repository traps floating-point exceptions. The fill of the level set compares a NaN and may divide by a zero gradient on its fallback path (the value is then not used): a build with `-ffpe-trap=invalid,zero` would stop there |

## ifx

With ifx 2023.1 (`--compilers=intel`) MORPH builds, but on 2026-10-24, when the suite had 31 tests, 9 of them failed
and the 4 comparisons that depend on them did not run (the `-Wall` guards are gfortran's and are not registered). The
three reasons found then are not fixed:

1. **The round trip.** ifx writes PLOT3D values with 15 or 16 significant digits, not 17: every check of `verify.py`
   that compares the output bit for bit with the input or with the law fails.
2. **An allocation.** `nodeshift` stopped at its first step with `allocatable array is already allocated` (in
   `Set_Shift` of `main.f90` then; the allocation is now in the law setup of `Morph_Run`, `src/lib/run/Morph_Run.f90`,
   and has not been tried again with ifx). This is an ifx bug: an `allocate( law, source = <structure constructor> )`
   that omits an allocatable component can leave that component with a non-null address, so that `allocated()` says
   no and the next `allocate` says yes. The smoothed interior adds a second such component to the law, `dsp`, which its
   first step allocates after the same `allocated()` test; not checked with ifx.
3. **A deallocation.** `prescribed` ended in a segmentation fault inside ifx's runtime, in the deallocation of the
   blocks by `domain%free`, under `-fiopenmp` only. Freeing each component of each block first avoids it, and
   `domain%free` now does so; the cause is not known.

The discrete-GCL residual of the driver cases reached $2.4 \times 10^{-15}$ with ifx 2023.1, measured with the
divergence-theorem cell volume (ifx has not been run with FUSS's expression), below the gate of
$10^{-14}$. Hydra builds FUSS with ifx too (`figaro build hydra-MF --compilers=intel`), which weighs on one of the
open questions of [Origin and Roadmap](roadmap.md).
