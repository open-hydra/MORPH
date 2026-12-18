# Contributing

This page describes how to prepare a change to MORPH: workflow, build, the rules the library keeps, the files to touch
for the most common extensions, and the documentation.

---

## Workflow

1. Create a branch from `main`.
2. Make small commits. Subjects in the history are short and start with the area changed (`Wall nodes: ...`,
   `Checks of a sub-step: ...`, `levelset: ...`, `run: ...`, `tests: ...`).
3. Build and run the suite ([Testing](testing.md)).
4. Push the branch and open a pull request to `main`: the CI builds MORPH and runs every test, and builds this site
   when the documentation changed.

---

## Development build

```bash
./install.sh build --compilers=gnu --use-openmp --include-orion=../ORION --include-finer=../FiNeR   # first build
./install.sh compile                                                                                 # after each change
```

`install.sh` always builds `RELEASE`. For a debug build (`-O0`, `-Wall`, backtrace, bounds checking) configure a tree
of your own, so that `build/` keeps matching its preset (`guard_build-config` checks it):

```bash
cmake -B build-debug -DORION_PATH=../ORION -DFINER_PATH=../FiNeR -DUSE_OPENMP=ON -DCMAKE_BUILD_TYPE=DEBUG
cmake --build build-debug
ctest --test-dir build-debug
```

The level-set pieces are compared with their Python emulations in builds without fused multiply-adds: add
`-DCMAKE_Fortran_FLAGS=-ffp-contract=off` to such a tree.

---

## The rules of the library

These are checked by the guards or by the tests; a change that breaks one fails the suite.

- **No solver module.** `src/lib` uses no module but `iso_fortran_env`, `omp_lib` and its own (`guard_no-fuss`,
  `guard_lib-isolated`).
- **Never stop.** No `stop` or `error stop` in `src/lib` (`guard_no-stop`): return a `morph_status_t`, whose `fail`
  keeps the first failure.
- **No I/O.** No `print`, `write` or `read` on a unit, `open`, `close`, `inquire` or `flush` in `src/lib`
  (`guard_no-io`). What a caller should see goes into the status, an event or an observer.
- **Clean with `-Wall`.** The library compiles standalone without a single gfortran warning (`guard_wall-clean`).
- **No state in modules.** No module variable and no saved local: a local declared with an initial value is saved, and
  the simulated ranks of the tests run the library on several threads at once.
- **Threads.** OpenMP only through directives. A result must not depend on the number of threads: a node computed
  from the previous values alone, minimum and maximum reductions, sums in a fixed order. The tests compare every output
  at 1 and 8 threads.
- **Ranks.** A routine that talks to other ranks is a collective: every rank calls it in the same order, checks its own
  arguments, and shares its verdict before anything is exchanged ([Ranks and Threads](parallel.md)).
- **The order of operations.** In the level-set code every sum and product is written in the order of its parentheses,
  which are part of the contract: the Python emulations reproduce the bits of a build without fused multiply-adds.
- **A new file** of `src/lib` must be added to the list of `test/run_morph_guards.sh`, in dependency order: the guards
  that compile refuse a list that does not cover `src/lib`.

---

## Code conventions

- One module per `.f90` file, named `Morph_` plus the file name, with a few `_m` suffixes (`Morph_Types_m`,
  `Morph_Block_m`, `Morph_Domain_m` in `Morph_Domain.f90`, `Morph_Run_m` in `Morph_Run.f90`). New files under
  `src/lib/` are picked up by CMake without editing `CMakeLists.txt`.
- `implicit none` in every module; kinds from `iso_fortran_env`, as `use iso_fortran_env, only: I4 => int32,
  R8 => real64`.
- Every module opens with a header (`!>@brief`) that states its contract: what it computes, the order of operations,
  which calls are collectives, what it refuses. The pages of this site are written from those headers: keep them
  exact.
- Comments in English.

---

## Adding a motion law

1. Extend `morph_motion_t` in a new file of `src/lib/motion/` and write its `apply`: the new positions into `node`,
   from `node_old`. Leave a node that does not move bit for bit (assign `node_old`, do not add a zero), and return a
   status, never stop.
2. Install it in `install_laws` of `src/lib/run/Morph_Run.f90`, after the checks of its parameters, so that a refused
   run leaves the laws as they were.
3. Add its name to the allowed list of `law` in `src/app/config/Register_Morph.f90`: the list is load-bearing, the
   driver passes the law to `Morph_Run` by name. Add its keys there, and to `morph_run_t`.
4. Export the type from `Morph_API`.
5. Test it: a unit program, and a driver case whose `verify.py` replicates the law (see [Testing](testing.md)).
6. Document it: [Motion Laws](../user/motion-laws.md), [Motion Laws](../theory/motion/index.md) in the theory, the
   registry page (below), [Driver Cases](../vv/driver.md).

---

## Input keys

A key is declared once in `src/app/config/Register_Morph.f90`, with
`reg%add(section, key, variable, default, description, allowed, required)`, and bound to a component of the objects
of `Morph_Config_Types.f90`. The registry refuses a key of a `[MORPH-*]` section that is not registered, so a new key
must be registered before an input can use it.

The tables of the [Parameter Registry](../user/reference/registry.md) are the output of the registry's own generator.
It has no caller in the repository; a program of five lines, built against the driver's objects, writes them:

```fortran
program docgen
  use Morph_Register_m,     only: Register_Morph
  use Morph_Input_Registry, only: reg
  call Register_Morph()
  call reg%generate_markdown('registry.md')
end program
```

```bash
O=build/src/app/CMakeFiles/MORPH.dir/config
gfortran -O3 -flto -cpp -ffree-line-length-none -Ibuild/modules docgen.f90 \
  $O/Morph_Registry.f90.o $O/Register_Morph.f90.o $O/Morph_Config_Types.f90.o -o docgen
./docgen        # writes registry.md: its tables go to docs/user/reference/registry.md
```

Escape a `<` of a description as `&lt;` in the page, or the browser takes it for a tag.

---

## Documentation

The site is built with [Zensical](https://zensical.org) from `docs/` and `mkdocs.yml`. A new page goes into the `nav`
of `mkdocs.yml`.

```bash
pip install -r requirements-docs.txt
zensical serve            # preview at http://localhost:8000
zensical build --strict   # what CI checks: fails on a broken link or anchor
```

Write links relative to the page: a link that starts with `/` would leave the published site, and CI refuses it.
`docs/stylesheets/hydra.css` is the Hydra scheme of the home page, shared by every code of the suite: copy it, do not
edit it here. MORPH's own colours are in `docs/stylesheets/extra.css`.

When a change touches what a page states (a key, a status, a measured number, a test count), update the page in the
same pull request.

---

## Pull request checklist

- [ ] Builds with gfortran, with and without `--use-openmp`.
- [ ] `ctest --test-dir build` passes; every guard passes.
- [ ] New behaviour has a test registered in `test/CMakeLists.txt`, and the floor of `.github/workflows/ctest.yml`
      is raised to the new number of tests.
- [ ] The parameter registry page is written again if input keys changed.
- [ ] Documentation updated; `zensical build --strict` passes.
