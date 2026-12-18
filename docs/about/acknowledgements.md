# Acknowledgements

MORPH is built upon several open-source projects.

## FUSS

**Fourier Un-Steady Solver**

- **Repository:** [github.com/open-hydra/FUSS](https://github.com/open-hydra/FUSS)
- **License:** GPL v3.0

MORPH was FUSS's mesh-motion component before it became a repository of its own: its first files are a byte-for-byte
copy of FUSS's `src/lib/morph`, its geometry kernels were moved from FUSS's `Lib_Metrics.f90`, and its build files,
guards and input registry are adapted from FUSS's. See [Origin and Roadmap](../development/roadmap.md).

## FiNeR

**Fortran INI ParseR and generator**

- **Repository:** [github.com/szaghi/FiNeR](https://github.com/szaghi/FiNeR)
- **License:** multi-licensed: GPL v3.0, BSD 2-Clause, BSD 3-Clause or MIT

FiNeR is a pure Fortran 2003+ OOP library for reading and writing INI configuration files. The MORPH driver uses
FiNeR to parse `input.ini`. FiNeR depends on PENF, StringiFor, FACE, FLAP and BeFoR64 (same author, same licenses),
which `install.sh` clones. The library `MORPHL` does not use FiNeR.

## ORION

**I/O Library for Fortran**

- **Repository:** [github.com/MarcoGrossi92/ORION](https://github.com/MarcoGrossi92/ORION)
- **License:** GPL v3.0

ORION provides built-in functions to read and write files in different formats. The MORPH driver uses ORION to read
and write its meshes in PLOT3D and Tecplot ASCII. The library `MORPHL` does not use ORION.

## TecIO

**Tecplot binary I/O library** (optional)

- **Provider:** Tecplot, Inc.
- **License:** Tecplot's TecIO license agreement (`lib/TecIO/teciosrc/tecio_license_agreement.txt` in ORION)

TecIO ships with ORION and is built only with `--use-tecio`; the default is off.

## Documentation Tools

### Zensical

**Static Site Generator**

- **Website:** [zensical.org](https://zensical.org)
- **License:** MIT
- **Contribution:** Documentation site generation, by the team of Material for MkDocs

Zensical builds MORPH's documentation from `mkdocs.yml`.

## License Compliance

MORPH respects all licenses of dependencies and foundations:

- **GPL v3.0**: FUSS, ORION
- **GPL v3.0 / BSD / MIT** (multi-licensed): FiNeR and its dependencies
- **TecIO license agreement**: TecIO (optional)

See the [License](license.md) page for MORPH's full license text.

---
