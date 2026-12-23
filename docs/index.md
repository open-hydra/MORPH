---
title: MORPH
hide:
  - navigation
  - toc
---

<div class="morph-hero" markdown>

<div class="morph-hero__text" markdown>

<p class="morph-hero__eyebrow">HYDRA CFD SUITE · UNDER DEVELOPMENT</p>

<h1 class="morph-hero__title">MORPH</h1>

<p class="morph-hero__lead">Open-source mesh-motion library for structured multi-block grids: it moves the nodes,
rebuilds the geometry, and keeps the discrete geometric conservation law exact to round-off.</p>

<p class="morph-hero__cmd"><span>$</span> ./install.sh build --compilers=gnu --use-openmp</p>

[Get started](getting-started/index.md){ .md-button .md-button--primary }
[Verification](vv/index.md){ .md-button .morph-hero__ghost }

<p class="morph-hero__name"><strong>M</strong>esh m<strong>O</strong>tion, <strong>R</strong>emeshing and
<strong>P</strong>ositioning <strong>H</strong>andler</p>

</div>

<!-- The hero figure is docs/images/home-hero.svg (docs/images/home-hero.py draws it), drawn by extra.css as a
     background: without the file the hero shows only its own background. -->
<div class="morph-hero__shot" aria-hidden="true"><div class="morph-hero__figure"></div></div>

</div>

<p class="morph-kicker">The library</p>

## Meshes that move, volumes that balance { .morph-heading }

<p class="morph-sub" markdown>MORPH moves the nodes of a structured multi-block mesh and gives a finite-volume solver
what it needs from them: volumes, metrics, face normals, and the volume each face swept. Start with the
[Quick Start](getting-started/quick-start.md): a mesh of three warped blocks moves for 20 steps and checks itself.</p>

<div class="morph-tools" markdown>

[:material-axis-arrow: <b>Motion laws</b> <i>Static, rigid translation, an analytic 3-D wave, a receding face (nodeshift), or positions decided by the caller (given).</i>](theory/motion/index.md){ .morph-tool }
[:material-cube-outline: <b>Exact cell geometry</b> <i>Signed volumes (the exact volume of the trilinear cell), metric tensor, face normals and areas; one orientation sign per block; an inverted cell is caught.</i>](theory/geometry/index.md){ .morph-tool }
[:material-scale-balance: <b>Discrete GCL</b> <i>Swept volumes that telescope: the volume change and the swept volumes agree to round-off for any node motion.</i>](theory/geometry/gcl.md){ .morph-tool }
[:material-vector-curve: <b>Smoothed interior</b> <i>Lineal springs on the grid edges spread a receding face into its block; the same bits at any number of threads.</i>](theory/motion/smoothing.md){ .morph-tool }
[:material-fire: <b>Surface regression</b> <i>A 2-D level set on blocks split among ranks, a narrow band, and wall nodes held on the burning surface.</i>](theory/regression/index.md){ .morph-tool }
[:material-puzzle-outline: <b>A library to embed</b> <i>It never stops and does no I/O; every call returns a status, and the caller's own MPI talks to the ranks.</i>](development/library.md){ .morph-tool }

</div>

<p class="morph-kicker"></p>

## Hydra CFD Suite { .morph-heading }

<p class="morph-sub">Hydra couples solvers of gases, real fluids, solids, particles and radiation in one
simulation. MORPH is its mesh-motion library, born as the mesh-motion component of FUSS.</p>

<div class="hydra" markdown>

<div class="hydra__case" markdown>

<p class="hydra__label">Your case</p>

<p class="hydra__file" markdown>:material-grid: structured mesh</p>

<p class="hydra__file" markdown>:material-database: [databases](https://open-hydra.github.io/ATLAS/databases/)</p>

</div>

<div class="hydra__atlas" markdown>

<p class="hydra__name">ATLAS</p>

<p class="hydra__tools" markdown>[GPB](https://open-hydra.github.io/ATLAS/user-guide/gpb/) [BCB](https://open-hydra.github.io/ATLAS/user-guide/bcb/) [ICB](https://open-hydra.github.io/ATLAS/user-guide/icb/) [STB](https://open-hydra.github.io/ATLAS/user-guide/stb/) [MDB](https://open-hydra.github.io/ATLAS/user-guide/mdb/) [KAnT](https://open-hydra.github.io/ATLAS/user-guide/kant/)</p>

</div>

<div class="hydra__link">
<span class="hydra__link-line"></span>
<span class="hydra__link-bottom">input files for each run</span>
</div>

<div class="hydra__suite" markdown>

<p class="hydra__label" markdown>[Hydra](https://github.com/open-hydra) · the coupled simulation</p>

<div class="hydra__solvers" markdown>

[<b>MOSE</b> compressible flow <i>ideal-gas</i>](https://github.com/open-hydra/MOSE){ .hydra__solver .hydra__solver--gas }
[<b>GROOT</b> radiative transfer <i>no ATLAS phase</i>](https://github.com/open-hydra/GROOT){ .hydra__solver .hydra__solver--radiation }
[<b>ARES</b> real-fluid flow <i>real-fluid</i>](https://github.com/open-hydra/ARES){ .hydra__solver .hydra__solver--fluid }
[<b>FUSS</b> heat conduction in solids <i>solid</i>](https://github.com/open-hydra/FUSS){ .hydra__solver .hydra__solver--solid }
[<b>IGLOO</b> Lagrangian particles <i>dispersed</i>](https://github.com/open-hydra/IGLOO){ .hydra__solver .hydra__solver--particle }
[<b>ICE</b> Eulerian particles <i>dispersed</i>](https://github.com/open-hydra/ICE){ .hydra__solver .hydra__solver--particle }

</div>

</div>

<div class="hydra__libs" markdown>

<p class="hydra__label">Built on</p>

[<b>MORPH</b> mesh motion and geometry](https://github.com/open-hydra/MORPH){ .hydra__lib .is-here }
[<b>ORION</b> Tecplot, VTK and PLOT3D I/O](https://MarcoGrossi92.github.io/ORION/){ .hydra__lib }
[<b>FLINT</b> thermochemistry](https://MarcoGrossi92.github.io/FLINT/){ .hydra__lib }
[<b>OSLO</b> ODE integrators](https://github.com/MarcoGrossi92/OSLO){ .hydra__lib }
[<b>FiNeR</b> INI file parser](https://github.com/szaghi/FiNeR){ .hydra__lib }

</div>

</div>

<div class="morph-links" markdown>

[Quick Start](getting-started/quick-start.md)
[User Guide](user/index.md)
[Input Parameters](user/reference/registry.md)
[Theory](theory/index.md)
[Verification](vv/index.md)
[Developer Guide](development/index.md)

</div>
