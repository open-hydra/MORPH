# Mesh Quality

After every step `Morph_Update` checks that no cell of the block has folded. `Morph_Quality_Check`
(`src/lib/quality/Morph_Quality.f90`) scans the cells for a non-positive corner Jacobian, the primary test, and for a
non-positive signed volume, the coarser backstop.

## Why a signed test

An unsigned volume cannot detect a tangled cell. FUSS's legacy volume summed five tetrahedra taking the absolute value
of each, so an inverted cell still reported a positive volume: a mesh that had folded produced plausible-looking
geometry, and NaNs several steps later, far from the cause. The signed Jacobian is what detects the inversion.

## The corner Jacobian

A hexahedron is untangled when the Jacobian determinant of its trilinear map is positive throughout. For the element
shapes of interest it suffices to test the eight corners, where the determinant takes its extreme values. At each
corner the three edges that leave it along $i$, $j$ and $k$, oriented towards increasing index,
$\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3$, give

$$
J_\text{corner} = \mathbf{e}_1 \cdot (\mathbf{e}_2 \times \mathbf{e}_3),
\qquad
J_\text{min} = \min_\text{8 corners} J_\text{corner}.
$$

| Test | Status | Message |
|------|--------|---------|
| $J_\text{min} \le 0$ in a cell | `MORPH_ERR_JACOBIAN` (3) | `mesh tangled: non-positive corner Jacobian` |
| else, a signed volume $\le 0$ | `MORPH_ERR_NEGVOL` (2) | `non-positive signed cell volume` |

The status carries the first offending cell, in $k$, $j$, $i$ order. Both tests are taken in the orientation of the
block (`geom%orient`, [Cell Geometry](index.md)): on a left-handed block a valid cell has a negative signed volume and
negative corner Jacobians, and the check is that of its mirror image.

## Cost

The scan is one parallel pass over the cells with a minimum reduction of the volume and of the corner Jacobian; the
two minima come back to the caller, so that a solver can log a trend and see a mesh degrade before it fails. Only when
one of them is not positive does a second, serial pass locate the cell: nothing on the healthy path, and no critical
section in the parallel loop.

`Morph_Update` keeps neither minimum and the driver logs neither: the figure below calls `Morph_Quality_Check` on the
mesh of every step of two driver runs.

<figure>
  --8<-- "docs/theory/images/quality-minima.svg"
  <figcaption>Block 1's two minima after every step of the driver's bump case: its test inputs with steps = 60 instead of 20 and a snapshot of every step, nothing else changed (shaded: the 20 test steps). Under the smoothed interior the corner Jacobian of the cell next to the bump's centre falls to zero while the smallest volume is still half its value as read, and the check refuses step 34 (status 3); the line law goes on until step 40, refused because it would consume the centre line (status 2).</figcaption>
</figure>

## Where it runs

`Morph_Update` runs the check after the geometry has been rebuilt, when the rebuild itself succeeded (the rebuild
already refuses a cell turned against its block, a volume or determinant that is not finite and a singular metric
tensor, see [Cell Geometry](index.md)). The check
reports and never stops: the caller decides whether to abort, retry with a smaller step, or remesh. `Morph_Run` and
the driver stop the run ([Run a Case](../../user/run-a-case.md)).
