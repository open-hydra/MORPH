"""Draws the figure of the home page, docs/images/home-hero.svg, from a run of the driver.

    python docs/images/home-hero.py <case dir> [out.svg]

<case dir> is a run of test/driver/multiblock/input-nodeshift-bump.ini, as `ctest -L driver` leaves it in
build/test/driver/nodeshift-bump-omp1 (or as the Quick Start makes it by hand with that input): INPUT/mesh.p3d is the
mesh of three warped blocks that MORPH read, OUTPUT/mesh.p3d the mesh after 20 steps. Block 1's i-low face recedes,
faster at its centre, and the smoothed interior spreads the bump into the block. The figure draws the grid lines of the
block faces after the run (block 1 in rose, the static blocks 2 and 3 paler), the middle k plane of block 1, and the
receding face as it was read (faint). Transparent background, for the dark hero of the home page; the SVG carries no
date, so the same run gives the same file. Needs numpy and matplotlib.
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "morph-home-hero"   # fixed ids in the SVG
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROSE = "#f472b6"
PALE = "#fbd5e8"
MIST = "#ffffff"


def read_p3d(path):
    """The blocks of a PLOT3D ASCII multiblock file (3-D), each an array x[d, i, j, k]."""
    with open(path) as f:
        tok = f.read().split()
    pos = 0
    nb = int(tok[pos])
    pos += 1
    shape = []
    for _ in range(nb):
        shape.append(tuple(int(t) for t in tok[pos:pos + 3]))
        pos += 3
    blocks = []
    for ni, nj, nk in shape:
        n = ni * nj * nk
        x = np.empty((3, ni, nj, nk))
        for d in range(3):
            # i fastest, then j, then k
            x[d] = np.array(tok[pos:pos + n], dtype=float).reshape((nk, nj, ni)).transpose(2, 1, 0)
            pos += n
        blocks.append(x)
    return blocks


def face_lines(x):
    """The grid lines that lie on the six faces of a block: a list of (3, n) polylines."""
    _, ni, nj, nk = x.shape
    lines = []
    for i in (0, ni - 1):
        lines += [x[:, i, j, :] for j in range(nj)] + [x[:, i, :, k] for k in range(nk)]
    for j in (0, nj - 1):
        lines += [x[:, i, j, :] for i in range(ni)] + [x[:, :, j, k] for k in range(nk)]
    for k in (0, nk - 1):
        lines += [x[:, i, :, k] for i in range(ni)] + [x[:, :, j, k] for j in range(nj)]
    return lines


def plane_lines(x, k):
    """The grid lines of the k plane of a block."""
    _, ni, nj, _ = x.shape
    return [x[:, i, :, k] for i in range(ni)] + [x[:, :, j, k] for j in range(nj)]


def main():
    case = sys.argv[1] if len(sys.argv) > 1 else "."
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                              "home-hero.svg")
    before = read_p3d(os.path.join(case, "INPUT", "mesh.p3d"))
    after = read_p3d(os.path.join(case, "OUTPUT", "mesh.p3d"))

    fig = plt.figure(figsize=(8, 6), dpi=200)
    ax = fig.add_subplot(projection="3d")
    ax.set_proj_type("persp", focal_length=0.6)
    fig.patch.set_alpha(0.0)
    ax.patch.set_alpha(0.0)

    # the receding face as it was read, faint
    x0 = before[0]
    for line in [x0[:, 0, j, :] for j in range(x0.shape[2])] + [x0[:, 0, :, k] for k in range(x0.shape[3])]:
        ax.plot(*line, color=MIST, alpha=0.28, lw=0.9, ls=(0, (2, 2)))

    # the static blocks, pale
    for x in after[1:]:
        for line in face_lines(x):
            ax.plot(*line, color=PALE, alpha=0.55, lw=0.8)

    # the receding block, rose, with its middle k plane
    x1 = after[0]
    for line in face_lines(x1):
        ax.plot(*line, color=ROSE, alpha=0.95, lw=1.3)
    for line in plane_lines(x1, x1.shape[3] // 2):
        ax.plot(*line, color=ROSE, alpha=0.55, lw=0.9)
    face = x1[:, 0, :, :].reshape(3, -1)
    ax.scatter(*face, color="#fce7f3", s=6, alpha=0.9, depthshade=False)

    ax.set_box_aspect((0.4, 0.3, 0.2), zoom=1.25)
    ax.view_init(elev=24, azim=-58)
    ax.set_axis_off()
    fig.subplots_adjust(0, 0, 1, 1)
    fig.savefig(out, transparent=True, metadata={"Date": None})

    # matplotlib ends many lines of path data with a blank, which git reports: drop them (no meaning in SVG)
    with open(out) as f:
        lines = [line.rstrip() for line in f]
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("home-hero.py: %s" % out)


if __name__ == "__main__":
    main()
