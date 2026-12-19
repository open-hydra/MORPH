"""Draws narrow-band-start.svg: the band of the regression's start, the active blocks round the front and the inactive
ones elsewhere, with each block's least distance from the extended front.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/narrow-band-start.py build docs/theory/regression/images/narrow-band-start.svg

An optional third argument names a directory for PNG previews. The script compiles narrow-band-start.f90, next to it,
against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory and
plots what it wrote: the start (Morph_Regression_Init, M = 4, t0 = 0, h = 1/32 m) on a grain in its casing; its active
blocks (shaded) among the 11 x 5 blocks of 8 x 8 nodes, the extended front, the line at M h + t0 from it, and in each
block the least distance of its nodes from the extended front in units of h (Morph_AABB_Nearest on the start's front
and tree, at every node of the grid). The script stops if a block is active where that least distance exceeds
M h + t0 or inactive where it does not, or if the run does not give the numbers of the caption (25 active blocks of
55, the inactive ones 4.3 h or more from the front). Needs gfortran, numpy and matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "narrow-band-start",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.text import Text  # noqa: E402

NAME = "narrow-band-start"
HERE = os.path.dirname(os.path.abspath(__file__))
MAGENTA, ROSE, GREY, AMBER, TEAL, BLUE = "#db2777", "#f472b6", "#8c8c8c", "#f59e0b", "#14b8a6", "#3b82f6"


def run(build):
    """Compiles NAME.f90 against the build, runs it in a temporary directory and returns the arrays it wrote."""
    lib = [os.path.join(build, "src", "lib", "libMORPHL.a"),
           os.path.join(build, "lib", "ORION", "src", "fortran", "lib", "libORION.a")]
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, NAME)
        subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(build, "modules"),
                        os.path.join(HERE, NAME + ".f90")] + lib + ["-o", exe], check=True, cwd=tmp)
        subprocess.run([exe], check=True, cwd=tmp)
        return read(os.path.join(tmp, "out.txt"))


def read(path):
    """The arrays of out.txt: a line '@ name n1 n2', then its n1 n2 values in Fortran order, one per line."""
    with open(path) as f:
        lines = f.read().split("\n")
    out, k = {}, 0
    while k < len(lines):
        if lines[k].startswith("@"):
            _, name, n1, n2 = lines[k].split()
            n1, n2 = int(n1), int(n2)
            out[name] = np.array([float(v) for v in lines[k + 1:k + 1 + n1 * n2]]).reshape((n1, n2), order="F")
            k += 1 + n1 * n2
        else:
            k += 1
    return out


def need(ok, what):
    """Stops when the run does not give what the caption states."""
    if not ok:
        sys.exit(NAME + ": the run differs from the caption: " + what)


def grid(d):
    """nbn, nblk, h, x0 of the level-set grid, the coordinates of its nodes and the extent of their squares."""
    g = d["grid"][0]
    nbn, nblk, h, x0 = int(g[0]), (int(g[1]), int(g[2])), g[3], (g[4], g[5])
    nx, ny = nblk[0] * nbn, nblk[1] * nbn
    xs, ys = x0[0] + h * np.arange(nx), x0[1] + h * np.arange(ny)
    ext = [x0[0] - 0.5 * h, x0[0] + (nx - 0.5) * h, x0[1] - 0.5 * h, x0[1] + (ny - 0.5) * h]
    return nbn, nblk, h, x0, xs, ys, ext


def save(fig, out, preview):
    """The SVG; with a preview directory, NAME.png (white) and NAME-dark.png (the dark scheme, simulated) there."""
    fig.savefig(out, format="svg", bbox_inches="tight", metadata={"Date": None}, dpi=150)
    if preview:
        os.makedirs(preview, exist_ok=True)
        fig.savefig(os.path.join(preview, NAME + ".png"), dpi=110, bbox_inches="tight", facecolor="white")
        for t in fig.findobj(Text):
            t.set_color("#e3e5ea")
        fig.savefig(os.path.join(preview, NAME + "-dark.png"), dpi=110, bbox_inches="tight", facecolor="#1e2029")


def main():
    build, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    preview = sys.argv[3] if len(sys.argv) > 3 else None
    d = run(build)
    nbn, nblk, h, x0, xs, ys, ext = grid(d)
    m, t0 = d["par"][0][0], d["par"][0][1]
    thr = m * h + t0
    active = d["active"][0] > 0.5
    dist = d["dist"]
    dmin = np.array([dist[(b % nblk[0]) * nbn:(b % nblk[0] + 1) * nbn, (b // nblk[0]) * nbn:(b // nblk[0] + 1) * nbn].min()
                     for b in range(nblk[0] * nblk[1])])
    need(np.array_equal(active, dmin <= thr), "each block active exactly where a node is within M h + t0")
    need(int(active.sum()) == 25 and active.size == 55, "25 active blocks of 55")
    need(round(dmin[~active].min() / h, 1) == 4.3, "the inactive blocks 4.3 h or more from the front")
    w = nbn * h

    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.2, top=0.98)
    for b in range(nblk[0] * nblk[1]):
        xc, yc = ext[0] + (b % nblk[0]) * w, ext[2] + (b // nblk[0]) * w
        if active[b]:
            ax.add_patch(Rectangle((xc, yc), w, w, fc=ROSE, alpha=0.3, ec="none"))
        ax.text(xc + 0.5 * w, yc + 0.5 * w, "%.1f" % (dmin[b] / h), ha="center", va="center", fontsize=8)
    xe, ye = ext[0] + w * np.arange(nblk[0] + 1), ext[2] + w * np.arange(nblk[1] + 1)
    ax.add_collection(LineCollection([[(x, ye[0]), (x, ye[-1])] for x in xe] + [[(xe[0], y), (xe[-1], y)] for y in ye],
                                     colors=GREY, linewidths=0.6))
    ax.contour(xs, ys, dist.T, levels=[thr], colors=AMBER, linewidths=1.0, linestyles=[(0, (4, 2))])
    fx, fs = d["frontE_x"], d["frontE_seg"].astype(int) - 1
    ax.add_collection(LineCollection([fx[:, s].T for s in fs.T], colors=MAGENTA, linewidths=1.3))
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("r (m)")
    ax.set_xticks([0, 0.5, 1, 1.5, 2])
    ax.set_yticks([0, 0.5, 1])
    handles = [Patch(fc=ROSE, alpha=0.3, ec="none", label="active block"),
               Patch(fc="none", ec=GREY, lw=0.6, label="inactive block"),
               Line2D([], [], color=MAGENTA, lw=1.3, label="extended front"),
               Line2D([], [], color=AMBER, lw=1.0, ls=(0, (4, 2)), label="%g h from it" % m)]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4, frameon=False,
              handlelength=1.8, columnspacing=1.4)
    save(fig, out, preview)


if __name__ == "__main__":
    main()
