"""Draws checks-touch-gone.svg: a sub-step in which two ports join and an island of propellant burns out.

    python3 docs/theory/regression/images/checks-touch-gone.py <build> <out.svg> [preview.png]

<build> is a build directory of MORPH (build, as CMake made it): the script compiles checks-touch-gone.f90, next to
it, against its modules and libraries (libMORPHL.a, libORION.a), runs it in a temporary directory and draws what it
wrote. On the grid of the unit test (test/unit/test_morph_ls_checks.f90), psi at the start and at the end of a
sub-step of stroke h: two round ports that join, and a ring port round an island of propellant that burns out. The
figure draws the fluid at the end, filled, inside its zero level, the zero level at the start, and the nodes that
turn from solid to fluid; the zero levels are Morph_LS_Contour's, its segments chained into loops. The counts are
Morph_LS_Checks_Fluid's, for the sub-step and for each event alone; the script stops unless they are those of the
caption. From a checkout and a build:

    python3 docs/theory/regression/images/checks-touch-gone.py build docs/theory/regression/images/checks-touch-gone.svg

Needs gfortran, numpy and matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "checks-touch-gone",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, PathPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402

MAGENTA = "#db2777"
ROSE = "#f472b6"
GREY = "#8c8c8c"
AMBER = "#f59e0b"
H = 1.0 / 32.0
X0 = np.array([-0.75, -0.625])
N1, N2 = 40, 32


def run(build):
    """Compile and run checks-touch-gone.f90 in a temporary directory; the text it wrote."""
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "checks-touch-gone.f90")
    build = os.path.abspath(build)
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, "checks")
        subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(build, "modules"), src,
                        os.path.join(build, "src", "lib", "libMORPHL.a"),
                        os.path.join(build, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                       check=True, capture_output=True, cwd=tmp)
        subprocess.run([exe], check=True, capture_output=True, cwd=tmp, env=dict(os.environ, OMP_NUM_THREADS="1"))
        with open(os.path.join(tmp, "checks.txt")) as f:
            return f.read()


def parse(text):
    """The counts per case, psi_prev and psi (N1 x N2), and the zero levels: vertices (in h from the first node),
    segments and the segment after each."""
    r = {"checks": {}, "f0": np.zeros((N1, N2)), "f1": np.zeros((N1, N2)), "level": {}}
    cur = None
    for line in text.splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "CHECKS":
            r["checks"][p[1]] = (int(p[2]), int(p[3]), float(p[4]), int(p[5]))
        elif p[0] == "PSI":
            i, j = int(p[1]) - 1, int(p[2]) - 1
            r["f0"][i, j], r["f1"][i, j] = float(p[3]), float(p[4])
        elif p[0] == "LEVEL":
            cur = {"v": [], "s": []}
            r["level"][p[1]] = cur
        elif p[0] == "V":
            cur["v"].append([float(q) for q in p[1:3]])
        elif p[0] == "S":
            cur["s"].append([int(q) for q in p[1:4]])
    for lv in r["level"].values():
        lv["v"] = (np.array(lv["v"]) - X0) / H
        lv["s"] = np.array(lv["s"])
    return r


def loops(lv):
    """The closed loops of a zero level, each a list of points, the segments chained by the one after each."""
    seg, nxt = lv["s"][:, :2] - 1, lv["s"][:, 2] - 1
    seen = np.zeros(len(seg), bool)
    out = []
    for s0 in range(len(seg)):
        if seen[s0]:
            continue
        pts, s = [], s0
        while not seen[s]:
            seen[s] = True
            pts.append(lv["v"][seg[s, 0]])
            s = nxt[s]
            if s < 0:
                sys.exit("a zero level that is not closed")
        if s != s0:
            sys.exit("a zero level whose segments do not close on themselves")
        out.append(np.array(pts))
    return out


def compound(lps):
    verts, codes = [], []
    for p in lps:
        verts += list(p) + [p[0]]
        codes += [Path.MOVETO] + [Path.LINETO] * (len(p) - 1) + [Path.CLOSEPOLY]
    return Path(np.array(verts), codes)


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    r = parse(run(sys.argv[1]))
    c = r["checks"]
    if not (c["BOTH"][0:2] == (1, 1) and c["BOTH"][3] == 0 and c["PORTS"][0:2] == (1, 0) and c["RING"][0:2] == (0, 1)):
        sys.exit("the run does not give what the caption states")
    start, end = loops(r["level"]["START"]), loops(r["level"]["END"])
    if not (len(start) == 4 and len(end) == 2):
        sys.exit("the run does not give what the caption states")
    changed = np.argwhere((r["f0"] <= 0.0) & (r["f1"] > 0.0))
    if np.any((r["f0"] > 0.0) & (r["f1"] <= 0.0)):
        sys.exit("a node back to solid")

    fig, ax = plt.subplots(figsize=(7.0, 3.3))
    j0, j1 = 7, 24
    ii, jj = np.meshgrid(np.arange(N1), np.arange(j0, j1 + 1), indexing="ij")
    ax.plot(ii.ravel(), jj.ravel(), ".", ms=1.6, color=GREY, alpha=0.6, zorder=1, rasterized=True)
    ax.add_patch(PathPatch(compound(end), facecolor=ROSE, alpha=0.28, lw=0, zorder=0))
    for p in end:
        q = np.vstack([p, p[:1]])
        ax.plot(q[:, 0], q[:, 1], color=MAGENTA, lw=1.3, zorder=3)
    for p in start:
        q = np.vstack([p, p[:1]])
        ax.plot(q[:, 0], q[:, 1], color=GREY, lw=1.1, ls=(0, (3, 2)), zorder=3)
    ax.plot(changed[:, 0], changed[:, 1], "o", ms=3.4, color=AMBER, mew=0, zorder=4)
    ax.text(11.35, j1 - 0.3, "two ports join: ntouch = 1", ha="center", va="top", fontsize=9)
    ax.text(31.35, j1 - 0.3, "an island burns out: ngone = 1", ha="center", va="top", fontsize=9)
    ax.plot([34.5, 38.5], [j0 + 0.2, j0 + 0.2], color=GREY, lw=1.4)
    ax.text(36.5, j0 + 0.45, "4h", ha="center", va="bottom", fontsize=8.5)
    handles = [Line2D([], [], color=GREY, lw=1.1, ls=(0, (3, 2)), label="zero level at the start"),
               Patch(facecolor=ROSE, alpha=0.28, edgecolor=MAGENTA, lw=1.3, label="the fluid at the end"),
               Line2D([], [], color=AMBER, marker="o", ms=3.4, mew=0, lw=0, label="nodes that turn to fluid"),
               Line2D([], [], color=GREY, marker=".", ms=1.6, alpha=0.6, lw=0, label="the grid's nodes")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.0), ncol=4, frameon=False, fontsize=8.5,
              handlelength=1.8, columnspacing=1.2)
    ax.set_xlim(-0.6, N1 - 0.4)
    ax.set_ylim(j0 - 0.5, j1 + 0.5)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.savefig(sys.argv[2], format="svg", bbox_inches="tight", dpi=150, metadata={"Date": None})
    if len(sys.argv) > 3:
        fig.savefig(sys.argv[3], dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
