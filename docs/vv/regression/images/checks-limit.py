"""Draws checks-limit.svg: the limit of the counts of Morph_LS_Checks_Fluid, a touch and an end in one group.

    python3 docs/vv/regression/images/checks-limit.py <build> <out.svg> [preview.png]

<build> is a build directory of MORPH (build, as CMake made it): the script compiles checks-limit.f90, next to it,
against its modules and libraries (libMORPHL.a, libORION.a), runs it in a temporary directory and draws what it wrote:
the unit test's case "a touch and an end in one group cancel (the limit)" (test/unit/test_morph_ls_checks.f90,
subroutine one_group), psi node by node at the start and at the end of a sub-step. The figure draws, at the start and
at the end, the fluid inside its zero level (Morph_LS_Contour's, its segments chained into loops), the grid's nodes
and the two nodes that change sign. The script stops unless Morph_LS_Checks_Fluid gives the counts of the caption and
the zero levels have the loops it states. From a checkout and a build:

    python3 docs/vv/regression/images/checks-limit.py build docs/vv/regression/images/checks-limit.svg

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
    "svg.hashsalt": "checks-limit",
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
BOX = (28, 40, 18, 30)                 # the nodes drawn, numbered from 1 as in the test


def run(build):
    """Compile and run checks-limit.f90 in a temporary directory; the text it wrote."""
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "checks-limit.f90")
    build = os.path.abspath(build)
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, "limit")
        subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(build, "modules"), src,
                        os.path.join(build, "src", "lib", "libMORPHL.a"),
                        os.path.join(build, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                       check=True, capture_output=True, cwd=tmp)
        subprocess.run([exe], check=True, capture_output=True, cwd=tmp, env=dict(os.environ, OMP_NUM_THREADS="1"))
        with open(os.path.join(tmp, "checks.txt")) as f:
            return f.read()


def parse(text):
    """The counts, psi_prev and psi (N1 x N2), and the zero levels: vertices (as node numbers from 1), segments and
    the segment after each."""
    r = {"f0": np.zeros((N1, N2)), "f1": np.zeros((N1, N2)), "level": {}}
    cur = None
    for line in text.splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "CHECKS":
            r["checks"] = (int(p[1]), int(p[2]), float(p[3]), int(p[4]))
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
        lv["v"] = (np.array(lv["v"]) - X0) / H + 1.0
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


def area(p):
    return 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    r = parse(run(sys.argv[1]))
    start, end = loops(r["level"]["START"]), loops(r["level"]["END"])
    # the start: two fluid regions (counter-clockwise) and the island's hole (clockwise); the end: one region
    signs0 = sorted(np.sign(area(p)) for p in start)
    signs1 = sorted(np.sign(area(p)) for p in end)
    changed = np.argwhere((r["f0"] > 0.0) != (r["f1"] > 0.0)) + 1
    ok = r["checks"][0:2] == (0, 0) and r["checks"][3] == 0
    ok = ok and signs0 == [-1.0, 1.0, 1.0] and signs1 == [1.0]
    ok = ok and changed.tolist() == [[33, 23], [34, 24]]
    if not ok:
        sys.exit("the run does not give what the caption states")

    i0, i1, j0, j1 = BOX
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 3.3))
    for ax, lps, f, title in ((axs[0], start, r["f0"], "start of the sub-step"),
                              (axs[1], end, r["f1"], "end of the sub-step")):
        verts, codes = [], []
        for p in lps:
            verts += list(p) + [p[0]]
            codes += [Path.MOVETO] + [Path.LINETO] * (len(p) - 1) + [Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(np.array(verts), codes), facecolor=ROSE, alpha=0.28, lw=0, zorder=0))
        for p in lps:
            q = np.vstack([p, p[:1]])
            ax.plot(q[:, 0], q[:, 1], color=MAGENTA, lw=1.3, zorder=2)
        ii, jj = np.meshgrid(np.arange(i0, i1 + 1), np.arange(j0, j1 + 1), indexing="ij")
        fl = f[ii - 1, jj - 1] > 0.0
        ax.plot(ii[fl], jj[fl], "o", ms=3.6, color=MAGENTA, mew=0, zorder=3)
        ax.plot(ii[~fl], jj[~fl], "o", ms=3.6, mfc="none", mec=GREY, mew=0.8, zorder=3)
        ax.plot(changed[:, 0], changed[:, 1], "o", ms=15, mfc="none", mec=AMBER, mew=1.5, zorder=4)
        ax.set_title(title, fontsize=9.5)
        ax.set_xlim(i0 - 0.6, i1 + 0.6)
        ax.set_ylim(j0 - 0.6, j1 + 0.6)
        ax.set_aspect("equal")
        ax.axis("off")
    handles = [Patch(facecolor=ROSE, alpha=0.28, edgecolor=MAGENTA, lw=1.3, label="the fluid, inside its zero level"),
               Line2D([], [], color=MAGENTA, marker="o", ms=3.6, mew=0, lw=0, label="fluid node"),
               Line2D([], [], color=GREY, marker="o", ms=3.6, mfc="none", mew=0.8, lw=0, label="solid node"),
               Line2D([], [], color=AMBER, marker="o", ms=11, mfc="none", mew=1.5, lw=0,
                      label="the two nodes that change")]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.06))
    fig.subplots_adjust(wspace=0.08, bottom=0.07, top=0.93)
    fig.savefig(sys.argv[2], format="svg", bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) > 3:
        fig.savefig(sys.argv[3], dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
