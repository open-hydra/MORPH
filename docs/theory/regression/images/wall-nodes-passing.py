"""Draws wall-nodes-passing.svg: a node passed across the anchor, then the union, on half a tooth of propellant.

    python3 docs/theory/regression/images/wall-nodes-passing.py <build> <out.svg> [preview.png]

<build> is a build directory of MORPH (build, as CMake made it): the script compiles wall-nodes-passing.f90, next to
it, against its modules and libraries (libMORPHL.a, libORION.a), runs it in a temporary directory and draws what it
wrote. The program is the unit test's half tooth (test/unit/test_morph_ls_nodes.f90, subroutine tooth), burnt to
step 9 by Morph_LS_Nodes_Step with the passing on. The figure draws the top of the tooth beside the symmetry plane at
steps 6 to 9, the sides of the span before the anchor and of the span after it: step 7, where the top gives a node to
the flank (the anchor's role moves from node 3 to node 2), and step 9, where the top, left with one side, unites with
the flank and node 2 passes into the merged span too. The places are those of the run, and the zero level drawn is
that of the bicubic the nodes read (Morph_LS_Fill_Eval), sampled on a lattice of h/20. The script stops if the run
does not give the counts and anchors the caption states. From a checkout and a build:

    python3 docs/theory/regression/images/wall-nodes-passing.py build docs/theory/regression/images/wall-nodes-passing.svg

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
    "svg.hashsalt": "wall-nodes-passing",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

MAGENTA = "#db2777"
ROSE = "#f472b6"
GREY = "#8c8c8c"
AMBER = "#f59e0b"
BLUE = "#3b82f6"
H = 1.0 / 32.0
XT, YT = -0.4921875, 0.234375          # the plane and the top, as the program
NLAB = 4                               # nodes labelled


def run(build):
    """Compile and run wall-nodes-passing.f90 in a temporary directory; the text it wrote."""
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "wall-nodes-passing.f90")
    build = os.path.abspath(build)
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, "passing")
        subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(build, "modules"), src,
                        os.path.join(build, "src", "lib", "libMORPHL.a"),
                        os.path.join(build, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                       check=True, capture_output=True, cwd=tmp)
        subprocess.run([exe], check=True, capture_output=True, cwd=tmp, env=dict(os.environ, OMP_NUM_THREADS="1"))
        with open(os.path.join(tmp, "passing.txt")) as f:
            return f.read()


def parse(text):
    """The steps by number: t, counts, alive, nodes (x, y, anchor, inert, u), segments."""
    steps = {}
    s = None
    for line in text.splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "REFUSED":
            sys.exit("the step was refused: " + line)
        if p[0] == "STEP":
            s = {"t": float(p[2]), "x": [], "anchor": [], "inert": [], "u": [], "bic": []}
            steps[int(p[1])] = s
        elif p[0] == "COUNT":
            s["count"] = dict(zip(("missing", "capped", "consumed", "merged", "passed", "crossed", "uncrossed", "lost",
                                   "tips", "walked", "stopped"),
                                  map(int, p[1:])))
        elif p[0] == "ALIVE":
            s["alive"] = [v == "T" for v in p[1:]]
        elif p[0] == "NODE":
            s["x"].append((float(p[2]), float(p[3])))
            s["anchor"].append(p[4] == "T")
            s["inert"].append(p[5] == "T")
            s["u"].append(float(p[6]))
        elif p[0] == "BIC":
            s["bic"].append([float(v) for v in p[1:5]])
    for s in steps.values():
        s["x"] = (np.array(s["x"]) - [XT, YT]) / H          # in h from the plane and the top
        b = np.array(s["bic"]).reshape(61, 51, 4)
        if np.any(b[:, :, 3] != 0):
            sys.exit("the bicubic reads a node that is not gathered")
        s["bic"] = ((b[:, :, 0] - XT) / H, (b[:, :, 1] - YT) / H, b[:, :, 2])
    return steps


def check(steps):
    """The facts of the caption, from the run: the passing at step 7, the union at step 9."""
    c = {k: (s["count"]["passed"], s["count"]["merged"]) for k, s in steps.items()}
    anc = {k: [j + 1 for j, a in enumerate(s["anchor"]) if a] for k, s in steps.items()}
    ok = c == {6: (0, 0), 7: (1, 0), 8: (1, 0), 9: (1, 1)}
    ok = ok and anc == {6: [3], 7: [2], 8: [2], 9: []}
    ok = ok and all(all(s["alive"]) and not any(s["inert"]) for s in steps.values())
    ok = ok and np.allclose(steps[9]["u"][:14], np.arange(14) / 14.0, rtol=0.0, atol=1e-14)   # one span of 14 sides
    if not ok:
        sys.exit("the run does not give what the caption states")


def panel(ax, s, title, top):
    """One step: the plane, the zero level, the nodes 1 to NLAB numbered, the sides of the span before the anchor
    (the top) and of the span after it (the flank), the anchor."""
    x0, x1, y0, y1 = -0.4, 1.9, top - 1.75, top + 0.45
    ax.fill_between([x0, 0.0], y0, y1, facecolor="none", edgecolor=GREY, hatch="////", linewidth=0.0, alpha=0.45)
    ax.plot([0.0, 0.0], [y0, y1], color=GREY, lw=1.4)
    bx, by, bv = s["bic"]
    ax.contour(bx, by, np.ma.masked_where(bx < 0.0, bv), levels=[0.0], colors=GREY, linewidths=1.0, zorder=1)
    x = s["x"]
    ka = [j for j, a in enumerate(s["anchor"]) if a]
    k = ka[0] if ka else 0
    ax.plot(x[:k + 1, 0], x[:k + 1, 1], "-", color=BLUE, lw=2.0, zorder=2)
    ax.plot(x[k:, 0], x[k:, 1], "-", color=MAGENTA, lw=2.0, zorder=2)
    ax.plot(x[:, 0], x[:, 1], "o", ms=5, color=GREY, mew=0, zorder=3)
    for j in ka:
        ax.plot(x[j, 0], x[j, 1], "D", ms=8, mfc="none", mec=AMBER, mew=1.5, zorder=4)
    for j in range(NLAB):
        ax.text(x[j, 0] + 0.03, x[j, 1] + 0.14, str(j + 1), ha="left", va="bottom", fontsize=8.5)
    ax.set_title(title, fontsize=9)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.axis("off")


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    steps = parse(run(sys.argv[1]))
    check(steps)
    fig, axs = plt.subplots(1, 4, figsize=(7.0, 2.3))
    titles = {6: "step 6", 7: "step 7: a node passes", 8: "step 8", 9: "step 9: the union"}
    for ax, k in zip(axs, (6, 7, 8, 9)):
        panel(ax, steps[k], titles[k], -steps[k]["t"] / H)
    yb = -steps[6]["t"] / H - 1.45
    axs[0].plot([0.1, 0.6], [yb, yb], color=GREY, lw=1.4)
    axs[0].text(0.35, yb + 0.08, "h/2", ha="center", va="bottom", fontsize=8.5)
    handles = [Line2D([], [], color=BLUE, lw=1.6, label="the span before the anchor (the top)"),
               Line2D([], [], color=MAGENTA, lw=1.6, label="the span after it (the flank)"),
               Line2D([], [], color=AMBER, marker="D", ms=8, mfc="none", mew=1.5, lw=0, label="anchor"),
               Line2D([], [], color=GREY, lw=1.0, label="zero level of the bicubic of φ")]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.5, 0.17))
    fig.subplots_adjust(wspace=0.05, bottom=0.17, top=0.9)
    fig.savefig(sys.argv[2], format="svg", bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) > 3:
        fig.savefig(sys.argv[3], dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
