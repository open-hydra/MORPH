"""Draws wall-nodes-tooth-checks.svg: what the unit test bounds on its half tooth, at each of the 16 steps.

    python3 docs/vv/regression/images/wall-nodes-tooth-checks.py <build> <out.svg> [preview.png]

<build> is a build directory of MORPH (build, as CMake made it): the script compiles wall-nodes-tooth-checks.f90,
next to it, against its modules and libraries (libMORPHL.a, libORION.a), runs it in a temporary directory and draws
what it wrote: the half tooth of test/unit/test_morph_ls_nodes.f90 (subroutine tooth), 16 steps of
Morph_LS_Nodes_Step with the passing on. From the places of the run it measures what the test bounds from the union
on, as the test measures it: the longer of the two sides beside the plane (nodes 1 to 2 and 2 to 3) over the shorter,
and the largest distance of a node from the burnt tooth, |max(y - YT, 0.8 (x - XT - WT) + 0.6 (y - YT)) + t|, in h.
The script stops unless the run passes the test's checks of the tooth (one node passed by step 8, the union at step 9,
the ends alive, no node inert, the nodes in order from the union on) and gives the maxima of the caption. From a
checkout and a build:

    python3 docs/vv/regression/images/wall-nodes-tooth-checks.py build docs/vv/regression/images/wall-nodes-tooth-checks.svg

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
    "svg.hashsalt": "wall-nodes-tooth-checks",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

MAGENTA = "#db2777"
GREY = "#8c8c8c"
H = 1.0 / 32.0
XT, YT, WT = -0.4921875, 0.234375, 97.0 / 2048.0      # the plane, the top and its width, as the program
UNION = 9


def run(build):
    """Compile and run wall-nodes-tooth-checks.f90 in a temporary directory; the text it wrote."""
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "wall-nodes-tooth-checks.f90")
    build = os.path.abspath(build)
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, "tooth")
        subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(build, "modules"), src,
                        os.path.join(build, "src", "lib", "libMORPHL.a"),
                        os.path.join(build, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                       check=True, capture_output=True, cwd=tmp)
        subprocess.run([exe], check=True, capture_output=True, cwd=tmp, env=dict(os.environ, OMP_NUM_THREADS="1"))
        with open(os.path.join(tmp, "tooth.txt")) as f:
            return f.read()


def parse(text):
    steps = []
    for line in text.splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "REFUSED":
            sys.exit("the step was refused: " + line)
        if p[0] == "STEP":
            steps.append({"it": int(p[1]), "t": float(p[2]), "x": [], "anchor": [], "inert": []})
        elif p[0] == "COUNT":
            steps[-1]["count"] = dict(zip(("missing", "capped", "consumed", "merged", "passed", "crossed",
                                           "uncrossed", "lost", "tips", "walked", "stopped"),
                                          map(int, p[1:])))
        elif p[0] == "ALIVE":
            steps[-1]["alive"] = [v == "T" for v in p[1:]]
        elif p[0] == "NODE":
            steps[-1]["x"].append((float(p[2]), float(p[3])))
            steps[-1]["anchor"].append(p[4] == "T")
            steps[-1]["inert"].append(p[5] == "T")
    for s in steps:
        s["x"] = np.array(s["x"])
    return steps


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    steps = parse(run(sys.argv[1]))[1:]                   # the 16 steps
    it = np.array([s["it"] for s in steps])
    ratio, far, farthest = [], [], []
    for s in steps:
        x = s["x"]
        s1, s2 = np.hypot(*(x[1] - x[0])), np.hypot(*(x[2] - x[1]))
        ratio.append(max(s1 / s2, s2 / s1))
        phi = np.maximum(x[:, 1] - YT, 0.8 * (x[:, 0] - XT - WT) + 0.6 * (x[:, 1] - YT)) + s["t"]
        far.append(np.abs(phi).max() / H)
        farthest.append(np.argmax(np.abs(phi)))
    ratio, far, farthest = np.array(ratio), np.array(far), np.array(farthest)
    after = it >= UNION
    by = {s["it"]: s for s in steps}
    ok = len(steps) == 16 and all(all(s["alive"]) and not any(s["inert"]) for s in steps)
    ok = ok and by[8]["count"]["passed"] == 1 and by[8]["count"]["merged"] == 0
    ok = ok and by[16]["count"]["passed"] == 1 and by[16]["count"]["merged"] == 1 and by[UNION]["count"]["merged"] == 1
    ok = ok and all(np.all(by[k]["x"][1:, 1] < by[k]["x"][:-1, 1]) and not any(by[k]["anchor"]) for k in it[after])
    ok = ok and round(ratio[after].max(), 4) == 1.0051 and round(far[after].max(), 4) == 0.2063
    ok = ok and ratio[after].max() <= 1.1 and far[after].max() <= 0.21
    ok = ok and np.all(farthest[after] == 0)                 # the end on the plane
    if not ok:
        sys.exit("the run does not give what the caption states")

    fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.6))
    for ax, v, bound, lab in ((axs[0], ratio, 1.1, "longer side beside the plane\nover the shorter"),
                              (axs[1], far, 0.21, "largest distance of a node\nfrom the burnt tooth, in h")):
        ax.axvspan(0.5, UNION - 0.5, color=GREY, alpha=0.12, lw=0)
        ax.plot(it, v, "o-", color=MAGENTA, ms=4, lw=1.2, mew=0)
        ax.plot([UNION - 0.5, 16.5], [bound, bound], "--", color=GREY, lw=1.1)
        ax.set_xlim(0.5, 16.5)
        ax.set_xticks([1, 4, 7, 9, 12, 16])
        ax.set_xlabel("step")
        ax.set_ylabel(lab, fontsize=9)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axs[0].set_ylim(0.9, 4.0)
    axs[0].text(UNION + 0.2, 1.1 + 0.08, "bound 1.1", ha="left", va="bottom", fontsize=8.5)
    axs[0].text(4.7, 3.55, "before the union", ha="center", va="center", fontsize=8.5)
    axs[1].set_ylim(0.0, 0.25)
    axs[1].text(UNION + 0.2, 0.21 + 0.006, "bound 0.21", ha="left", va="bottom", fontsize=8.5)
    axs[1].text(4.7, 0.235, "before the union", ha="center", va="center", fontsize=8.5)
    fig.tight_layout(w_pad=2.0)
    fig.savefig(sys.argv[2], format="svg", bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) > 3:
        fig.savefig(sys.argv[3], dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
