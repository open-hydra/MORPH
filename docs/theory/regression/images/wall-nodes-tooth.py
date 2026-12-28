"""Draws wall-nodes-tooth.svg: the wall nodes on half a tooth of propellant burnt in 16 steps.

    python3 docs/theory/regression/images/wall-nodes-tooth.py <build> <out.svg> [preview.png]

<build> is a build directory of MORPH (build, as CMake made it): the script compiles wall-nodes-tooth.f90, next to
it, against its modules and libraries (libMORPHL.a, libORION.a), runs it in a temporary directory and draws what it
wrote. The program is the unit test's half tooth (test/unit/test_morph_ls_nodes.f90, subroutine tooth): phi the
burnt tooth after each stroke, its zero level, tree and gather, then Morph_LS_Nodes_Step with the passing on. The
figure draws the chain of wall nodes at steps 0, 4, 8, 12 and 16 on the zero level of phi (Morph_LS_Contour), its
anchor while there is one, the symmetry plane and the base. The script stops if the run does not give the counts the
caption states (one node passed at step 7, the union at step 9, both ends alive, no node inert). From a checkout and a
build:

    python3 docs/theory/regression/images/wall-nodes-tooth.py build docs/theory/regression/images/wall-nodes-tooth.svg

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
    "svg.hashsalt": "wall-nodes-tooth",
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
H = 1.0 / 32.0
XT, YT = -0.4921875, 0.234375          # the plane and the top, as the program
SHOWN = (0, 4, 8, 12, 16)


def run(build):
    """Compile and run wall-nodes-tooth.f90 in a temporary directory; the text it wrote."""
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "wall-nodes-tooth.f90")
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
    """The steps: it, t, counts, alive, nodes (x, y, anchor, inert, u), segments."""
    steps = []
    for line in text.splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "REFUSED":
            sys.exit("the step was refused: " + line)
        if p[0] == "STEP":
            steps.append({"it": int(p[1]), "t": float(p[2]), "x": [], "anchor": [], "inert": [], "u": [],
                          "seg": []})
        elif p[0] == "COUNT":
            steps[-1]["count"] = dict(zip(("missing", "capped", "consumed", "merged", "passed", "crossed",
                                           "uncrossed", "lost", "tips", "walked", "stopped"),
                                          map(int, p[1:])))
        elif p[0] == "ALIVE":
            steps[-1]["alive"] = [v == "T" for v in p[1:]]
        elif p[0] == "NODE":
            s = steps[-1]
            s["x"].append((float(p[2]), float(p[3])))
            s["anchor"].append(p[4] == "T")
            s["inert"].append(p[5] == "T")
            s["u"].append(float(p[6]))
        elif p[0] == "SEG":
            steps[-1]["seg"].append([float(v) for v in p[1:5]])
    for s in steps:
        for k in ("x", "seg"):
            s[k] = np.array(s[k])
    return steps


def check(steps):
    """The facts of the caption, from the run."""
    by = {s["it"]: s for s in steps}
    ok = len(steps) == 17
    ok = ok and all(all(s["alive"]) and not any(s["inert"]) for s in steps)
    ok = ok and by[6]["count"]["passed"] == 0 and by[7]["count"]["passed"] == 1
    ok = ok and by[8]["count"]["merged"] == 0 and by[9]["count"]["merged"] == 1
    ok = ok and by[16]["count"]["passed"] == 1 and by[16]["count"]["merged"] == 1
    ok = ok and all(by[i]["anchor"][2] for i in range(0, 7)) and all(by[i]["anchor"][1] for i in (7, 8))
    ok = ok and all(not any(by[i]["anchor"]) for i in range(9, 17))
    ok = ok and all(by[16]["count"][k] == 0 for k in ("missing", "capped", "consumed", "lost", "tips", "walked", "stopped"))
    if not ok:
        sys.exit("the run does not give what the caption states")


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    steps = parse(run(sys.argv[1]))
    check(steps)

    def hx(x):
        return (x - XT) / H

    def hy(y):
        return (y - YT) / H

    fig, ax = plt.subplots(figsize=(4.6, 4.9))
    base = -12.0
    # the inert bodies: the symmetry plane and the base, hatched on their inert side
    ax.fill_between([-1.0, 0.0], base, 1.3, facecolor="none", edgecolor=GREY, hatch="////", linewidth=0.0,
                    alpha=0.45)
    ax.fill_between([0.0, 11.6], base - 0.9, base, facecolor="none", edgecolor=GREY, hatch="////", linewidth=0.0,
                    alpha=0.45)
    ax.plot([0.0, 0.0, 11.6], [1.3, base, base], color=GREY, lw=1.4, solid_joinstyle="miter")
    # the propellant left at the last step: between its chain, the plane and the base
    last = steps[-1]["x"]
    ax.fill(np.r_[hx(last[:, 0]), 0.0], np.r_[hy(last[:, 1]), base], facecolor=ROSE, alpha=0.22, lw=0, zorder=0)
    ax.text(1.4, -9.6, "propellant", ha="center", va="center", fontsize=8.5)
    ax.text(9.8, -7.6, "gas", ha="center", va="center", fontsize=8.5)
    for s in steps:
        if s["it"] not in SHOWN:
            continue
        # the zero level of phi, between the plane and the base
        for a, b, c, d in s["seg"]:
            if min(a, c) < XT - 1e-12 or min(b, d) < YT + base * H - 1e-12:
                continue
            ax.plot([hx(a), hx(c)], [hy(b), hy(d)], color=GREY, lw=3.2, alpha=0.35, solid_capstyle="round",
                    zorder=1)
        ax.plot(hx(s["x"][:, 0]), hy(s["x"][:, 1]), "-", color=MAGENTA, lw=0.9, zorder=2)
        ax.plot(hx(s["x"][:, 0]), hy(s["x"][:, 1]), "o", color=MAGENTA, ms=3.2, mew=0, zorder=3)
        ka = [k for k, a in enumerate(s["anchor"]) if a]
        for k in ka:
            ax.plot(hx(s["x"][k, 0]), hy(s["x"][k, 1]), "D", ms=7, mfc="none", mec=AMBER, mew=1.4, zorder=4)
        ax.text(-0.35, hy(s["x"][0, 1]), "step %d" % s["it"], ha="right", va="center", fontsize=8.5)
    ax.text(5.8, base - 0.45, "base", ha="center", va="center", fontsize=8.5)
    ax.text(0.0, 1.75, "symmetry plane", ha="center", va="center", fontsize=8.5)
    # a scale bar of 2h
    ax.plot([8.8, 10.8], [-4.9, -4.9], color=GREY, lw=1.4)
    ax.text(9.8, -4.6, "2h", ha="center", va="bottom", fontsize=8.5)
    handles = [Line2D([], [], color=MAGENTA, marker="o", ms=3.2, mew=0, lw=0.9, label="wall nodes"),
               Line2D([], [], color=GREY, lw=3.2, alpha=0.35, label="zero level of φ"),
               Line2D([], [], color=AMBER, marker="D", ms=7, mfc="none", mew=1.4, lw=0, label="anchor")]
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 0.88), frameon=False, fontsize=8.5)
    ax.set_xlim(-3.6, 11.6)
    ax.set_ylim(base - 0.9, 2.1)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.savefig(sys.argv[2], format="svg", bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) > 3:
        fig.savefig(sys.argv[3], dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
