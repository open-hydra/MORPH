"""Draws velocity-extension.svg: the speed of MORPH's level set in the band, on the front and at the nodes of the
active blocks, for a front of two materials.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/velocity-extension.py build docs/theory/regression/images/velocity-extension.svg

An optional third argument names a PNG preview to write as well. The script compiles velocity-extension.f90, next to
it, against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory
and plots what it wrote. Left: the speed along the front against the arc from vertex 1, each segment's value and its
speed from t = 0 to t = 1 (Morph_LS_Velocity_At), the break vertices. Right: -V at each node of the active blocks
(Morph_LS_Velocity_Extend), the front and its break vertices, the blocks (dotted: inactive). The program's docstring
gives the front, its values and the grid. The script stops if the run does not give the numbers of the caption (24
active blocks, 1536 nodes). Needs gfortran, numpy and matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "velocity-extension",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402

NAME = "velocity-extension"
HERE = os.path.dirname(os.path.abspath(__file__))
GREY = "#8c8c8c"
MAGENTA = "#db2777"
ROSE = "#f472b6"
BLUE = "#3b82f6"
# viridis without its darkest eighth, which the dark scheme's background swallows
SPEED = matplotlib.colors.ListedColormap(matplotlib.colormaps["viridis"](np.linspace(0.18, 1.0, 256)), name="speed")


def run(build, tmp):
    """Compiles the program against the build and runs it in tmp."""
    b = os.path.abspath(build)
    exe = os.path.join(tmp, NAME)
    subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(b, "modules"),
                    os.path.join(HERE, NAME + ".f90"), os.path.join(b, "src", "lib", "libMORPHL.a"),
                    os.path.join(b, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                   check=True, cwd=tmp)
    subprocess.run([exe], check=True, cwd=tmp)


def read(tmp):
    with open(os.path.join(tmp, "front.txt")) as f:
        nv, ns = (int(v) for v in f.readline().split())
        xv = np.zeros((nv, 2))
        brk = np.zeros(nv, dtype=bool)
        for k in range(nv):
            a, b, c = f.readline().split()
            xv[k] = float(a), float(b)
            brk[k] = c == "T"
        seg = np.zeros((ns, 2), dtype=int)
        sv = np.zeros((ns, 5))                                    # length, value, slope, u(0), u(1)
        for k in range(ns):
            w = f.readline().split()
            seg[k] = int(w[0]) - 1, int(w[1]) - 1
            sv[k] = [float(v) for v in w[2:]]
    with open(os.path.join(tmp, "active.txt")) as f:
        w = f.readline().split()
        nbn, nbx, nby, x0, y0, h = int(w[0]), int(w[1]), int(w[2]), float(w[3]), float(w[4]), float(w[5])
        active = np.array([f.readline().strip() == "T" for _ in range(nbx * nby)])
    v = np.full((nbn * nbx, nbn * nby), np.nan)
    with open(os.path.join(tmp, "vls.txt")) as f:
        for line in f:
            i, j, val = line.split()
            v[int(i) - 1, int(j) - 1] = float(val)
    summary = {}
    with open(os.path.join(tmp, "summary.txt")) as f:
        for line in f:
            key, val = line.split()
            summary[key] = float(val)
    return dict(xv=xv, brk=brk, seg=seg, sv=sv, nbn=nbn, nb=(nbx, nby), x0=(x0, y0), h=h, active=active, v=v,
                summary=summary)


def draw(d):
    xv, brk, seg, sv = d["xv"], d["brk"], d["seg"], d["sv"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.9, 2.9), gridspec_kw={"width_ratios": [1.0, 1.25]},
                                   constrained_layout=True)
    # left: along the front, from vertex 1
    arc = np.concatenate([[0.0], np.cumsum(sv[:, 0])])
    for k in range(len(seg)):
        ax1.plot([arc[k], arc[k + 1]], [sv[k, 1], sv[k, 1]], color=BLUE, lw=2.2, solid_capstyle="butt")
        ax1.plot([arc[k], arc[k + 1]], [sv[k, 3], sv[k, 4]], color=MAGENTA, lw=1.2)
    for k in range(len(seg)):
        if brk[seg[k, 0]]:
            ax1.axvline(arc[k], color=GREY, lw=0.8, ls="dashed")
    ax1.axvline(arc[-1], color=GREY, lw=0.8, ls="dashed")
    ax1.set_xlim(0.0, arc[-1])
    ax1.set_xlabel("arc along the front from vertex 1")
    ax1.set_ylabel("speed")
    ax1.legend(handles=[Line2D([], [], color=BLUE, lw=2.2, label="value of a segment"),
                        Line2D([], [], color=MAGENTA, lw=1.2, label="speed along it"),
                        Line2D([], [], color=GREY, lw=0.8, ls="dashed", label="break vertex")],
               loc="lower right", fontsize=8, frameon=False)
    nb = int(np.argmax(brk[seg[:, 0]][1:])) + 1                 # the first segment after the second break
    ax1.text(0.5 * arc[nb], sv[0, 3] + 0.07, "base", ha="center", va="bottom", fontsize=9)
    ax1.text(0.5 * (arc[nb] + arc[-1]), sv[nb, 3] - 0.15, "dome", ha="center", va="bottom", fontsize=9)
    # right: -V at the nodes of the active blocks
    nbn, (nbx, nby), (x0, y0), h = d["nbn"], d["nb"], d["x0"], d["h"]
    xs = x0 + h * np.arange(nbn * nbx)
    ys = y0 + h * np.arange(nbn * nby)
    im = ax2.pcolormesh(xs, ys, -d["v"].T, shading="nearest", cmap=SPEED, rasterized=True)
    for b, act in enumerate(d["active"]):
        ib, jb = b % nbx, b // nbx
        xa, ya = x0 + (ib * nbn - 0.5) * h, y0 + (jb * nbn - 0.5) * h
        ax2.add_patch(matplotlib.patches.Rectangle((xa, ya), nbn * h, nbn * h, fill=False, edgecolor=GREY,
                                                   lw=0.6, ls="solid" if act else "dotted"))
    loop = np.concatenate([xv[seg[:, 0]], xv[seg[-1:, 1]]])
    ax2.plot(loop[:, 0], loop[:, 1], color=MAGENTA, lw=1.0)
    ax2.plot(xv[brk, 0], xv[brk, 1], "o", color=MAGENTA, ms=4.5)
    ax2.set_aspect("equal")
    ax2.set_xlim(xs[0] - 0.5 * h, xs[-1] + 0.5 * h)
    ax2.set_ylim(ys[0] - 0.5 * h, ys[-1] + 0.5 * h)
    ax2.set_axis_off()
    cb = fig.colorbar(im, ax=ax2, fraction=0.05, pad=0.02, shrink=0.9)
    cb.set_label("−V at the node")
    cb.outline.set_edgecolor(GREY)
    return fig


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    build, out = sys.argv[1], sys.argv[2]
    with tempfile.TemporaryDirectory(prefix=NAME + "-") as tmp:
        run(build, tmp)
        d = read(tmp)
    for key, val in d["summary"].items():
        print(key, val)
    got = (int(d["summary"]["active_blocks"]), int(d["summary"]["nodes"]))
    if got != (24, 1536):
        sys.exit(f"{NAME}: the run gives {got[0]} active blocks and {got[1]} nodes, not the caption's 24 and 1536")
    fig = draw(d)
    fig.savefig(out, format="svg", dpi=150, bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) == 4:
        fig.savefig(sys.argv[3], format="png", dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
