"""Draws index-fields.svg: the fields of the surface regression at its start, on a grain in its casing.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/index-fields.py build docs/theory/regression/images/index-fields.svg

An optional third argument names a directory for PNG previews. The script compiles index-fields.f90, next to it,
against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory and
plots what it wrote: the start of the regression (Morph_Regression_Init, M = 4, m_off = 6 h, h = 1/32 m) on a grain
in the meridian plane (x, r) of a motor, a central bore, a slot and a conical aft face, every wall segment burning, its
head end on the plane x = 0 and its casing the line r = 1 m. Four panels on the 11 x 5 blocks of 8 x 8 nodes, in units
of h and on the active blocks only, each with its zero level: phi (phi0 at the start), phiP0, phiI and
psi = Morph_LS_Psi(phi, phiP0, phiI); on the first, the wall nodes and their anchors. The script stops if the run does
not give the numbers of the caption (25 active blocks, one chain of 50 nodes, 3 anchors). Needs gfortran, numpy and
matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "index-fields",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.text import Text  # noqa: E402

NAME = "index-fields"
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
    active = d["active"][0] > 0.5
    xn, anc = d["nodes_x"], d["nodes_anchor"][0] > 0.5
    need(int(active.sum()) == 25, "25 active blocks")
    need(xn.shape[1] == 50 and int(anc.sum()) == 3 and d["nodes_first"].shape[1] == 2, "one chain, 50 nodes, 3 anchors")
    vmax = 12.0                  # the colour scale, in units of h
    w = nbn * h
    xe, ye = ext[0] + w * np.arange(nblk[0] + 1), ext[2] + w * np.arange(nblk[1] + 1)
    blocks = [[(x, ye[0]), (x, ye[-1])] for x in xe] + [[(xe[0], y), (xe[-1], y)] for y in ye]

    fig = plt.figure(figsize=(6.75, 3.85))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.035], wspace=0.12, hspace=0.32,
                          left=0.07, right=0.92, top=0.93, bottom=0.23)
    panels = [("phi", "φ at the start (φ0)"), ("phiP0", "φP0, from the whole wall"),
              ("phiI", "φI, the casing and the plane"), ("psi", "ψ = min(max(φP0, φ), φI)")]
    for k, (key, title) in enumerate(panels):
        ax = fig.add_subplot(gs[k // 2, k % 2])
        a = np.ma.masked_invalid(d[key].T / h)
        ax.add_collection(LineCollection(blocks, colors=GREY, linewidths=0.45, alpha=0.7))
        im = ax.imshow(a, origin="lower", extent=ext, cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                       interpolation="nearest", rasterized=True)
        ax.contour(xs, ys, a, levels=[0.0], colors=MAGENTA, linewidths=1.1)
        if key == "phi":
            ax.plot(xn[0], xn[1], "o", ms=2.8, mfc=ROSE, mec=MAGENTA, mew=0.5, ls="none")
            ax.plot(xn[0, anc], xn[1, anc], "D", ms=5.0, mfc=AMBER, mec=MAGENTA, mew=0.7, ls="none")
        ax.set_xlim(ext[0], ext[1])
        ax.set_ylim(ext[2], ext[3])
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=10, pad=4)
        ax.set_xticks([0, 0.5, 1, 1.5, 2])
        ax.set_yticks([0, 0.5, 1])
        if k // 2 == 1:
            ax.set_xlabel("x (m)")
        else:
            ax.set_xticklabels([])
        if k % 2 == 0:
            ax.set_ylabel("r (m)")
        else:
            ax.set_yticklabels([])
    cb = fig.colorbar(im, cax=fig.add_subplot(gs[:, 2]), extend="both", ticks=np.arange(-vmax, vmax + 1, 4))
    cb.set_label("value / h")
    cb.outline.set_edgecolor(GREY)
    handles = [Line2D([], [], color=MAGENTA, lw=1.1, label="zero level"),
               Line2D([], [], marker="o", ms=4, mfc=ROSE, mec=MAGENTA, mew=0.5, ls="none", label="wall node"),
               Line2D([], [], marker="D", ms=5, mfc=AMBER, mec=MAGENTA, mew=0.7, ls="none", label="anchor"),
               Patch(fc="none", ec=GREY, lw=0.8, label="block of 8 × 8 nodes")]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.0),
               handlelength=1.6, columnspacing=1.4)
    save(fig, out, preview)


if __name__ == "__main__":
    main()
