"""Draws start-extension.svg: the regression's start on a grain in its casing, the wall and its extensions beyond the
grid's box, phi0 on the band, the wall nodes and their anchors.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/start-extension.py build docs/theory/regression/images/start-extension.svg

An optional third argument names a directory for PNG previews. The script compiles start-extension.f90, next to it,
against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory and
plots what it wrote: the start (Morph_Regression_Init, M = 4, m_off = 6 h, h = 1/32 m) on a grain in the meridian
plane (x, r), a central bore, a slot and a conical aft face, every wall segment burning, its head end on the plane
x = 0 and its casing the line r = 1 m. Left: the extended front (the burning front, then the extensions of the two end
segments of its open chain, to their far ends), the box of the grid's nodes with its centre c and half diagonal R,
the casing and the plane. Right: the grid's blocks, phi0 on the active ones in units of h, the extended front with
arrows along the wall (the fluid on its left), the wall nodes and their anchors. The script stops if the run does not
give the numbers of the caption (49 burning segments, two extensions ending beyond the box by more than m_off + t0,
25 active blocks, 50 nodes, anchors where the wall turns by 68 and 90 degrees). Needs gfortran, numpy and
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
    "svg.hashsalt": "start-extension",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.text import Text  # noqa: E402

NAME = "start-extension"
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


def arrow(ax, p, q):
    """An arrowhead at the middle of the segment p -> q, pointing along it."""
    m = 0.5 * (np.asarray(p) + np.asarray(q))
    t = (np.asarray(q) - np.asarray(p)) / np.hypot(*(np.asarray(q) - np.asarray(p)))
    ax.annotate("", xy=m + 0.01 * t, xytext=m - 0.01 * t, arrowprops=dict(
        arrowstyle="-|>,head_length=0.55,head_width=0.3", color=MAGENTA, lw=0.0, shrinkA=0, shrinkB=0))


def main():
    build, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    preview = sys.argv[3] if len(sys.argv) > 3 else None
    d = run(build)
    nbn, nblk, h, x0, xs, ys, ext = grid(d)
    t0, m_off = d["par"][0][1], d["par"][0][2]
    bx, by = xs[-1], ys[-1]                                     # the grid's box: its first and last nodes
    cx, cy = x0[0] + 0.5 * (bx - x0[0]), x0[1] + 0.5 * (by - x0[1])
    xf, sf = d["frontE_x"], d["frontE_seg"].astype(int) - 1
    ns0, nwall = d["front0_seg"].shape[1], d["wall_x"].shape[1]
    far = [s[0] if s[0] >= nwall else s[1] for s in sf[:, ns0:].T]   # the vertices the extensions add
    xn, anc = d["nodes_x"], d["nodes_anchor"][0] > 0.5
    active = d["active"][0] > 0.5
    need(ns0 == 49 and np.all(d["wall_kind"] == 1) and sf.shape[1] == 51, "49 burning segments, two extensions")
    gap = [max(x0[0] - xf[0, v], xf[0, v] - bx, x0[1] - xf[1, v], xf[1, v] - by) for v in far]
    need(min(gap) > m_off + t0, "the far ends beyond the box by more than m_off + t0")
    need(int(active.sum()) == 25 and xn.shape[1] == 50 and int(anc.sum()) == 3, "25 active blocks, 50 nodes, 3 anchors")
    turn = []
    for k in np.nonzero(anc)[0]:
        a, b = xn[:, k] - xn[:, k - 1], xn[:, k + 1] - xn[:, k]
        turn.append(round(np.degrees(np.arctan2(abs(a[0] * b[1] - a[1] * b[0]), a @ b))))
    need(sorted(turn) == [68, 90, 90], "anchors where the wall turns by 68, 90 and 90 degrees")
    vmax = 12.0                  # the colour scale, in units of h
    w = nbn * h
    xe, ye = ext[0] + w * np.arange(nblk[0] + 1), ext[2] + w * np.arange(nblk[1] + 1)
    blocks = [[(x, ye[0]), (x, ye[-1])] for x in xe] + [[(xe[0], y), (xe[-1], y)] for y in ye]

    fig = plt.figure(figsize=(6.75, 2.85))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.32], wspace=0.17, left=0.06, right=0.9, top=0.97, bottom=0.34)
    axa, axb = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    for ax in (axa, axb):
        ax.set_anchor("S")
        ax.add_collection(LineCollection(blocks, colors=GREY, linewidths=0.4 if ax is axb else 0.25, alpha=0.7))
        ax.plot([-3.2, 3.4], [1.0, 1.0], color=TEAL, lw=0.9, ls="-.")
        ax.plot([0.0, 0.0], [-0.2, 3.8], color=TEAL, lw=0.9, ls="-.")
        ax.add_collection(LineCollection([xf[:, s].T for s in sf[:, :ns0].T], colors=MAGENTA, linewidths=1.3))
        for s in sf[:, ns0:].T:
            ax.plot(xf[0, s], xf[1, s], color=MAGENTA, lw=1.1, ls=(0, (4, 2)))
        ax.set_aspect("equal")

    # left: the box, its centre c and half diagonal R, the extensions to their far ends
    axa.plot([x0[0], bx, bx, x0[0], x0[0]], [x0[1], x0[1], by, by, x0[1]], color=GREY, lw=1.0)
    axa.plot([cx, bx], [cy, by], color=GREY, lw=1.0, ls=":")
    axa.plot([cx], [cy], "+", color=GREY, ms=6, mew=1.2)
    axa.annotate("c", (cx, cy), xytext=(-2, -11), textcoords="offset points", fontsize=9)
    axa.annotate("R", (0.5 * (cx + bx), 0.5 * (cy + by)), xytext=(-9, 2), textcoords="offset points", fontsize=9)
    axa.plot(xf[0, far], xf[1, far], "o", ms=4.5, mfc=ROSE, mec=MAGENTA, mew=0.8, ls="none")
    for v in far:
        right = xf[0, v] > cx
        axa.annotate("far end", xf[:, v], xytext=(-6, -2) if right else (0, 6), textcoords="offset points",
                     ha="right" if right else "left", va="top" if right else "bottom", fontsize=9)
    axa.set_xlim(-3.0, 3.2)
    axa.set_ylim(-0.15, 3.65)
    axa.set_xticks([-2, 0, 2])
    axa.set_yticks([0, 1, 2, 3])
    axa.set_xlabel("x (m)")
    axa.set_ylabel("r (m)")

    # right: phi0 on the active blocks, the wall's direction, the wall nodes, the anchors
    im = axb.imshow(np.ma.masked_invalid(d["phi0"].T / h), origin="lower", extent=ext, cmap="RdBu_r",
                    vmin=-vmax, vmax=vmax, interpolation="nearest", rasterized=True)
    wx, ws = d["wall_x"], d["wall_seg"].astype(int) - 1
    for k in (5, 20, 45):
        arrow(axb, wx[:, ws[0, k]], wx[:, ws[1, k]])
    axb.plot(xn[0], xn[1], "o", ms=2.6, mfc=ROSE, mec=MAGENTA, mew=0.45, ls="none")
    axb.plot(xn[0, anc], xn[1, anc], "D", ms=4.6, mfc=AMBER, mec=MAGENTA, mew=0.7, ls="none")
    axb.text(0.45, 0.1, "bore", ha="center", va="center", fontsize=9)
    axb.text(1.47, 0.845, "propellant", ha="center", va="center", fontsize=8)
    axb.set_xlim(ext[0], ext[1])
    axb.set_ylim(ext[2], ext[3])
    axb.set_xticks([0, 1, 2])
    axb.set_yticks([0, 0.5, 1])
    axb.set_xlabel("x (m)")
    cb = fig.colorbar(im, cax=axb.inset_axes([1.03, 0.0, 0.035, 1.0]), extend="both",
                      ticks=np.arange(-vmax, vmax + 1, 4))
    cb.set_label("φ0 / h")
    cb.outline.set_edgecolor(GREY)
    handles = [Line2D([], [], color=MAGENTA, lw=1.3, label="wall, every segment burning"),
               Line2D([], [], color=MAGENTA, lw=1.1, ls=(0, (4, 2)), label="extension"),
               Line2D([], [], color=TEAL, lw=0.9, ls="-.", label="casing r = 1, plane x = 0"),
               Line2D([], [], marker="o", ms=3.5, mfc=ROSE, mec=MAGENTA, mew=0.45, ls="none", label="wall node"),
               Line2D([], [], marker="D", ms=4.6, mfc=AMBER, mec=MAGENTA, mew=0.7, ls="none", label="anchor")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.0),
               fontsize=9, handlelength=2.2, columnspacing=1.2)
    save(fig, out, preview)


if __name__ == "__main__":
    main()
