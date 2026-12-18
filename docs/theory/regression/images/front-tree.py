"""Draws front-tree.svg: the zero level of phi on the band as oriented segments, the boxes of their tree and the
signed distance from them, at the start of the regression on a grain in its casing.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/front-tree.py build docs/theory/regression/images/front-tree.svg

An optional third argument names a directory for PNG previews. The script compiles front-tree.f90, next to it, against
the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory and plots what
it wrote: the start (Morph_Regression_Init, M = 4, h = 1/32 m) on a grain in its casing, then, chained as the band's
update chains them, the zero level of phi on the active blocks (Morph_LS_Contour), the tree of its segments
(Morph_AABB_Build) and the signed distance from it at every node of the grid (Morph_AABB_Nearest,
Morph_LS_Signed_Value). Left: the active blocks, the zero level, the boxes at depths 1 and 3 and the leaves. Right,
round the slot's end: the signed distance in units of h with its levels every h, the segments as arrows (the fluid on
their left) and the leaves. The script stops if the run does not give the numbers of the caption (126 segments, 63
boxes in 6 levels, 32 leaves of 3 or 4 segments). Needs gfortran, numpy and matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "front-tree",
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

NAME = "front-tree"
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


ZOOM = (0.78, 1.22, 0.47, 0.83)  # the region round the slot's end: x from, to, r from, to


def main():
    build, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    preview = sys.argv[3] if len(sys.argv) > 3 else None
    d = run(build)
    nbn, nblk, h, x0, xs, ys, ext = grid(d)
    zx, zs = d["zero_x"], d["zero_seg"].astype(int) - 1
    lo, hi, child, cnt = d["tree_lo"], d["tree_hi"], d["tree_child"].astype(int), d["tree_cnt"][0].astype(int)
    depth = np.zeros(child.shape[1], int)
    for b in range(child.shape[1]):
        for c in child[:, b]:
            if c > 0:
                depth[c - 1] = depth[b] + 1
    leaf = child[0] == 0
    need(zs.shape[1] == 126 and child.shape[1] == 63 and depth.max() == 5, "126 segments, 63 boxes in 6 levels")
    need(int(leaf.sum()) == 32 and set(cnt[leaf]) <= {3, 4}, "32 leaves of 3 or 4 segments")
    sd = d["sd"].T / h
    active = d["active"][0] > 0.5
    w = nbn * h

    def boxes(ax, sel, **kw):
        for b in np.nonzero(sel)[0]:
            ax.add_patch(Rectangle(lo[:, b], hi[0, b] - lo[0, b], hi[1, b] - lo[1, b], fill=False, **kw))

    fig = plt.figure(figsize=(6.1, 2.45))
    axa = fig.add_axes([0.0, 0.2, 0.58, 0.8])
    axb = fig.add_axes([0.645, 0.2, 0.27, 0.8])
    # left: the zero level on the band, the boxes of its tree
    for b in np.nonzero(active)[0]:
        axa.add_patch(Rectangle((ext[0] + (b % nblk[0]) * w, ext[2] + (b // nblk[0]) * w), w, w, fc=GREY, alpha=0.12,
                                ec=GREY, lw=0.4))
    axa.add_collection(LineCollection([zx[:, s].T for s in zs.T], colors=MAGENTA, linewidths=1.3))
    boxes(axa, depth == 1, ec=GREY, lw=1.4)
    boxes(axa, depth == 3, ec=GREY, lw=0.8, ls=(0, (3, 2)))
    boxes(axa, leaf, ec=TEAL, lw=0.7)
    axa.add_patch(Rectangle((ZOOM[0], ZOOM[2]), ZOOM[1] - ZOOM[0], ZOOM[3] - ZOOM[2], fill=False, ec=AMBER, lw=1.3))
    axa.set_xlim(ext[0], ext[1])
    axa.set_ylim(ext[2], ext[3])
    axa.set_aspect("equal")
    axa.set_xticks([0, 0.5, 1, 1.5, 2])
    axa.set_yticks([0, 0.5, 1])
    axa.set_xlabel("x (m)")
    axa.set_ylabel("r (m)")
    # right, round the slot's end: the signed distance, its levels, the oriented segments, the leaves
    im = axb.imshow(sd, origin="lower", extent=ext, cmap="RdBu_r", vmin=-4, vmax=4, interpolation="nearest",
                    rasterized=True)
    axb.contour(xs, ys, sd, levels=[-3, -2, -1, 1, 2, 3], colors=GREY, linewidths=0.6, linestyles="solid")
    boxes(axb, leaf, ec=TEAL, lw=1.0)
    for s in zs.T:
        a, b = zx[:, s[0]], zx[:, s[1]]
        m = 0.5 * (a + b)
        if ZOOM[0] <= m[0] <= ZOOM[1] and ZOOM[2] <= m[1] <= ZOOM[3]:
            axb.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.2",
                                                             color=MAGENTA, lw=1.2, shrinkA=0, shrinkB=0))
    axb.set_xlim(ZOOM[0], ZOOM[1])
    axb.set_ylim(ZOOM[2], ZOOM[3])
    axb.set_aspect("equal")
    axb.set_xticks([0.8, 1.0, 1.2])
    axb.set_yticks([0.5, 0.6, 0.7, 0.8])
    axb.set_xlabel("x (m)")
    for sp in axb.spines.values():
        sp.set_edgecolor(AMBER)
        sp.set_linewidth(1.3)
    cb = fig.colorbar(im, cax=axb.inset_axes([1.05, 0.0, 0.06, 1.0]), extend="both", ticks=[-4, -2, 0, 2, 4])
    cb.set_label("signed distance / h")
    cb.outline.set_edgecolor(GREY)
    handles = [Line2D([], [], color=MAGENTA, lw=1.3, label="zero level of φ, as segments"),
               Line2D([], [], color=GREY, lw=1.4, label="boxes at depth 1"),
               Line2D([], [], color=GREY, lw=0.8, ls=(0, (3, 2)), label="boxes at depth 3"),
               Line2D([], [], color=TEAL, lw=0.8, label="leaves, up to 4 segments"),
               Line2D([], [], color=GREY, lw=0.6, label="signed distance ±1, 2, 3 h"),
               Patch(fc=GREY, alpha=0.12, ec=GREY, lw=0.4, label="active block")]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.06), fontsize=9,
               handlelength=1.8, columnspacing=1.2)
    save(fig, out, preview)


if __name__ == "__main__":
    main()
