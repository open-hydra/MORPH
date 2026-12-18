"""Draws docs/user/images/nodeshift-interiors.svg: the receding face of block 1 under the line law and the smoothing.

    python3 docs/user/images/nodeshift-interiors.py build/test/driver docs/user/images/nodeshift-interiors.svg \
        [preview.png]

The first argument is the directory where `ctest -L driver` leaves the driver's runs: the figure reads the runs at one
thread of test/driver/multiblock/input-nodeshift.ini (a uniform recession, interior = line), input-nodeshift-bump-line.ini
(a bump at the centre of the face, interior = line) and input-nodeshift-bump.ini (the same bump, interior = smooth):
<dir>/<case>-omp1/INPUT/mesh.p3d, the mesh MORPH read, and OUTPUT/mesh.p3d, the mesh after the 20 steps. It also reads
the run of input-nodeshift-smooth.ini (the uniform recession, interior = smooth), only to print how far it is from the
line law's.

One panel per run: the middle k plane of block 1 (the mesh is 3-D: the plane is drawn in x and y), as read (grey) and
after the run (magenta), the receding face thick. The numbers of the caption are printed. A third argument writes a
PNG preview on white. Needs numpy and matplotlib; the same runs give the same bytes.
"""
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")
NAME = "nodeshift-interiors"
GREY, MAGENTA = "#8c8c8c", "#db2777"
matplotlib.rcParams.update({
    "svg.fonttype": "none",                      # text stays text: the page's font and colour
    "svg.hashsalt": NAME,                        # fixed ids, distinct between figures
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "font.family": "sans-serif",
    "font.sans-serif": ["Roboto", "Inter", "DejaVu Sans", "Arial", "Helvetica"],   # the site's font first
    "axes.edgecolor": GREY, "xtick.color": GREY, "ytick.color": GREY,             # read on white and on slate
    "legend.frameon": False,
})
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # Roboto is the browser's, not ours
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

RUNS = [("nodeshift", "uniform, line"), ("nodeshift-bump-line", "bump, line"), ("nodeshift-bump", "bump, smooth")]


def read_p3d(path):
    """The blocks of a PLOT3D ASCII multiblock file (3-D), each an array x[d, i, j, k] (docs/images/home-hero.py)."""
    with open(path) as f:
        tok = f.read().split()
    pos = 0
    nb = int(tok[pos])
    pos += 1
    shape = []
    for _ in range(nb):
        shape.append(tuple(int(t) for t in tok[pos:pos + 3]))
        pos += 3
    blocks = []
    for ni, nj, nk in shape:
        n = ni * nj * nk
        x = np.empty((3, ni, nj, nk))
        for d in range(3):
            # i fastest, then j, then k
            x[d] = np.array(tok[pos:pos + n], dtype=float).reshape((nk, nj, ni)).transpose(2, 1, 0)
            pos += n
        blocks.append(x)
    return blocks


def plane(ax, x, k, **kw):
    """The grid lines of node plane k of a block, in x and y."""
    _, ni, nj, _ = x.shape
    for i in range(ni):
        ax.plot(x[0, i, :, k], x[1, i, :, k], **kw)
    for j in range(nj):
        ax.plot(x[0, :, j, k], x[1, :, j, k], **kw)


def save(fig, out, png=None):
    fig.savefig(out, format="svg", bbox_inches="tight", metadata={"Date": None})
    with open(out) as f:                         # matplotlib ends many path lines with a blank: drop them
        lines = [line.rstrip() for line in f]
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    if png:
        fig.savefig(png, format="png", dpi=110, bbox_inches="tight", facecolor="white")
    print("%s: %s (%.1f kB)" % (NAME, out, os.path.getsize(out) / 1024.0))


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    root = sys.argv[1]
    mesh = {}
    for case in [r[0] for r in RUNS] + ["nodeshift-smooth"]:
        run = os.path.join(root, "%s-omp1" % case)
        mesh[case] = (read_p3d(os.path.join(run, "INPUT", "mesh.p3d"))[0],
                      read_p3d(os.path.join(run, "OUTPUT", "mesh.p3d"))[0])
    x0 = mesh["nodeshift"][0]
    k = x0.shape[3] // 2                         # the middle node plane
    for case, (b, a) in mesh.items():
        d = a - b
        print("%-20s receding face moved %.4g to %.4g m in x; centre line of plane k = %d: %s mm"
              % (case, d[0, 0].min(), d[0, 0].max(), k,
                 " ".join("%.2f" % v for v in 1.0e3 * d[0, :, x0.shape[2] // 2, k])))
    gap = np.abs(mesh["nodeshift-smooth"][1] - mesh["nodeshift"][1]).max()
    print("uniform recession: largest |smooth - line| over the nodes of block 1 after the run %.3g m" % gap)

    fig, axs = plt.subplots(1, 3, figsize=(6.6, 3.9), sharey=True)
    for ax, (case, title) in zip(axs, RUNS):
        before, after = mesh[case]
        plane(ax, before, k, color=GREY, lw=0.8)
        plane(ax, after, k, color=MAGENTA, lw=1.0)
        ax.plot(after[0, 0, :, k], after[1, 0, :, k], color=MAGENTA, lw=2.8, solid_capstyle="round")
        ax.set_title(title, fontsize=10)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_xticks([0.0, 0.1])
        ax.set_xlim(-0.012, 0.192)
    axs[0].set_ylabel("y (m)")
    axs[0].set_yticks([0.0, 0.1, 0.2, 0.3])
    handles = [plt.Line2D([], [], color=MAGENTA, lw=2.8), plt.Line2D([], [], color=MAGENTA, lw=1.0),
               plt.Line2D([], [], color=GREY, lw=0.8)]
    labels = ["the receding face after 20 steps", "block 1 after 20 steps", "block 1 as read"]
    fig.legend(handles, labels, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.04), fontsize=9,
               handlelength=2.4, columnspacing=1.6)
    fig.subplots_adjust(wspace=0.1, bottom=0.17)
    save(fig, sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)


if __name__ == "__main__":
    main()
