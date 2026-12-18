"""Draws docs/theory/images/line-law-cell-ratios.svg: how much each cell of a receding block's grid lines shrank, under
the line law and under the smoothed interior.

    python3 docs/theory/images/line-law-cell-ratios.py build/test/driver docs/theory/images/line-law-cell-ratios.svg \
        [preview.png]

The first argument is the directory where `ctest -L driver` leaves the driver's runs: the figure reads the runs at one
thread of test/driver/multiblock/input-nodeshift-bump-line.ini (interior = line) and input-nodeshift-bump.ini
(interior = smooth), the same receding face, faster at its centre: <dir>/<case>-omp1/INPUT/mesh.p3d, the mesh MORPH
read, and OUTPUT/mesh.p3d, the mesh after the 20 steps.

For the seven grid lines along i of the middle k plane of block 1 (j = 0 to 6), the length of each of their four
cells after the run over its length as read, the length being the distance between the two nodes. One panel per
interior. The numbers of the caption are printed. A third argument writes a PNG preview on white. Needs numpy and
matplotlib; the same runs give the same bytes.
"""
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")
NAME = "line-law-cell-ratios"
GREY, MAGENTA, ROSE, BLUE, AMBER = "#8c8c8c", "#db2777", "#f472b6", "#3b82f6", "#f59e0b"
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

RUNS = [("nodeshift-bump-line", "interior = line"), ("nodeshift-bump", "interior = smooth")]
#: the lines j of the middle plane, in pairs the bump treats alike, their colour and line width (the edges first and
#: wider, so that the lines next to them, which shrink almost as much, show on top)
GROUPS = [((0, 6), BLUE, 3.2), ((1, 5), AMBER, 1.4), ((2, 4), ROSE, 1.5), ((3,), MAGENTA, 1.5)]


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
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.1), sharey=True)
    for ax, (case, title) in zip(axs, RUNS):
        run = os.path.join(sys.argv[1], "%s-omp1" % case)
        before = read_p3d(os.path.join(run, "INPUT", "mesh.p3d"))[0]
        after = read_p3d(os.path.join(run, "OUTPUT", "mesh.p3d"))[0]
        k = before.shape[3] // 2                 # the middle node plane
        face = 1.0e3 * (after - before)[0, 0, :, k]                 # mm, how far the face moved, per line
        # the cells along i, numbered from the receding face (i = 0) to the pinned face (i = 4)
        ratio = (np.sqrt((np.diff(after, axis=1) ** 2).sum(axis=0))
                 / np.sqrt((np.diff(before, axis=1) ** 2).sum(axis=0)))[:, :, k]
        cells = np.arange(1, ratio.shape[0] + 1)
        print("%s, plane k = %d: length after / as read of cells 1..%d, and how far each line's face node moved"
              % (case, k, ratio.shape[0]))
        for j in range(ratio.shape[1]):
            print("    j = %d: %s   spread %.2g   face %.2f mm" % (j, " ".join("%.5f" % r for r in ratio[:, j]),
                                                                  np.ptp(ratio[:, j]), face[j]))
        for lines, colour, lw in GROUPS:
            for n, j in enumerate(lines):
                ax.plot(cells, ratio[:, j], "-o", color=colour, lw=lw, ms=4 if lw < 2 else 6.5,
                        label=("line j = %s, the face %.1f mm" % (" and ".join(str(i) for i in lines), face[j]))
                        if n == 0 else None)
        ax.set_title(title, fontsize=10)
        ax.set_xticks(cells)
        ax.set_xlim(0.7, ratio.shape[0] + 0.3)
        ax.set_xlabel("cell, from the receding face")
        ax.set_ylim(0.0, 0.85)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("cell length, after 20 steps / as read")
    handles, labels = axs[0].get_legend_handles_labels()
    order = [3, 2, 1, 0]                         # the centre line first
    fig.legend([handles[n] for n in order], [labels[n] for n in order], loc="lower center", ncol=2,
               bbox_to_anchor=(0.5, -0.1), fontsize=9, columnspacing=2.0)
    fig.subplots_adjust(wspace=0.08, bottom=0.25)
    save(fig, sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)


if __name__ == "__main__":
    main()
