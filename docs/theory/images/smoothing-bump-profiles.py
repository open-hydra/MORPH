"""Draws docs/theory/images/smoothing-bump-profiles.svg: how far each node plane of a receding block moved, under the
line law and under the smoothed interior.

    python3 docs/theory/images/smoothing-bump-profiles.py build/test/driver \
        docs/theory/images/smoothing-bump-profiles.svg [preview.png]

The first argument is the directory where `ctest -L driver` leaves the driver's runs: the figure reads the runs at one
thread of test/driver/multiblock/input-nodeshift-bump-line.ini (interior = line) and input-nodeshift-bump.ini
(interior = smooth), the same receding face, faster at its centre: <dir>/<case>-omp1/INPUT/mesh.p3d, the mesh MORPH
read, and OUTPUT/mesh.p3d, the mesh after the 20 steps.

On the middle k plane of block 1, for each node plane i = 0 (the receding face) to 4 (the pinned face), the x
displacement of its nodes over the run (the face moves along x only, and so do the nodes behind it), against the
nodes' y as read. One panel per interior. The numbers of the caption are printed. A third argument writes a PNG
preview on white. Needs numpy and matplotlib; the same runs give the same bytes.
"""
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")
NAME = "smoothing-bump-profiles"
GREY, MAGENTA, ROSE, BLUE, AMBER, TEAL = "#8c8c8c", "#db2777", "#f472b6", "#3b82f6", "#f59e0b", "#14b8a6"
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
PLANE_COLOURS = [MAGENTA, ROSE, AMBER, TEAL, BLUE]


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
        d = after - before
        _, ni, nj, nk = before.shape
        k = nk // 2                              # the middle node plane
        print("%-20s largest |y|, |z| displacement %.3g m; plane k = %d, x displacement (mm), j = 0..%d:"
              % (case, np.abs(d[1:]).max(), k, nj - 1))
        for i in range(ni):
            label = "i = %d" % i
            if i == 0:
                label += " (receding face)"
            elif i == ni - 1:
                label += " (pinned face)"
            ax.plot(before[1, i, :, k], 1.0e3 * d[0, i, :, k], "-o", color=PLANE_COLOURS[i], lw=1.5, ms=4,
                    label=label)
            print("    i = %d: %s" % (i, " ".join("%6.2f" % v for v in 1.0e3 * d[0, i, :, k])))
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("y as read (m)")
        ax.set_xticks([0.0, 0.1, 0.2, 0.3])
        ax.set_ylim(-4.0, 96.0)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("x displacement (mm)")
    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.07), fontsize=9,
               handlelength=1.8, columnspacing=1.2)
    fig.subplots_adjust(wspace=0.08, bottom=0.2)
    save(fig, sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)


if __name__ == "__main__":
    main()
