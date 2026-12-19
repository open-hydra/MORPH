"""Draws docs/user/images/motion-laws-displacement.svg: what each motion law of the driver did to the test mesh.

    python3 docs/user/images/motion-laws-displacement.py build/test/driver \
        docs/user/images/motion-laws-displacement.svg [preview.png]

The first argument is the directory where `ctest -L driver` leaves the driver's runs: the figure reads the runs at one
thread of test/driver/multiblock/input-static.ini, input-translation.ini, input-prescribed.ini and
input-nodeshift.ini (<dir>/<case>-omp1: INPUT/mesh.p3d, the mesh MORPH read; OUTPUT/mesh.p3d, the mesh at the end;
OUTPUT/gcl.dat, one row per step).

One panel per law: the middle k plane of the three blocks after the run (the mesh is 3-D: the plane is drawn in x and
y), each node coloured by the distance it moved from the mesh as read (in 3-D, log scale; an open circle: it did not
move at all), over the outline of the blocks as read (dashed). The numbers of the caption are printed.
A third argument writes a PNG preview on white. Needs numpy and matplotlib; the same runs give the same bytes.
"""
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")
NAME = "motion-laws-displacement"
GREY, ROSE = "#8c8c8c", "#f472b6"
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
from matplotlib.colors import LogNorm  # noqa: E402

LAWS = ["static", "translation", "prescribed", "nodeshift"]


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


def count_steps(path):
    """The number of steps logged in OUTPUT/gcl.dat."""
    with open(path) as f:
        return sum(1 for line in f if line.strip() and not line.startswith("#"))


def plane(ax, x, k, **kw):
    """The grid lines of node plane k of a block, in x and y."""
    _, ni, nj, _ = x.shape
    for i in range(ni):
        ax.plot(x[0, i, :, k], x[1, i, :, k], **kw)
    for j in range(nj):
        ax.plot(x[0, :, j, k], x[1, :, j, k], **kw)


def outline(ax, x, k, **kw):
    """The boundary of node plane k of a block, in x and y."""
    xs = np.concatenate([x[0, :, 0, k], x[0, -1, :, k], x[0, ::-1, -1, k], x[0, 0, ::-1, k]])
    ys = np.concatenate([x[1, :, 0, k], x[1, -1, :, k], x[1, ::-1, -1, k], x[1, 0, ::-1, k]])
    ax.plot(xs, ys, **kw)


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
    norm = LogNorm(0.1, 100.0)                   # mm
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.4), sharex=True, sharey=True)
    for ax, law in zip(axs.flat, LAWS):
        run = os.path.join(sys.argv[1], "%s-omp1" % law)
        before = read_p3d(os.path.join(run, "INPUT", "mesh.p3d"))
        after = read_p3d(os.path.join(run, "OUTPUT", "mesh.p3d"))
        steps = count_steps(os.path.join(run, "OUTPUT", "gcl.dat"))
        k = before[0].shape[3] // 2              # the middle node plane
        dist_all, dist_plane = [], []
        for x0, x1 in zip(before, after):
            dist = 1.0e3 * np.sqrt(((x1 - x0) ** 2).sum(axis=0))      # mm, every node of the block
            dist_all.append(dist.ravel())
            dp = dist[:, :, k]
            dist_plane.append(dp.ravel())
            plane(ax, x1, k, color=GREY, lw=0.6)
            outline(ax, x0, k, color=ROSE, lw=1.0, ls=(0, (3, 2)))
            px, py = x1[0, :, :, k], x1[1, :, :, k]
            still = dp == 0.0
            ax.scatter(px[still], py[still], s=13, facecolors="none", edgecolors=GREY, linewidths=0.8, zorder=3)
            sc = ax.scatter(px[~still], py[~still], c=dp[~still], norm=norm, cmap="viridis", s=20,
                            edgecolors="none", zorder=4)
        da, dpl = np.concatenate(dist_all), np.concatenate(dist_plane)
        mv = da[da > 0.0]
        print("%-12s %2d steps: %d of %d nodes moved, %.4g to %.4g mm (all nodes); in plane k = %d: %.4g to %.4g mm"
              % (law, steps, mv.size, da.size, mv.min() if mv.size else 0.0, da.max(), k,
                 dpl[dpl > 0].min() if (dpl > 0).any() else 0.0, dpl.max()))
        ax.set_title("%s, %d steps" % (law, steps), fontsize=10)
        ax.set_aspect("equal")
    for ax in axs[1]:
        ax.set_xlabel("x (m)")
        ax.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4])
    for ax in axs[:, 0]:
        ax.set_ylabel("y (m)")
        ax.set_yticks([0.0, 0.1, 0.2, 0.3])
    handles = [plt.Line2D([], [], color=ROSE, lw=1.0, ls=(0, (3, 2))),
               plt.Line2D([], [], ls="none", marker="o", ms=4.5, mfc="none", mec=GREY, mew=0.8),
               plt.Line2D([], [], color=GREY, lw=0.6)]
    fig.legend(handles, ["the blocks as read", "a node that did not move", "the mesh after the run"],
               loc="lower center", ncol=3, bbox_to_anchor=(0.45, -0.01), fontsize=9, columnspacing=1.8)
    fig.subplots_adjust(wspace=0.06, hspace=0.25, right=0.86, bottom=0.14)
    cax = fig.add_axes([0.89, 0.24, 0.022, 0.58])
    cb = fig.colorbar(sc, cax=cax)
    cb.set_ticks([0.1, 1, 10, 100])
    cb.set_ticklabels(["0.1", "1", "10", "100"])
    cb.minorticks_off()
    cb.set_label("distance moved (mm)")
    cb.outline.set_edgecolor(GREY)
    save(fig, sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)


if __name__ == "__main__":
    main()
