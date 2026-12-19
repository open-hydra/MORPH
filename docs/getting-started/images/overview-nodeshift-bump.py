"""Draws docs/getting-started/images/overview-nodeshift-bump.svg: what MORPH does, in one picture.

    python3 docs/getting-started/images/overview-nodeshift-bump.py build/test/driver \
        docs/getting-started/images/overview-nodeshift-bump.svg [preview.png]

The first argument is the directory where `ctest -L driver` leaves the driver's runs: the figure reads the run of
test/driver/multiblock/input-nodeshift-bump.ini at one thread, <dir>/nodeshift-bump-omp1: INPUT/mesh.p3d, the mesh of
three warped blocks that MORPH read, OUTPUT/mesh.p3d, the mesh after the 20 steps, and OUTPUT/gcl.dat, the per-step
log. Block 1's i-low face recedes along x, faster at its centre (nodeshift-vel plus nodeshift-bump-vel), its
opposite face is pinned, the nodes in between follow the smoothed interior, and blocks 2 and 3 do not move.

It draws the middle k plane of the three blocks (the mesh is 3-D: the plane is drawn in x and y), as read and after
the run: block 1 in magenta with its receding face thick, blocks 2 and 3 in grey, and, after the run, the receding face
as read (dashed). The numbers of the caption are printed. A third argument writes a PNG preview on white.
Needs numpy and matplotlib; the same run gives the same bytes.
"""
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")
NAME = "overview-nodeshift-bump"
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


def read_gcl(path):
    """The rows of OUTPUT/gcl.dat: step, t_end, gcl_abs, gcl_rel, block, outflow_ratio."""
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            t = line.split()
            rows.append((int(t[0]), float(t[1]), float(t[2]), float(t[3]), int(t[4]), float(t[5])))
    return rows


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
    run = os.path.join(sys.argv[1], "nodeshift-bump-omp1")
    before = read_p3d(os.path.join(run, "INPUT", "mesh.p3d"))
    after = read_p3d(os.path.join(run, "OUTPUT", "mesh.p3d"))
    gcl = read_gcl(os.path.join(run, "OUTPUT", "gcl.dat"))
    k = before[0].shape[3] // 2                  # the middle node plane

    d = after[0][0, 0, :, :] - before[0][0, 0, :, :]   # x displacement of the receding face
    moved = [float(np.abs(a - b).max()) for a, b in zip(after[1:], before[1:])]
    print("steps %d, t = %.6g s; receding face moved %.6g to %.6g m in x (all its nodes); other blocks moved %s m"
          % (gcl[-1][0], gcl[-1][1], d.min(), d.max(), moved))
    print("largest relative GCL residual of a step %.4g; in plane k = %d the face moved %.6g to %.6g m"
          % (max(r[3] for r in gcl), k, d[:, k].min(), d[:, k].max()))

    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True)
    titles = ["as read", "after %d steps (t = %.3g s)" % (gcl[-1][0], gcl[-1][1])]
    for ax, mesh, title in zip(axs, [before, after], titles):
        for x in mesh[1:]:
            plane(ax, x, k, color=GREY, lw=0.8)
        plane(ax, mesh[0], k, color=MAGENTA, lw=0.9)
        ax.plot(mesh[0][0, 0, :, k], mesh[0][1, 0, :, k], color=MAGENTA, lw=2.8, solid_capstyle="round")
        ax.set_title(title, fontsize=10)
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")
        ax.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4])
    axs[1].plot(before[0][0, 0, :, k], before[0][1, 0, :, k], color=GREY, lw=1.3, ls=(0, (3, 2)))
    axs[0].set_ylabel("y (m)")
    axs[0].set_yticks([0.0, 0.1, 0.2, 0.3])

    handles = [plt.Line2D([], [], color=MAGENTA, lw=2.8), plt.Line2D([], [], color=MAGENTA, lw=0.9),
               plt.Line2D([], [], color=GREY, lw=0.8), plt.Line2D([], [], color=GREY, lw=1.3, ls=(0, (3, 2)))]
    labels = ["block 1's receding face", "block 1", "blocks 2 and 3 (static)", "the face as read"]
    fig.legend(handles, labels, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.06), fontsize=9,
               handlelength=2.4, columnspacing=1.6)
    fig.subplots_adjust(wspace=0.08, bottom=0.2)
    save(fig, sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)


if __name__ == "__main__":
    main()
