"""Draws band-follow-burnback.svg: the band of MORPH's level set following the front through the burn-back of a
star-shaped bore, the active blocks at four times.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/band-follow-burnback.py build docs/theory/regression/images/band-follow-burnback.svg

An optional third argument names a PNG preview to write as well. The script compiles band-follow-burnback.f90, next
to it, against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary
directory and plots what it wrote: at t = 0, 0.10, 0.20 and 0.30 the active blocks, the blocks switched on since the
panel before, and the zero level on the band (Morph_LS_Contour, its segments chained into loops). The program's
docstring gives the run. The script stops if the run does not give the numbers of the caption (207, 261, 232 and 135
active blocks at the four times; the zero level on the band within 0.032 h of the whole grid's at those times).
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
    "svg.hashsalt": "band-follow-burnback",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import numpy as np  # noqa: E402

NAME = "band-follow-burnback"
HERE = os.path.dirname(os.path.abspath(__file__))
GREY = "#8c8c8c"
MAGENTA = "#db2777"
AMBER = "#f59e0b"
NBN, NBLK, H, X0 = 8, 20, 1.0 / 64.0, -1.25          # the program's grid
SNAPS = (0, 24, 48, 72)                               # the steps drawn: t = 0, 0.10, 0.20, 0.30
BLOCKS = [207, 261, 232, 135]                         # the caption's active blocks at those steps
WHOLE = "0.032"                                       # the caption's bound on the distance from the whole grid's, in h


def run(build, tmp):
    """Compiles the program against the build and runs it in tmp."""
    b = os.path.abspath(build)
    exe = os.path.join(tmp, NAME)
    subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(b, "modules"),
                    os.path.join(HERE, NAME + ".f90"), os.path.join(b, "src", "lib", "libMORPHL.a"),
                    os.path.join(b, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                   check=True, cwd=tmp)
    subprocess.run([exe], check=True, cwd=tmp)


def read_blocks(path):
    with open(path) as f:
        active = np.array([c == "T" for c in f.readline().strip()])
        non = int(f.readline())
        on = [int(f.readline()) - 1 for _ in range(non)]
    return active, on


def read_front(path):
    with open(path) as f:
        head = f.readline().split()
        t, nv, ns = float(head[0]), int(head[1]), int(head[2])
        x = np.array([[float(v) for v in f.readline().split()] for _ in range(nv)]).reshape(nv, 2)
        seg = np.array([[int(v) for v in f.readline().split()] for _ in range(ns)], dtype=int).reshape(ns, 4)
    return t, x, seg


def chains(x, seg):
    """The front as polylines, following next from segment to segment."""
    ns = len(seg)
    seen = np.zeros(ns, dtype=bool)
    out = []
    for s0 in [s for s in range(ns) if seg[s, 2] == 0] + list(range(ns)):
        if seen[s0]:
            continue
        pts = [x[seg[s0, 0] - 1]]
        s = s0
        while True:
            seen[s] = True
            pts.append(x[seg[s, 1] - 1])
            n = seg[s, 3]
            if n == 0 or seen[n - 1]:
                break
            s = n - 1
        out.append(np.array(pts))
    return out


def squares(blocks):
    """The squares of the blocks as one path, each from the half spacing before its first node to the half spacing
    after its last."""
    verts, codes = [], []
    s = NBN * H
    for b in blocks:
        ib, jb = b % NBLK, b // NBLK
        xa, ya = X0 + (ib * NBN - 0.5) * H, X0 + (jb * NBN - 0.5) * H
        verts += [(xa, ya), (xa + s, ya), (xa + s, ya + s), (xa, ya + s), (xa, ya)]
        codes += [Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY]
    return Path(np.array(verts), codes)


def draw(tmp):
    fig, axes = plt.subplots(1, len(SNAPS), figsize=(7.0, 2.05), constrained_layout=True)
    for k, (ax, n) in enumerate(zip(axes, SNAPS)):
        active, _ = read_blocks(os.path.join(tmp, f"blocks_{n}.txt"))
        on = set()
        if k > 0:
            for m in range(SNAPS[k - 1] + 1, n + 1):
                on |= set(read_blocks(os.path.join(tmp, f"blocks_{m}.txt"))[1])
            on = {b for b in on if active[b]}
        ax.add_patch(PathPatch(squares([b for b in range(NBLK * NBLK) if active[b]]), facecolor=GREY,
                               edgecolor="none", alpha=0.3))
        if on:
            ax.add_patch(PathPatch(squares(sorted(on)), facecolor="none", edgecolor=AMBER, lw=0.8))
        t, x, seg = read_front(os.path.join(tmp, f"front_{n}.txt"))
        for c in chains(x, seg):
            ax.plot(c[:, 0], c[:, 1], color=MAGENTA, lw=0.9)
        lo, hi = X0 - 0.5 * H, X0 + (NBN * NBLK - 0.5) * H
        ax.add_patch(matplotlib.patches.Rectangle((lo, lo), hi - lo, hi - lo, fill=False, edgecolor=GREY, lw=0.6))
        ax.set_aspect("equal")
        ax.set_xlim(lo - 2 * H, hi + 2 * H)
        ax.set_ylim(lo - 2 * H, hi + 2 * H)
        ax.set_axis_off()
        ax.set_title(f"t = {t:.2f}: {int(active.sum())} blocks", fontsize=9)
    fig.legend(handles=[Patch(facecolor=GREY, alpha=0.3, label="active block"),
                        Patch(facecolor="none", edgecolor=AMBER, label="switched on since the panel before"),
                        Line2D([], [], color=MAGENTA, lw=0.9, label="zero level")],
               loc="outside lower center", ncols=3, fontsize=8, frameon=False)
    return fig


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    build, out = sys.argv[1], sys.argv[2]
    with tempfile.TemporaryDirectory(prefix=NAME + "-") as tmp:
        run(build, tmp)
        with open(os.path.join(tmp, "summary.txt")) as f:
            rows = [line.split() for line in f if not line.startswith("#")]
        print("steps", len(rows) - 1, "; blocks switched on", sum(int(r[3]) for r in rows[1:]),
              "off", sum(int(r[4]) for r in rows[1:]), "; fallbacks", sum(int(r[5]) for r in rows),
              "; active from", rows[0][2], "to", rows[-1][2])
        whole = 0.0
        for n in SNAPS:
            with open(os.path.join(tmp, f"front_{n}.txt")) as f:
                w = f.readline().split()
            whole = max(whole, float(w[4]))
            print(f"t = {float(w[0]):.2f}: the zero level on the band within {float(w[3]):.4f} h of the exact front, "
                  f"{float(w[4]):.4f} h of the whole grid's")
        blocks = [int(rows[n][2]) for n in SNAPS]
        if blocks != BLOCKS or f"{np.ceil(whole * 1000) / 1000:.3f}" != WHOLE:
            sys.exit(f"{NAME}: the run gives {blocks} blocks and {whole:.4f} h, not the caption's {BLOCKS} and {WHOLE} h")
        fig = draw(tmp)
    fig.savefig(out, format="svg", bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) == 4:
        fig.savefig(sys.argv[3], format="png", dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
