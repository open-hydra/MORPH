"""Draws blocks-ranks.svg: the level-set grid of the regression's start split into blocks over three simulated ranks,
and the ghost layers of one block.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/blocks-ranks.py build docs/theory/regression/images/blocks-ranks.svg

An optional third argument names a directory for PNG previews. The script compiles blocks-ranks.f90, next to it,
against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory and
plots what it wrote: the band of the start (Morph_Regression_Init, M = 4, h = 1/32 m) on a grain in its casing, then
the grid as each of 3 simulated ranks builds it with that band (Morph_LS_Grid_Init, as the start calls it on each
rank), the blocks split by columns. Left: the 11 x 5 blocks of 8 x 8 nodes coloured by their rank, the active ones
darker with their slot on that rank, the zero level of phi0 (Morph_LS_Contour), and a circle on each side across which
the strips travel between two ranks (from the grids' rpos). Right: the nodes of block 54 and its three ghost layers,
marked by how Morph_LS_Halo_Fill fills them, read from the grid as Halo_Fill reads it (nbr, owner, rpos): received from
another rank through the exchange, copied from a block of the same rank, built from the speed toward an inactive
block, extrapolated at the edge of the grid. The script stops if the run does not give the numbers of the caption
(25 active blocks, 11, 11 and 3 on the ranks, 12 strips, block 54's four kinds of ghosts). Needs gfortran, numpy
and matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "blocks-ranks",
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

NAME = "blocks-ranks"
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


SHOW = 54                        # the block whose ghosts are drawn
NG = 3                           # the ghost layers (MORPH_LS_NG)
RANK = [BLUE, AMBER, TEAL]


def main():
    build, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    preview = sys.argv[3] if len(sys.argv) > 3 else None
    d = run(build)
    nbn, nblk, h, x0, xs, ys, ext = grid(d)
    nb = nblk[0] * nblk[1]
    owner = d["owner"][0].astype(int)
    active = d["active"][0] > 0.5
    ranks = sorted(set(owner))
    slot, nbr, rpos, rank_of, nslot = {}, {}, {}, {}, []
    for p in ranks:
        blk = d["blk_%d" % p][0].astype(int)
        nslot.append(len(blk))
        for s, b in enumerate(blk):
            slot[b] = s + 1
            nbr[b] = d["nbr_%d" % p][:, s].astype(int)
            rpos[b] = d["rpos_%d" % p][:, s].astype(int)
            rank_of[b] = p
    nstrip = sum(int(np.count_nonzero(r)) for r in rpos.values())
    need(int(active.sum()) == 25 and nslot == [11, 11, 3], "25 active blocks, 11, 11 and 3 on the ranks")
    need(nstrip == 12, "12 strips between ranks")
    w = nbn * h

    def corner(b):
        """The lower left corner of block b (from 1), its nodes drawn as squares of side h."""
        return ext[0] + ((b - 1) % nblk[0]) * w, ext[2] + ((b - 1) // nblk[0]) * w

    # how Morph_LS_Halo_Fill fills each side of block SHOW: nbr 0 is the edge of the grid or of the band
    p = rank_of[SHOW]
    ib, jb = (SHOW - 1) % nblk[0], (SHOW - 1) // nblk[0]
    at_edge = [ib == 0, ib == nblk[0] - 1, jb == 0, jb == nblk[1] - 1]
    kinds = []
    for side in range(4):
        q = nbr[SHOW][side]
        if q == 0:
            kinds.append(("edge", None) if at_edge[side] else ("inactive", None))
        elif owner[q - 1] == p:
            kinds.append(("copied", owner[q - 1]))
        else:
            need(rpos[SHOW][side] > 0, "a strip received where the neighbour is on another rank")
            kinds.append(("received", owner[q - 1]))
    need(p == 2 and kinds == [("received", 1), ("inactive", None), ("copied", 2), ("edge", None)],
         "block 54 on rank 2: received from rank 1, inactive, copied, edge")

    fig = plt.figure(figsize=(6.9, 3.15))
    axa = fig.add_axes([0.0, 0.22, 0.6, 0.78])
    axb = fig.add_axes([0.63, 0.22, 0.37, 0.78])
    # left: the blocks by rank, the active ones with their slot, the strips between ranks
    for b in range(1, nb + 1):
        xc, yc = corner(b)
        axa.add_patch(Rectangle((xc, yc), w, w, fc=RANK[owner[b - 1]], alpha=0.5 if active[b - 1] else 0.12, ec="none"))
        if active[b - 1]:
            axa.text(xc + 0.5 * w, yc + 0.5 * w, str(slot[b]), ha="center", va="center", fontsize=8)
    xe, ye = ext[0] + w * np.arange(nblk[0] + 1), ext[2] + w * np.arange(nblk[1] + 1)
    axa.add_collection(LineCollection([[(x, ye[0]), (x, ye[-1])] for x in xe] + [[(xe[0], y), (xe[-1], y)] for y in ye],
                                      colors=GREY, linewidths=0.5))
    zx, zs = d["zero_x"], d["zero_seg"].astype(int) - 1
    axa.add_collection(LineCollection([zx[:, s].T for s in zs.T], colors=MAGENTA, linewidths=1.2))
    for b in sorted(rpos):
        xc, yc = corner(b)
        for side in np.nonzero(rpos[b])[0]:
            pa = [(xc, yc + 0.5 * w), (xc + w, yc + 0.5 * w), (xc + 0.5 * w, yc), (xc + 0.5 * w, yc + w)][side]
            axa.plot(*pa, marker="o", ms=4.5, mfc="none", mec=MAGENTA, mew=1.0)
    xc, yc = corner(SHOW)
    axa.add_patch(Rectangle((xc, yc), w, w, fc="none", ec=MAGENTA, lw=1.8))
    axa.annotate("block %d" % SHOW, (xc + w, yc + w), xytext=(3, 3), textcoords="offset points", fontsize=9,
                 ha="left", va="bottom")
    axa.set_xlim(xe[0] - 0.02, xe[-1] + 0.02)
    axa.set_ylim(ye[0] - 0.02, ye[-1] + 0.12)
    axa.set_aspect("equal")
    axa.axis("off")

    # right: block SHOW, its nodes, its ghosts by the way they are filled (the corners are not)
    i, j = np.meshgrid(np.arange(1, nbn + 1), np.arange(1, nbn + 1), indexing="ij")
    axb.add_patch(Rectangle((0.5, 0.5), nbn, nbn, fc=RANK[p], alpha=0.5, ec=MAGENTA, lw=1.8))
    axb.plot(i.ravel(), j.ravel(), "o", ms=3.0, color=GREY, ls="none")
    ghost = {0: (np.arange(1 - NG, 1), np.arange(1, nbn + 1)), 1: (np.arange(nbn + 1, nbn + NG + 1), np.arange(1, nbn + 1)),
             2: (np.arange(1, nbn + 1), np.arange(1 - NG, 1)), 3: (np.arange(1, nbn + 1), np.arange(nbn + 1, nbn + NG + 1))}
    say = {"received": "from rank %d, swapped", "copied": "from rank %d, copied",
           "inactive": "inactive block: from the speed", "edge": "edge of the grid: extrapolated"}
    mid = 0.5 * (nbn + 1)
    for side in range(4):
        gi, gj = np.meshgrid(*ghost[side], indexing="ij")
        k, q = kinds[side]
        if q is not None:
            axb.add_patch(Rectangle((gi.min() - 0.5, gj.min() - 0.5), gi.max() - gi.min() + 1, gj.max() - gj.min() + 1,
                                    fc=RANK[q], alpha=0.5, ec="none"))
            axb.plot(gi.ravel(), gj.ravel(), "o", ms=4.2, mfc=RANK[q], mec=GREY, mew=0.5, ls="none")
            text = say[k] % q
        elif k == "inactive":
            axb.plot(gi.ravel(), gj.ravel(), "^", ms=4.2, mfc="none", mec=MAGENTA, mew=0.9, ls="none")
            text = say[k]
        else:
            axb.plot(gi.ravel(), gj.ravel(), "s", ms=3.6, mfc="none", mec=GREY, mew=0.9, ls="none")
            text = say[k]
        if side == 0:
            axb.text(-3.0, mid, text, rotation=90, ha="right", va="center", fontsize=9)
        elif side == 1:
            axb.text(nbn + 4.0, mid, text, rotation=270, ha="left", va="center", fontsize=9)
        elif side == 2:
            axb.text(mid, -3.0, text, ha="center", va="top", fontsize=9)
        else:
            axb.text(mid, nbn + 4.0, text, ha="center", va="bottom", fontsize=9)
    axb.set_xlim(-4.5, nbn + 5.5)
    axb.set_ylim(-4.5, nbn + 5.5)
    axb.set_aspect("equal")
    axb.axis("off")
    handles = [Patch(fc=RANK[q], alpha=0.5, ec="none", label="rank %d" % q) for q in ranks] + \
              [Line2D([], [], color=MAGENTA, lw=1.2, label="zero level of φ0"),
               Line2D([], [], marker="o", ms=4.5, mfc="none", mec=MAGENTA, mew=1.0, ls="none",
                      label="a strip each way between ranks"),
               Line2D([], [], marker="o", ms=3.0, color=GREY, ls="none", label="node of block %d" % SHOW)]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.02), fontsize=9,
               handlelength=1.6, columnspacing=1.4)
    save(fig, out, preview)


if __name__ == "__main__":
    main()
