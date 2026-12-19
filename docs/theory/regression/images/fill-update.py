"""Draws fill-update.svg: one update of the band of MORPH's level set in the burn-back of a star-shaped bore, the
blocks it activates filled from the bicubic of the gathered phi.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/fill-update.py build docs/theory/regression/images/fill-update.svg

An optional third argument names a PNG preview to write as well. The script compiles fill-update.f90, next to it,
against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory and
plots what it wrote. Left: the whole grid, the band before the update, the blocks it switches on, the zero level
(Morph_LS_Contour, its segments chained into loops). Right: near a tip of the bore, phi on the band after the update
(the blocks switched on outlined), the nodes of the gather within the view and the nodes whose fill fell back. The
program's docstring gives the run. The script stops if the run does not give the numbers of the caption (after step
2, t = 0.0083: 7 blocks switched on, from 209 to 216; 448 nodes filled; 6286 nodes gathered; 106 fallbacks, all of
them a node not gathered, 6.2 h to 14.3 h from the front, their nearest points within 0.71 h of a tip of the star).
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
    "svg.hashsalt": "fill-update",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, PathPatch, Rectangle  # noqa: E402
from matplotlib.path import Path  # noqa: E402
import numpy as np  # noqa: E402

NAME = "fill-update"
HERE = os.path.dirname(os.path.abspath(__file__))
GREY = "#8c8c8c"
MAGENTA = "#db2777"
ROSE = "#f472b6"
AMBER = "#f59e0b"
TEAL = "#14b8a6"
NBN, NBLK, H, X0 = 8, 20, 1.0 / 64.0, -1.25          # the program's grid
ZOOM = ((0.36, 1.02), (-0.15, 0.36))                  # near the tip of the bore at 18 degrees
# the caption's numbers, as the run must print them
CAPTION = {"t": "0.0083", "blocks_before": "209", "blocks_after": "216", "switched_on": "7", "nodes_filled": "448",
           "nodes_gathered": "6286", "fallbacks": "106", "fallbacks_missing_flat_far": "106 0 0",
           "fallback_distance_h": "6.2 14.3", "fallback_nearest_point_from_a_tip_h": "0.71"}


def run(build, tmp):
    """Compiles the program against the build and runs it in tmp."""
    b = os.path.abspath(build)
    exe = os.path.join(tmp, NAME)
    subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(b, "modules"),
                    os.path.join(HERE, NAME + ".f90"), os.path.join(b, "src", "lib", "libMORPHL.a"),
                    os.path.join(b, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                   check=True, cwd=tmp)
    subprocess.run([exe], check=True, cwd=tmp)


def read(tmp):
    n = NBN * NBLK
    before = np.full((n, n), np.nan)
    with open(os.path.join(tmp, "phi_before.txt")) as f:
        lines = f.read().split("\n")
    k = 0
    blocks_before = []
    while k < len(lines) and lines[k].strip():
        b = int(lines[k]) - 1
        vals = np.array([float(v) for line in lines[k + 1:k + 9] for v in line.split()]).reshape(NBN, NBN)
        ib, jb = b % NBLK, b // NBLK
        before[ib * NBN:(ib + 1) * NBN, jb * NBN:(jb + 1) * NBN] = vals.T    # written i fastest, 8 per line
        blocks_before.append(b)
        k += 9
    after = before.copy()
    why = np.zeros((n, n), dtype=int)
    new = set()
    with open(os.path.join(tmp, "filled.txt")) as f:
        for line in f:
            i, j, v, w = line.split()
            i, j = int(i) - 1, int(j) - 1
            after[i, j] = float(v)
            why[i, j] = int(w)
            new.add((i // NBN) + NBLK * (j // NBN))
    gathered = np.loadtxt(os.path.join(tmp, "gather.txt"), dtype=int).reshape(-1, 2) - 1
    with open(os.path.join(tmp, "front.txt")) as f:
        head = f.readline().split()
        nv, ns = int(head[1]), int(head[2])
        x = np.array([[float(v) for v in f.readline().split()] for _ in range(nv)]).reshape(nv, 2)
        seg = np.array([[int(v) for v in f.readline().split()] for _ in range(ns)], dtype=int).reshape(ns, 4)
    summary = {}
    with open(os.path.join(tmp, "summary.txt")) as f:
        for line in f:
            key, *vals = line.split()
            summary[key] = vals
    return dict(before=before, after=after, why=why, new=sorted(new), blocks_before=blocks_before,
                gathered=gathered, x=x, seg=seg, summary=summary)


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


def draw(d):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.9, 3.3), gridspec_kw={"width_ratios": [1.0, 1.45]},
                                   constrained_layout=True)
    loops = chains(d["x"], d["seg"])
    lo, hi = X0 - 0.5 * H, X0 + (NBN * NBLK - 0.5) * H
    # left: the whole grid
    ax1.add_patch(PathPatch(squares(d["blocks_before"]), facecolor=GREY, edgecolor="none", alpha=0.3))
    ax1.add_patch(PathPatch(squares(d["new"]), facecolor=AMBER, edgecolor=AMBER, lw=0.6, alpha=0.8))
    for c in loops:
        ax1.plot(c[:, 0], c[:, 1], color=MAGENTA, lw=0.8)
    ax1.add_patch(Rectangle((lo, lo), hi - lo, hi - lo, fill=False, edgecolor=GREY, lw=0.6))
    ax1.add_patch(Rectangle((ZOOM[0][0], ZOOM[1][0]), ZOOM[0][1] - ZOOM[0][0], ZOOM[1][1] - ZOOM[1][0], fill=False,
                            edgecolor=GREY, lw=0.9, ls="dashed"))
    ax1.set_aspect("equal")
    ax1.set_xlim(lo - 2 * H, hi + 2 * H)
    ax1.set_ylim(lo - 2 * H, hi + 2 * H)
    ax1.set_axis_off()
    ax1.set_title("{} blocks switched on".format(d["summary"]["switched_on"][0]), fontsize=9)
    # right: the zoom
    n = NBN * NBLK
    xs = X0 + H * np.arange(n)
    im = ax2.pcolormesh(xs, xs, d["after"].T, shading="nearest", cmap="RdBu_r", vmin=-0.25, vmax=0.25,
                        rasterized=True)
    ax2.add_patch(PathPatch(squares(d["new"]), facecolor="none", edgecolor=AMBER, lw=1.2))
    g = d["gathered"]
    inside = ((xs[g[:, 0]] > ZOOM[0][0] - H) & (xs[g[:, 0]] < ZOOM[0][1] + H) &
              (xs[g[:, 1]] > ZOOM[1][0] - H) & (xs[g[:, 1]] < ZOOM[1][1] + H))
    ax2.plot(xs[g[inside, 0]], xs[g[inside, 1]], ".", color=TEAL, ms=1.8, mew=0)
    fi, fj = np.nonzero(d["why"])
    ax2.plot(xs[fi], xs[fj], "x", color=ROSE, ms=3.0, mew=0.8)
    for c in loops:
        ax2.plot(c[:, 0], c[:, 1], color=MAGENTA, lw=1.2)
    ax2.set_aspect("equal")
    ax2.set_xlim(*ZOOM[0])
    ax2.set_ylim(*ZOOM[1])
    ax2.set_xticks([])
    ax2.set_yticks([])
    ax2.set_title("φ after the update, near a tip of the bore", fontsize=9)
    cb = fig.colorbar(im, ax=ax2, fraction=0.05, pad=0.02, shrink=0.9, extend="both")
    cb.set_label("φ")
    cb.outline.set_edgecolor(GREY)
    fig.legend(handles=[Patch(facecolor=GREY, alpha=0.3, label="band before the update"),
                        Patch(facecolor=AMBER, alpha=0.8, label="blocks switched on"),
                        Line2D([], [], color=MAGENTA, lw=1.2, label="zero level"),
                        Line2D([], [], ls="none", marker=".", color=TEAL, ms=5, mew=0, label="gathered node"),
                        Line2D([], [], ls="none", marker="x", color=ROSE, ms=4, mew=0.9, label="fill fell back")],
               loc="outside lower center", ncols=5, fontsize=8, frameon=False)
    return fig


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    build, out = sys.argv[1], sys.argv[2]
    with tempfile.TemporaryDirectory(prefix=NAME + "-") as tmp:
        run(build, tmp)
        d = read(tmp)
    for key, vals in d["summary"].items():
        print(key, *vals)
    s = d["summary"]
    got = {"t": f"{float(s['t'][0]):.4f}", "blocks_before": s["blocks_before"][0], "blocks_after": s["blocks_after"][0],
           "switched_on": s["switched_on"][0], "nodes_filled": s["nodes_filled"][0],
           "nodes_gathered": s["nodes_gathered"][0], "fallbacks": s["fallbacks"][0],
           "fallbacks_missing_flat_far": " ".join(s["fallbacks_missing_flat_far"]),
           "fallback_distance_h": "{:.1f} {:.1f}".format(np.floor(float(s["fallback_distance_h"][0]) * 10) / 10,
                                                         np.ceil(float(s["fallback_distance_h"][1]) * 10) / 10),
           "fallback_nearest_point_from_a_tip_h":
               f"{np.ceil(float(s['fallback_nearest_point_from_a_tip_h'][0]) * 100) / 100:.2f}"}
    if got != CAPTION:
        sys.exit(f"{NAME}: the run gives {got}, not the caption's {CAPTION}")
    fig = draw(d)
    fig.savefig(out, format="svg", dpi=150, bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) == 4:
        fig.savefig(sys.argv[3], format="png", dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
