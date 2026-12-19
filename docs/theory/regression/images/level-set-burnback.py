"""Draws level-set-burnback.svg: the burn-back of a tube of propellant with a star-shaped bore, burning on its bore
and on its outer surface at a uniform rate, as the level-set step of MORPH computes it on the whole grid.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/level-set-burnback.py build docs/theory/regression/images/level-set-burnback.svg

An optional third argument names a PNG preview to write as well. The script compiles level-set-burnback.f90, next to
it, against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory
and plots what it wrote: the zero level of phi (Morph_LS_Contour, its segments chained into loops) at
t = 0, 0.05, ..., 0.30 while Morph_LS_HJ_Step_Full moves phi with V = -1 at every node from the signed distance of
the wall at t = 0, and the propellant at t = 0 shaded. The program's docstring gives the grid and the wall. The script
stops if the run does not give what the caption says: two loops (the bore and the outer surface) up to t = 0.20,
five (the islands) at t = 0.25, seven at t = 0.30 (the five islands and two loops round a single node each, at the
cusps of two of them), and every vertex within 0.53 h of the exact front (the wall moved by t along its normal).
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
    "svg.hashsalt": "level-set-burnback",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402
import numpy as np  # noqa: E402

NAME = "level-set-burnback"
HERE = os.path.dirname(os.path.abspath(__file__))
GREY = "#8c8c8c"
RAMP = LinearSegmentedColormap.from_list("morph-time", ["#3b82f6", "#db2777", "#f59e0b"])
LOOPS = [2, 2, 2, 2, 2, 5, 7]                         # the caption's loops at t = 0, 0.05, ..., 0.30
MAXDEV = "0.53"                                       # the caption's bound on the distance from the exact front, in h


def run(build, tmp):
    """Compiles the program against the build and runs it in tmp."""
    b = os.path.abspath(build)
    exe = os.path.join(tmp, NAME)
    subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(b, "modules"),
                    os.path.join(HERE, NAME + ".f90"), os.path.join(b, "src", "lib", "libMORPHL.a"),
                    os.path.join(b, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                   check=True, cwd=tmp)
    subprocess.run([exe], check=True, cwd=tmp)


def read_front(path):
    """A front written by the program: its time, vertices (nv, 2) and segments (ns, 4): ends, prev, next."""
    with open(path) as f:
        head = f.readline().split()
        t, nv, ns = float(head[0]), int(head[1]), int(head[2])
        x = np.array([[float(v) for v in f.readline().split()] for _ in range(nv)]).reshape(nv, 2)
        seg = np.array([[int(v) for v in f.readline().split()] for _ in range(ns)], dtype=int).reshape(ns, 4)
    return t, x, seg


def chains(x, seg):
    """The front as polylines, following next from segment to segment (open chains from their first segment)."""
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


def draw(fronts):
    times = [t for t, _ in fronts]
    cols = [RAMP(k / (len(fronts) - 1)) for k in range(len(fronts))]
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    # the propellant at t = 0: between the loops of the first front, the bore inside the outer surface
    verts, codes = [], []
    for c in fronts[0][1]:
        verts += list(c)
        codes += [Path.MOVETO] + [Path.LINETO] * (len(c) - 2) + [Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(np.array(verts), codes), facecolor=GREY, alpha=0.25, edgecolor="none", zorder=1))
    for k, (t, loops) in enumerate(fronts):
        for c in loops:
            ax.plot(c[:, 0], c[:, 1], color=cols[k], lw=1.3, zorder=2)
    ax.set_aspect("equal")
    ax.set_xlim(-1.06, 1.06)
    ax.set_ylim(-1.06, 1.06)
    ax.set_axis_off()
    dt = times[1] - times[0]
    bounds = [times[0] - dt / 2] + [t + dt / 2 for t in times]
    sm = plt.cm.ScalarMappable(cmap=ListedColormap(cols), norm=BoundaryNorm(bounds, len(cols)))
    cb = fig.colorbar(sm, ax=ax, ticks=times, fraction=0.05, pad=0.03, shrink=0.8)
    cb.ax.set_yticklabels([f"{t:.2f}" for t in times])
    cb.set_label("t: the distance burnt (V = −1)")
    cb.outline.set_edgecolor(GREY)
    return fig


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    build, out = sys.argv[1], sys.argv[2]
    with tempfile.TemporaryDirectory(prefix=NAME + "-") as tmp:
        run(build, tmp)
        fronts = []
        k = 0
        while os.path.exists(os.path.join(tmp, f"front_{k}.txt")):
            t, x, seg = read_front(os.path.join(tmp, f"front_{k}.txt"))
            fronts.append((t, chains(x, seg)))
            k += 1
        with open(os.path.join(tmp, "summary.txt")) as f:
            text = f.read()
    sys.stdout.write(text)
    rows = [line.split() for line in text.splitlines() if not line.startswith("#")]
    loops = [len(loop) for _, loop in fronts]
    maxdev = max(float(r[3]) for r in rows)
    if loops != LOOPS or f"{np.ceil(maxdev * 100) / 100:.2f}" != MAXDEV:
        sys.exit(f"{NAME}: the run gives {loops} loops and {maxdev:.4f} h, not the caption's {LOOPS} and {MAXDEV} h")
    fig = draw(fronts)
    fig.savefig(out, format="svg", bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) == 4:
        fig.savefig(sys.argv[3], format="png", dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
