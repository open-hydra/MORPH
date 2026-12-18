"""Draws reinitialisation-tip.svg: the safety reinitialisation of MORPH where the burn-back of a star-shaped bore
first triggers it, |grad phi| near a tip of the bore before and after.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/reinitialisation-tip.py build docs/theory/regression/images/reinitialisation-tip.svg

An optional third argument names a PNG preview to write as well. The script compiles reinitialisation-tip.f90, next
to it, against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary
directory and plots what it wrote: |grad phi| by central differences (one-sided on the edge nodes), as the measure E
takes it, at the nodes with |phi| <= 2h, those that E sums over, near the tip of the bore at the top, just before and
just after the reinitialisation that the trigger runs after the step where E first exceeds the threshold; the zero
level and the edges |phi| = 2h of that band (matplotlib's contours of MORPH's phi), and the wall at t = 0 (the
program's star). The program's docstring gives the run. The script stops if the run does not give the numbers of the
caption (the trigger first runs after step 15, t = 0.0625; E from 0.0302 to 0.0107; |grad phi| down to 0.48 in the
band before; the zero crossings moved by 0.024 h at most). Needs gfortran, numpy and matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "reinitialisation-tip",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402

NAME = "reinitialisation-tip"
HERE = os.path.dirname(os.path.abspath(__file__))
GREY = "#8c8c8c"
MAGENTA = "#db2777"
TEAL = "#14b8a6"
# the wall at t = 0 near the tip at the top: the program's star (tips at radius 0.55, notches at 0.30, 5 points)
STAR = [(0.30 * np.cos(np.radians(90 + a)), 0.30 * np.sin(np.radians(90 + a))) if a % 72 else
        (0.55 * np.cos(np.radians(90 + a)), 0.55 * np.sin(np.radians(90 + a))) for a in (-36, 0, 36)]
WINDOW = ((-0.17, 0.17), (0.42, 0.70))
# the caption's numbers, as the run must print them
CAPTION = {"step": "15", "t": "0.0625", "E_before": "0.0302", "E_after": "0.0107", "grad_min_before": "0.48",
           "crossing_move_h": "0.024"}


def run(build, tmp):
    """Compiles the program against the build and runs it in tmp."""
    b = os.path.abspath(build)
    exe = os.path.join(tmp, NAME)
    subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(b, "modules"),
                    os.path.join(HERE, NAME + ".f90"), os.path.join(b, "src", "lib", "libMORPHL.a"),
                    os.path.join(b, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                   check=True, cwd=tmp)
    subprocess.run([exe], check=True, cwd=tmp)


def read_field(path):
    """phi(nx, ny), indexed [i, j], with x0 and h."""
    with open(path) as f:
        head = f.readline().split()
        nx, ny, x0, h = int(head[0]), int(head[1]), float(head[2]), float(head[3])
        v = np.array([float(line) for line in f])
    return v.reshape(ny, nx).T, x0, h


def grad_norm(phi, h):
    """|grad phi| by central differences, one-sided on the edge nodes (the measure's)."""
    gx = np.gradient(phi, h, axis=0, edge_order=1)
    gy = np.gradient(phi, h, axis=1, edge_order=1)
    return np.hypot(gx, gy)


def draw(before, after, x0, h, summary):
    nx, ny = before.shape
    xs = x0 + h * np.arange(nx)
    ys = x0 + h * np.arange(ny)
    # the nodes of the window, and one more around it
    i0, i1 = np.searchsorted(xs, WINDOW[0][0]) - 1, np.searchsorted(xs, WINDOW[0][1]) + 1
    j0, j1 = np.searchsorted(ys, WINDOW[1][0]) - 1, np.searchsorted(ys, WINDOW[1][1]) + 1
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.3), sharey=True, constrained_layout=True)
    norm = matplotlib.colors.Normalize(vmin=0.5, vmax=1.5)
    star = np.array(STAR)
    for ax, phi, title in ((axes[0], before, "before: E = {:.4f}".format(summary["E_before"])),
                           (axes[1], after, "after 4 iterations: E = {:.4f}".format(summary["E_after"]))):
        p = phi[i0:i1 + 1, j0:j1 + 1]
        g = np.ma.masked_where(np.abs(p) > 2 * h, grad_norm(phi, h)[i0:i1 + 1, j0:j1 + 1])   # the nodes of E
        im = ax.pcolormesh(xs[i0:i1 + 1], ys[j0:j1 + 1], g.T, shading="nearest", cmap="RdBu_r", norm=norm,
                           rasterized=True)
        ax.plot(star[:, 0], star[:, 1], color=TEAL, lw=1.0)
        ax.contour(xs[i0:i1 + 1], ys[j0:j1 + 1], p.T, levels=[-2 * h, 2 * h], colors=GREY, linewidths=0.8,
                   linestyles="dashed")
        ax.contour(xs[i0:i1 + 1], ys[j0:j1 + 1], p.T, levels=[0.0], colors=MAGENTA, linewidths=1.3)
        ax.set_aspect("equal")
        ax.set_xlim(*WINDOW[0])
        ax.set_ylim(*WINDOW[1])
        ax.set_title(title, fontsize=10)
        ax.set_xticks([])
        ax.set_yticks([])
    cb = fig.colorbar(im, ax=axes, fraction=0.05, pad=0.02, shrink=0.9)
    cb.set_label("|∇φ|")
    cb.outline.set_edgecolor(GREY)
    fig.legend(handles=[Line2D([], [], color=MAGENTA, lw=1.3, label="zero level"),
                        Line2D([], [], color=GREY, lw=0.8, ls="dashed", label="|φ| = 2h: the band of E"),
                        Line2D([], [], color=TEAL, lw=1.0, label="wall at t = 0")],
               loc="outside lower center", ncols=3, fontsize=9, frameon=False)
    return fig


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    build, out = sys.argv[1], sys.argv[2]
    with tempfile.TemporaryDirectory(prefix=NAME + "-") as tmp:
        run(build, tmp)
        before, x0, h = read_field(os.path.join(tmp, "phi_before.txt"))
        after, _, _ = read_field(os.path.join(tmp, "phi_after.txt"))
        summary = {}
        with open(os.path.join(tmp, "summary.txt")) as f:
            for line in f:
                key, *vals = line.split()
                summary[key] = float(vals[0]) if len(vals) == 1 else [float(v) for v in vals]
                sys.stdout.write(line)
    got = {"step": f"{summary['step']:.0f}", "t": f"{summary['t']:.4f}", "E_before": f"{summary['E_before']:.4f}",
           "E_after": f"{summary['E_after']:.4f}", "grad_min_before": f"{summary['grad_band_before'][0]:.2f}",
           "crossing_move_h": f"{summary['crossing_move_h']:.3f}"}
    if got != CAPTION:
        sys.exit(f"{NAME}: the run gives {got}, not the caption's {CAPTION}")
    fig = draw(before, after, x0, h, summary)
    fig.savefig(out, format="svg", dpi=150, bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) == 4:
        fig.savefig(sys.argv[3], format="png", dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
