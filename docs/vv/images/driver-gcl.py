"""Draws docs/vv/images/driver-gcl.svg: the two numbers the driver logs for every step of the driver test cases.

    python3 docs/vv/images/driver-gcl.py build/test/driver docs/vv/images/driver-gcl.svg [preview.png]

The first argument is the directory where `ctest -L driver` leaves the driver's runs: the figure reads OUTPUT/gcl.dat
of the runs at one thread of the seven inputs of test/driver/multiblock (<dir>/<case>-omp1), one row per step: the
step, its end time, the largest absolute and relative discrete-GCL residual over all cells of all blocks, the block of
the relative one, and the largest fraction of its own volume a cell swept out (the swept-outflow ratio).

Left, the relative residual of every step of the six cases that move the mesh, against the gate of verify.py
(1e-14); the static case logs exactly 0 and has no place on a log scale. Right, the swept-outflow ratio of every
step. The numbers of the caption are printed. A third argument writes a PNG preview on white. Needs numpy and
matplotlib; the same runs give the same bytes.
"""
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")
NAME = "driver-gcl"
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

GATE = 1.0e-14        # verify.py's GCL_TOL
#: (case, colour, marker, line style)
CASES = [("translation", BLUE, "s", "-"), ("prescribed", AMBER, "D", "-"), ("nodeshift", TEAL, "o", "-"),
         ("nodeshift-smooth", GREY, "x", (0, (3, 2))), ("nodeshift-bump-line", ROSE, "^", "-"),
         ("nodeshift-bump", MAGENTA, "v", "-")]


def read_gcl(path):
    """The rows of OUTPUT/gcl.dat: step, t_end, gcl_abs, gcl_rel, block, outflow_ratio."""
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            t = line.split()
            rows.append((int(t[0]), float(t[1]), float(t[2]), float(t[3]), int(t[4]), float(t[5])))
    return np.array(rows)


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
    static = read_gcl(os.path.join(root, "static-omp1", "OUTPUT", "gcl.dat"))
    print("static: %d steps, largest residuals %g (abs) %g (rel), largest outflow ratio %g"
          % (len(static), static[:, 2].max(), static[:, 3].max(), static[:, 5].max()))
    fig, (ax_r, ax_o) = plt.subplots(1, 2, figsize=(7.0, 3.1))
    lo, hi = 1.0, 0.0
    for case, colour, marker, ls in CASES:
        g = read_gcl(os.path.join(root, "%s-omp1" % case, "OUTPUT", "gcl.dat"))
        lo, hi = min(lo, g[:, 3].min()), max(hi, g[:, 3].max())
        print("%-20s %d steps: relative residual %.4g to %.4g (step %d); outflow ratio %.4g to %.4g"
              % (case, len(g), g[:, 3].min(), g[:, 3].max(), int(g[np.argmax(g[:, 3]), 0]),
                 g[:, 5].min(), g[:, 5].max()))
        ax_r.plot(g[:, 0], g[:, 3], ls="none", marker=marker, color=colour, ms=4.5, mew=1.1,
                  mfc="none" if marker != "x" else colour, label=case)
        ax_o.plot(g[:, 0], g[:, 5], ls=ls, marker=marker, color=colour, lw=1.3, ms=3.5, mew=1.0,
                  mfc="none" if marker != "x" else colour)
    print("all moving cases: relative residual %.4g to %.4g; gate %.0e" % (lo, hi, GATE))

    ax_r.set_yscale("log")
    ax_r.set_ylim(5.0e-17, 1.0e-13)
    ax_r.axhline(GATE, color=MAGENTA, lw=1.2, ls=(0, (5, 3)))
    ax_r.text(20.5, GATE * 0.78, "gate of the driver tests, 10⁻¹⁴", ha="right", va="top", fontsize=9)
    eps = float(np.finfo(float).eps)
    ax_r.axhline(eps, color=GREY, lw=0.9, ls=(0, (1, 2)))
    ax_r.text(20.5, eps * 0.75, "double-precision ε, 2.2 × 10⁻¹⁶", ha="right", va="top", fontsize=9)
    ax_r.set_ylabel("relative GCL residual")
    ax_o.set_ylabel("swept-outflow ratio")
    ax_o.set_ylim(0.0, 0.16)
    for ax in (ax_r, ax_o):
        ax.set_xlabel("step")
        ax.set_xlim(0.0, 21.0)
        ax.set_xticks([1, 5, 10, 15, 20])
        ax.spines[["top", "right"]].set_visible(False)
    handles, labels = ax_r.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.12), fontsize=9,
               columnspacing=1.6)
    fig.subplots_adjust(wspace=0.32, bottom=0.2)
    save(fig, sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)


if __name__ == "__main__":
    main()
