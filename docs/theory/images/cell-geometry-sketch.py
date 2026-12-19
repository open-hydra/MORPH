"""Draws docs/theory/images/cell-geometry-sketch.svg: a sketch of a cell as the geometry kernels see it.

    python3 docs/theory/images/cell-geometry-sketch.py docs/theory/images/cell-geometry-sketch.svg [preview.png]

A sketch, not a result: one hexahedral cell with non-planar faces, made up for the drawing, and the two definitions of
docs/theory/geometry/index.md drawn on it. Left, the signed volume: the corners N1 to N8 in FUSS's order (the table of
the page: N1 = (i-1, j-1, k-1), ..., N8 = (i, j, k)) and the face i-high, (N5, N6, N8, N7) as Morph_GCL's FACE_NODE
lists it, split into the four triangles (a, b, m), (b, c, m), (c, d, m), (d, a, m) about its centroid
m = (a + b + c + d)/4, as quad_flux splits every face; the two other visible faces show the same split, faint. Right,
the normal and area of the interface normal to i through the same four nodes, A n = (1/2) d1 x d2 with
d1 = x(i,j,k) - x(i,j-1,k-1) = N8 - N5 and d2 = x(i,j-1,k) - x(i,j,k-1) = N6 - N7 (Morph_Norm_Area); the arrow of
A n is drawn at a fixed length. The projection is orthographic, computed here; hidden edges are dashed.
Needs numpy and matplotlib; it reads no data and always gives the same bytes. A second argument writes a PNG
preview on white.
"""
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")
NAME = "cell-geometry-sketch"
GREY, MAGENTA, ROSE, BLUE, TEAL = "#8c8c8c", "#db2777", "#f472b6", "#3b82f6", "#14b8a6"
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
from matplotlib.patches import FancyArrowPatch, Polygon  # noqa: E402

#: the corners N1..N8 at the index offsets of the page's table, (di, dj, dk) from (i-1, j-1, k-1), i along x,
#: j along y, k along z, each moved a little so that no face is planar
OFFSET = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
SHIFT = [(0.00, 0.00, 0.00), (0.03, -0.04, -0.02), (-0.04, -0.06, 0.04), (0.02, -0.02, 0.10),
         (0.06, 0.05, -0.05), (0.00, -0.03, -0.06), (0.10, -0.04, 0.03), (0.16, 0.06, 0.16)]
SIZE = np.array([1.0, 0.85, 0.75])
X = np.array([np.array(o) * SIZE + np.array(s) for o, s in zip(OFFSET, SHIFT)])   # X[n - 1] = N_n

#: Morph_GCL's FACE_NODE: the corners of faces 1..6 (i-low, i-high, j-low, j-high, k-low, k-high)
FACE_NODE = [(1, 3, 4, 2), (5, 6, 8, 7), (1, 2, 6, 5), (3, 7, 8, 4), (1, 5, 7, 3), (2, 4, 8, 6)]
EDGES = [(1, 5), (2, 6), (3, 7), (4, 8), (1, 3), (2, 4), (5, 7), (6, 8), (1, 2), (3, 4), (5, 6), (7, 8)]
HIDDEN = 3          # N3 = (i-1, j, k-1): the corner the view hides, with its three edges

AZ, EL = np.radians(-50.0), np.radians(20.0)
RIGHT = np.array([-np.sin(AZ), np.cos(AZ), 0.0])
UP = np.array([-np.sin(EL) * np.cos(AZ), -np.sin(EL) * np.sin(AZ), np.cos(EL)])
SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def p2(x):
    """The orthographic projection of the points x[..., 3] on the drawing plane."""
    x = np.asarray(x, dtype=float)
    return np.stack([x @ RIGHT, x @ UP], axis=-1)


def arrow(ax, a, b, colour, lw=1.4, label=None, at=0.5, offset=(0.0, 0.0), ha="center", va="center"):
    """An arrow from 3-D point a to b, with a label at the fraction `at` of its length shifted by offset (2-D)."""
    pa, pb = p2(a), p2(b)
    ax.add_patch(FancyArrowPatch(pa, pb, arrowstyle="-|>", mutation_scale=11, color=colour, lw=lw,
                                 shrinkA=0, shrinkB=0, zorder=5))
    if label:
        pm = pa + at * (pb - pa) + np.array(offset)
        ax.text(pm[0], pm[1], label, ha=ha, va=va, fontsize=10, zorder=6)


def cell(ax, faint=False):
    """The twelve edges of the cell, the hidden ones dashed."""
    for a, b in EDGES:
        hidden = HIDDEN in (a, b)
        pa, pb = p2(X[a - 1]), p2(X[b - 1])
        ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=GREY, lw=0.9 if faint else 1.2,
                ls=(0, (3, 2.5)) if hidden else "-", alpha=0.6 if faint else 1.0, zorder=2)


#: where each corner's label goes, from the corner, in the drawing plane
LABEL_AT = {1: (-0.13, -0.03), 2: (-0.13, 0.04), 3: (0.1, 0.07), 4: (-0.04, 0.1), 5: (0.0, -0.12),
            6: (-0.12, 0.1), 7: (0.13, -0.07), 8: (0.11, 0.07)}


def labels(ax, which):
    for n in which:
        p = p2(X[n - 1]) + np.array(LABEL_AT[n])
        ax.text(p[0], p[1], ("N%d" % n).translate(SUB), ha="center", va="center", fontsize=10, zorder=6)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    fig, (ax_v, ax_n) = plt.subplots(1, 2, figsize=(7.0, 2.9))

    # ---- left: the volume, every face split into four triangles about its centroid
    cell(ax_v)
    for f, (a, b, c, d) in enumerate(FACE_NODE, start=1):
        q = [X[a - 1], X[b - 1], X[c - 1], X[d - 1]]
        m = 0.25 * (q[0] + q[1] + q[2] + q[3])
        if f == 2:                                   # the face drawn in full
            for t in range(4):
                tri = p2([q[t], q[(t + 1) % 4], m])
                ax_v.add_patch(Polygon(tri, closed=True, facecolor=MAGENTA if t % 2 == 0 else ROSE,
                                       alpha=0.32 if t % 2 == 0 else 0.22, edgecolor=MAGENTA, lw=0.9, zorder=3))
            pm = p2(m)
            ax_v.plot(*pm, "o", color=MAGENTA, ms=4.5, zorder=4)
            ax_v.text(pm[0] + 0.05, pm[1] + 0.07, "m", fontsize=10, ha="left", va="bottom", zorder=6)
        elif f in (3, 6):                            # the other faces in view: the same split, faint
            pm = p2(m)
            for v in q:
                pv = p2(v)
                ax_v.plot([pv[0], pm[0]], [pv[1], pm[1]], color=GREY, lw=0.7, alpha=0.7, zorder=2)
            ax_v.plot(*pm, "o", color=GREY, ms=3, zorder=2)
    labels(ax_v, range(1, 9))
    # the index directions, beside the cell
    o = np.array([-0.35, -0.55, -0.1])
    for e, name in zip(np.eye(3), "ijk"):
        arrow(ax_v, o, o + 0.38 * e, GREY, lw=1.1)
        pe = p2(o + 0.5 * e)
        ax_v.text(pe[0], pe[1], name, ha="center", va="center", fontsize=10, style="italic")

    # ---- right: the interface normal to i through N5, N7, N8, N6, from its two diagonals
    cell(ax_n, faint=True)
    face = [X[4], X[5], X[7], X[6]]                  # N5, N6, N8, N7
    ax_n.add_patch(Polygon(p2(face), closed=True, facecolor=MAGENTA, alpha=0.12, edgecolor=MAGENTA, lw=1.3,
                           zorder=3))
    d1, d2 = X[7] - X[4], X[5] - X[6]                # N8 - N5, N6 - N7
    arrow(ax_n, X[4], X[7], BLUE, label="d₁", at=0.72, offset=(-0.05, 0.03), ha="right")
    arrow(ax_n, X[6], X[5], TEAL, label="d₂", at=0.25, offset=(0.02, 0.08), ha="left")
    an = 0.5 * np.cross(d1, d2)
    centre = 0.25 * sum(face)
    tip = centre + 0.62 * an / np.linalg.norm(an)
    arrow(ax_n, centre, tip, MAGENTA, lw=1.8)
    pt = p2(tip)
    ax_n.text(pt[0] + 0.04, pt[1] + 0.05, "A n = ½ d₁ × d₂", ha="left", va="bottom", fontsize=10, zorder=6)
    labels(ax_n, (5, 6, 7, 8))

    for ax, title in ((ax_v, "signed volume: four triangles per face"),
                      (ax_n, "interface normal and area: the diagonals")):
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title(title, fontsize=10)
        ax.autoscale_view()
    for ax in (ax_v, ax_n):
        ax.set_xlim(-0.75, 1.55)
        ax.set_ylim(-0.62, 1.12)
    fig.subplots_adjust(wspace=0.02)
    out = sys.argv[1]
    fig.savefig(out, format="svg", bbox_inches="tight", metadata={"Date": None})
    with open(out) as f:                         # matplotlib ends many path lines with a blank: drop them
        lines = [line.rstrip() for line in f]
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    if len(sys.argv) > 2:
        fig.savefig(sys.argv[2], format="png", dpi=110, bbox_inches="tight", facecolor="white")
    print("%s: %s (%.1f kB); A n = %s, points along +i: %s" % (NAME, out, os.path.getsize(out) / 1024.0,
                                                               np.round(an, 4), bool(an[0] > 0)))


if __name__ == "__main__":
    main()
