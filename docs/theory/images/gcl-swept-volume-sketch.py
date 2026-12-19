"""Draws docs/theory/images/gcl-swept-volume-sketch.svg: a sketch of the region one face of a cell sweeps in a step.

    python3 docs/theory/images/gcl-swept-volume-sketch.py docs/theory/images/gcl-swept-volume-sketch.svg [preview.png]

A sketch, not a result: one hexahedral cell, made up for the drawing, whose face i-high (N5, N6, N8, N7, as
Morph_GCL's FACE_NODE lists it) moves between t^n and t^{n+1}, and the closed surface of docs/theory/geometry/gcl.md
that bounds the volume it sweeps: the face at t^n, the face at t^{n+1} and, for each of its four edges (a, b), the
lateral quadrilateral (a^n, b^n, b^{n+1}, a^{n+1}) the edge sweeps. Every quadrilateral is split into four triangles
about its centroid, as quad_flux and swept_quad_volume split them: the split is drawn on the lateral quadrilateral of the
edge N5-N6, the others show their outline only; the node paths a^n -> a^{n+1} are
arrows. The
other corners of the cell do not move. The script also evaluates the page's formula as Morph_GCL does,
Delta V_f = (1/3) [Phi(f^{n+1}) - Phi(f^n) + sum_e Phi(Q_e)] with its global sign ORIENT = -1, and prints Delta V_f
of the moving face (positive: it moves outward) and the sum over the six faces beside the change of the cell's signed
volume (the four faces that share an edge with the moving one sweep a volume too).
The projection is orthographic, computed here; the polygons are drawn back to front. Needs numpy and matplotlib; it
reads no data and always gives the same bytes. A second argument writes a PNG preview on white.
"""
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")
NAME = "gcl-swept-volume-sketch"
GREY, MAGENTA, ROSE = "#8c8c8c", "#db2777", "#f472b6"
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

#: the corners N1..N8 at the index offsets (di, dj, dk) from (i-1, j-1, k-1) of the page's table, i along x, j along
#: y, k along z, each moved a little so that no face is planar
OFFSET = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
SHIFT = [(0.00, 0.00, 0.00), (0.03, -0.04, -0.02), (-0.04, -0.06, 0.04), (0.02, -0.02, 0.10),
         (0.06, 0.05, -0.05), (0.00, -0.03, -0.06), (0.10, -0.04, 0.03), (0.16, 0.06, 0.16)]
SIZE = np.array([1.0, 0.85, 0.75])
X_OLD = np.array([np.array(o) * SIZE + np.array(s) for o, s in zip(OFFSET, SHIFT)])   # X_OLD[n - 1] = N_n at t^n
#: the step: the four corners of the face i-high move out, each its own way; the others stay
MOVE = {5: (0.46, 0.02, -0.04), 6: (0.40, -0.04, 0.05), 8: (0.52, 0.05, 0.07), 7: (0.48, 0.04, -0.02)}
X_NEW = X_OLD.copy()
for n, dx in MOVE.items():
    X_NEW[n - 1] += np.array(dx)

FACE_NODE = [(1, 3, 4, 2), (5, 6, 8, 7), (1, 2, 6, 5), (3, 7, 8, 4), (1, 5, 7, 3), (2, 4, 8, 6)]
EDGES = [(1, 5), (2, 6), (3, 7), (4, 8), (1, 3), (2, 4), (5, 7), (6, 8), (1, 2), (3, 4), (5, 6), (7, 8)]
HIDDEN = 3          # N3: the corner the view hides, with its three edges
FACE = FACE_NODE[1]

AZ, EL = np.radians(-58.0), np.radians(30.0)
TOWARDS = np.array([np.cos(EL) * np.cos(AZ), np.cos(EL) * np.sin(AZ), np.sin(EL)])   # towards the viewer
RIGHT = np.array([-np.sin(AZ), np.cos(AZ), 0.0])
UP = np.array([-np.sin(EL) * np.cos(AZ), -np.sin(EL) * np.sin(AZ), np.cos(EL)])
SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def p2(x):
    """The orthographic projection of the points x[..., 3] on the drawing plane."""
    x = np.asarray(x, dtype=float)
    return np.stack([x @ RIGHT, x @ UP], axis=-1)


# ---- the page's formula, as Morph_GCL computes it
def tri_flux(p, q, r):
    return 0.5 * np.dot((p + q + r) / 3.0, np.cross(q - p, r - p))


def quad_flux(a, b, c, d):
    m = 0.25 * (a + b + c + d)
    return tri_flux(a, b, m) + tri_flux(b, c, m) + tri_flux(c, d, m) + tri_flux(d, a, m)


def swept_quad(a, b, c, d, n1, n2):
    return quad_flux(a, b, c, d) if n1 < n2 else -quad_flux(d, c, b, a)


def cell_volume(x):
    return -sum(quad_flux(*[x[n - 1] for n in f]) for f in FACE_NODE) / 3.0


def swept_volume(x_old, x_new, face):
    acc = quad_flux(*[x_new[n - 1] for n in face]) - quad_flux(*[x_old[n - 1] for n in face])
    for e in range(4):
        n1, n2 = face[e], face[(e + 1) % 4]
        acc += swept_quad(x_old[n1 - 1], x_old[n2 - 1], x_new[n2 - 1], x_new[n1 - 1], n1, n2)
    return -acc / 3.0


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    dv = [swept_volume(X_OLD, X_NEW, f) for f in FACE_NODE]
    print("Delta V_f of the face i-high %.15f; sum over the six faces %.15f; V^{n+1} - V^n %.15f"
          % (dv[1], sum(dv), cell_volume(X_NEW) - cell_volume(X_OLD)))

    fig, ax = plt.subplots(figsize=(5.0, 3.3))
    # the cell at t^n
    for a, b in EDGES:
        pa, pb = p2(X_OLD[a - 1]), p2(X_OLD[b - 1])
        ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color=GREY, lw=1.1, ls=(0, (3, 2.5)) if HIDDEN in (a, b) else "-",
                zorder=1)
    # the closed surface of the swept region: the face then, the face now, the four lateral quadrilaterals
    quads = [("old", [X_OLD[n - 1] for n in FACE]), ("new", [X_NEW[n - 1] for n in FACE])]
    for e in range(4):
        n1, n2 = FACE[e], FACE[(e + 1) % 4]
        kind = "shown" if (n1, n2) == (5, 6) else "lateral"
        quads.append((kind, [X_OLD[n1 - 1], X_OLD[n2 - 1], X_NEW[n2 - 1], X_NEW[n1 - 1]]))
    #: kind: (fill, its alpha, edge colour, edge width, split drawn)
    style = {"old": (GREY, 0.25, GREY, 1.2, False), "new": (MAGENTA, 0.25, MAGENTA, 1.6, False),
             "lateral": (ROSE, 0.08, ROSE, 0.9, False), "shown": (ROSE, 0.28, ROSE, 1.2, True)}
    for _, (kind, q) in sorted(((np.mean([v @ TOWARDS for v in it[1]]), it) for it in quads), key=lambda t: t[0]):
        fill, alpha, edge, lw, split = style[kind]
        ax.add_patch(Polygon(p2(q), closed=True, facecolor=fill, alpha=alpha, edgecolor="none", zorder=2))
        if split:                                # the four triangles about the centroid
            pm = p2(0.25 * sum(q))
            for v in q:
                pv = p2(v)
                ax.plot([pv[0], pm[0]], [pv[1], pm[1]], color=edge, lw=0.7, zorder=3)
            ax.plot(*pm, "o", color=edge, ms=3.5, zorder=3)
        ax.add_patch(Polygon(p2(q), closed=True, facecolor="none", edgecolor=edge, lw=lw, zorder=3))
    old = p2([X_OLD[n - 1] for n in FACE])      # the face at t^n, seen through the region in front of it
    ax.add_patch(Polygon(old, closed=True, facecolor="none", edgecolor=GREY, lw=1.2, ls=(0, (3, 2)), zorder=4))
    for n in FACE:                               # the node paths
        ax.add_patch(FancyArrowPatch(p2(X_OLD[n - 1]), p2(X_NEW[n - 1]), arrowstyle="-|>", mutation_scale=10,
                                     color=MAGENTA, lw=1.2, shrinkA=0, shrinkB=0, zorder=4))
    # labels
    def text(x3, s, dx=0.0, dy=0.0, **kw):
        p = p2(x3)
        ax.text(p[0] + dx, p[1] + dy, s, fontsize=10, zorder=6, **kw)
    old_c = 0.25 * sum(X_OLD[n - 1] for n in FACE)
    new_c = 0.25 * sum(X_NEW[n - 1] for n in FACE)
    def leader(x3, s, dxy, **kw):
        """A label at the 2-D offset dxy from the projected point x3, with a line to it."""
        p = p2(x3)
        q = p + np.array(dxy)
        ax.plot([p[0], q[0]], [p[1], q[1]], color=GREY, lw=0.8, zorder=5)
        ax.text(q[0], q[1], s, fontsize=10, zorder=6, **kw)
    front = 0.25 * (X_OLD[4] + X_OLD[5] + X_NEW[5] + X_NEW[4])    # the lateral quadrilateral of the edge N5-N6
    leader(old_c, "f at tⁿ", (-0.3, 0.62), ha="center", va="bottom")
    leader(new_c, " f at tⁿ⁺¹", (0.42, 0.05), ha="left", va="center")
    leader(front, "Qₑ", (0.08, -0.42), ha="center", va="top")
    for n, (dx, dy) in {1: (-0.12, -0.03), 2: (-0.12, 0.04), 4: (-0.03, 0.1)}.items():
        text(X_OLD[n - 1], ("N%d" % n).translate(SUB), dx=dx, dy=dy, ha="center", va="center")
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.autoscale_view()
    out = sys.argv[1]
    fig.savefig(out, format="svg", bbox_inches="tight", metadata={"Date": None})
    with open(out) as f:                         # matplotlib ends many path lines with a blank: drop them
        lines = [line.rstrip() for line in f]
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    if len(sys.argv) > 2:
        fig.savefig(sys.argv[2], format="png", dpi=110, bbox_inches="tight", facecolor="white")
    print("%s: %s (%.1f kB)" % (NAME, out, os.path.getsize(out) / 1024.0))


if __name__ == "__main__":
    main()
