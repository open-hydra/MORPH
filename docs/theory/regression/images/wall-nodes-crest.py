"""Draws wall-nodes-crest.svg: the crest rule at a right-angled edge of the solid, in one step of the wall nodes.

    python3 docs/theory/regression/images/wall-nodes-crest.py <build> <out.svg> [preview.png]

<build> is a build directory of MORPH (build, as CMake made it): the script compiles wall-nodes-crest.f90, next to
it, against its modules and libraries (libMORPHL.a, libORION.a), runs it in a temporary directory and draws what it
wrote: the corner chain of the unit test (test/unit/test_morph_ls_nodes.f90, subroutine corner) on phi of a convex
corner of the solid burnt by the stroke 0.3h, and one Morph_LS_Nodes_Step. Drawn from the run: the nodes before and
after the step, the anchor's K (its kp after the step), the zero level of the bicubic the nodes read
(Morph_LS_Fill_Eval), the nodes' places after stage 1 (the public kernel Morph_LS_Nodes_Newton, 5 steps, as stage 1
takes them; nothing is capped or missing in this step). The windows and their lines are taken by the page's rule
(docs/theory/regression/wall-nodes.md, "The crests") from those places and K; the script stops unless their
directions are the anchor's d0 after the step and their crossing is the anchor's place after the step, the step
counts the anchor crossed, and the nodes within 3h of it lie on the lines. From a checkout and a build:

    python3 docs/theory/regression/images/wall-nodes-crest.py build docs/theory/regression/images/wall-nodes-crest.svg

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
    "svg.hashsalt": "wall-nodes-crest",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Circle, Rectangle, Wedge  # noqa: E402

MAGENTA = "#db2777"
ROSE = "#f472b6"
GREY = "#8c8c8c"
BLUE = "#3b82f6"
AMBER = "#f59e0b"
TEAL = "#14b8a6"
XC, YC = -0.2421875, 0.1171875          # the corner before the step, as the program
RIN, ROUT = 3.0, 8.0                    # the window, in h


def run(build):
    """Compile and run wall-nodes-crest.f90 in a temporary directory; the text it wrote."""
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "wall-nodes-crest.f90")
    build = os.path.abspath(build)
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, "crest")
        subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(build, "modules"), src,
                        os.path.join(build, "src", "lib", "libMORPHL.a"),
                        os.path.join(build, "lib", "ORION", "src", "fortran", "lib", "libORION.a"), "-o", exe],
                       check=True, capture_output=True, cwd=tmp)
        subprocess.run([exe], check=True, capture_output=True, cwd=tmp, env=dict(os.environ, OMP_NUM_THREADS="1"))
        with open(os.path.join(tmp, "crest.txt")) as f:
            return f.read()


def parse(text):
    """Every length in h, from the corner before the step."""
    r = {"old": [], "y": [], "new": [], "anchor": [], "bic": []}
    for line in text.splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "HT":
            h, t, ja = float(p[1]), float(p[2]), int(p[3])
        elif p[0] == "COUNT":
            r["count"] = dict(zip(("missing", "capped", "consumed", "merged", "passed", "crossed", "uncrossed", "lost",
                                   "tips", "walked", "stopped"),
                                  map(int, p[1:])))
        elif p[0] == "NODE":
            v = [float(q) for q in p[2:8]]
            r["old"].append(v[0:2])
            r["y"].append(v[2:4])
            r["new"].append(v[4:6])
            r["anchor"].append(p[8] == "T")
        elif p[0] == "KP":
            r["kp"] = [float(q) for q in p[1:3]]
        elif p[0] == "D0":
            r["d0"] = np.array([float(q) for q in p[1:5]])
        elif p[0] == "BEND":
            r["bend"] = [q == "T" for q in p[1:3]]
        elif p[0] == "BIC":
            r["bic"].append([float(q) for q in p[1:5]])
    o = np.array([XC, YC])
    for k in ("old", "y", "new"):
        r[k] = (np.array(r[k]) - o) / h
    r["kp"] = (np.array(r["kp"]) - o) / h
    b = np.array(r["bic"])
    n = int(round(np.sqrt(len(b))))
    b = b.reshape(n, n, 4)
    r["bic"] = ((b[:, :, 0] - XC) / h, (b[:, :, 1] - YC) / h, np.ma.masked_where(b[:, :, 3] != 0, b[:, :, 2] / h))
    r["t"], r["ja"] = t / h, ja - 1
    return r


def pdir(p):
    """The mean and the unit principal direction of the points p, as the page defines them."""
    c = p.mean(axis=0)
    e = p - c
    sxx, sxy, syy = (e[:, 0] * e[:, 0]).sum(), (e[:, 0] * e[:, 1]).sum(), (e[:, 1] * e[:, 1]).sum()
    hd = 0.5 * (sxx - syy)
    lam = 0.5 * (sxx + syy) + np.sqrt(hd * hd + sxy * sxy)
    v1, v2 = np.array([sxy, lam - sxx]), np.array([lam - syy, sxy])
    v = v1 if v1 @ v1 >= v2 @ v2 else v2
    return c, v / np.sqrt(v @ v)


def windows(r):
    """The window of each side of the anchor (rule 8, no bend, the far ends open ends): walking from the anchor, the
    nodes with 3h <= |Y - K| <= 8h, the walk ending at the first beyond 8h or at the span's other end."""
    ja, y, k = r["ja"], r["y"], r["kp"]
    out = []
    for sgn, kend in ((-1, 0), (1, len(y) - 1)):
        w = []
        j = ja + sgn
        while j != kend:
            d = np.hypot(*(y[j] - k))
            if d > ROUT:
                break
            if d >= RIN:
                w.append(j)
            j += sgn
        out.append(w)
    return out


def check(r, win, lines, xc):
    ja = r["ja"]
    ok = r["count"]["crossed"] == 1 and r["count"]["uncrossed"] == 0
    ok = ok and all(r["count"][k] == 0
                    for k in ("missing", "capped", "consumed", "merged", "passed", "lost", "tips", "walked", "stopped"))
    ok = ok and not any(r["bend"]) and all(len(w) >= 2 for w in win)
    for e, (c, d) in enumerate(lines):
        p = r["y"][win[e]]
        s = (p - c) @ d
        ok = ok and s.max() - s.min() >= RIN                          # the least-squares line
        d0 = r["d0"][2 * e:2 * e + 2]
        ok = ok and abs(abs(d @ d0) - 1.0) < 1e-14
    ok = ok and np.hypot(*(r["new"][ja] - xc)) < 1e-12 and np.hypot(*(xc - r["kp"])) <= RIN
    ok = ok and np.hypot(*(xc - [r["t"], -r["t"]])) < 1e-12                 # X: the burnt corner
    ok = ok and r["kp"][0] > xc[0] and r["kp"][1] < xc[1]                    # K inside the solid
    near = [j for j in range(len(r["new"])) if j != ja and np.hypot(*(r["new"][j] - xc)) < RIN]
    for j in near:
        c, d = lines[0] if j < ja else lines[1]
        q = r["new"][j] - c
        ok = ok and abs(q[0] * d[1] - q[1] * d[0]) < 1e-12
    if not ok:
        sys.exit("the run does not give what the caption states")
    return near


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    r = parse(run(sys.argv[1]))
    win = windows(r)
    lines = [pdir(r["y"][w]) for w in win]
    (c1, t1), (c2, t2) = lines
    det = t2[0] * t1[1] - t1[0] * t2[1]
    s1 = (t2[0] * (c2 - c1)[1] - (c2 - c1)[0] * t2[1]) / det
    xc = c1 + s1 * t1
    near = check(r, win, lines, xc)
    ja, k = r["ja"], r["kp"]
    bx, by, bv = r["bic"]

    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.9), gridspec_kw={"width_ratios": [1.0, 1.0]})
    for ax, box in ((axs[0], (-1.4, 9.4, -9.4, 1.4)), (axs[1], (xc[0] - 0.7, xc[0] + 1.5, xc[1] - 1.5, xc[1] + 0.7))):
        x0, x1, y0, y1 = box
        zoom = ax is axs[1]
        if not zoom:
            ax.add_patch(Wedge(k, ROUT, 0, 360, width=ROUT - RIN, facecolor=BLUE, alpha=0.07, lw=0))
            ax.add_patch(Circle(xc, RIN, facecolor="none", edgecolor=TEAL, lw=0.9, ls=(0, (3, 2))))
            ax.text(k[0] + 5.5 / np.sqrt(2), k[1] - 5.5 / np.sqrt(2), "3h to 8h\nfrom K", fontsize=8.5,
                    ha="center", va="center")
        ax.plot(r["old"][:, 0], r["old"][:, 1], "--", color=GREY, lw=0.9, zorder=2)
        ax.plot(r["old"][:, 0], r["old"][:, 1], "o", ms=4, mfc="none", mec=GREY, mew=0.9, zorder=2)
        ax.contour(bx, by, bv, levels=[0.0], colors=GREY, linewidths=1.0, zorder=2)
        for e, (c, d) in enumerate(lines):
            far = r["y"][win[e]] - xc
            s = far @ d
            a, b = min(s.min(), 0.0) - 0.6, max(s.max(), 0.0) + 0.6
            ax.plot([xc[0] + a * d[0], xc[0] + b * d[0]], [xc[1] + a * d[1], xc[1] + b * d[1]], color=BLUE, lw=1.2,
                    zorder=3)
            ax.plot(r["y"][win[e], 0], r["y"][win[e], 1], "s", ms=5.5, color=BLUE, mew=0, zorder=4)
        ax.plot(r["new"][:, 0], r["new"][:, 1], "-", color=MAGENTA, lw=1.0, zorder=5)
        ax.plot(r["new"][:, 0], r["new"][:, 1], "o", ms=3.6, color=MAGENTA, mew=0, zorder=6)
        ax.plot(r["new"][near, 0], r["new"][near, 1], "o", ms=8, mfc="none", mec=TEAL, mew=1.3, zorder=6)
        ax.plot(*xc, "D", ms=8, mfc="none", mec=MAGENTA, mew=1.5, zorder=7)
        ax.plot(*k, "^", ms=6, color=AMBER, mew=0, zorder=7)
        if zoom:
            for p, q, col in ((r["old"][ja], k, AMBER), (k, xc, MAGENTA)):
                ax.annotate("", xy=q, xytext=p, zorder=6,
                            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, shrinkA=5, shrinkB=5,
                                            mutation_scale=9))
            ax.text(k[0] + 0.07, k[1] - 0.1, "K", ha="left", va="top", fontsize=9)
            ax.text(xc[0] - 0.1, xc[1] - 0.1, "X", ha="right", va="top", fontsize=9)
            ax.plot([x1 - 0.65, x1 - 0.15], [y0 + 0.15, y0 + 0.15], color=GREY, lw=1.4)
            ax.text(x1 - 0.4, y0 + 0.22, "h/2", ha="center", va="bottom", fontsize=8.5)
        else:
            ax.add_patch(Rectangle((xc[0] - 0.7, xc[1] - 1.5), 2.2, 2.2, facecolor="none", edgecolor=GREY, lw=0.8))
            ax.plot([6.4, 8.4], [-8.9, -8.9], color=GREY, lw=1.4)
            ax.text(7.4, -8.75, "2h", ha="center", va="bottom", fontsize=8.5)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_aspect("equal")
        ax.axis("off")
    handles = [Line2D([], [], color=GREY, marker="o", ms=4, mfc="none", mew=0.9, ls="--", lw=0.9,
                      label="nodes before the step"),
               Line2D([], [], color=GREY, lw=1.0, label="zero level of the bicubic after it"),
               Line2D([], [], color=BLUE, marker="s", ms=5.5, mew=0, lw=1.2, label="windows and their lines"),
               Line2D([], [], color=AMBER, marker="^", ms=6, mew=0, lw=0,
                      label="K, the anchor's Newton place, kept as kp"),
               Line2D([], [], color=MAGENTA, marker="o", ms=3.6, mew=0, lw=1.0, label="nodes after the step"),
               Line2D([], [], color=MAGENTA, marker="D", ms=8, mfc="none", mew=1.5, lw=0,
                      label="X, the crossing: the anchor"),
               Line2D([], [], color=TEAL, marker="o", ms=8, mfc="none", mew=1.3, ls=(0, (3, 2)), lw=0.9,
                      label="within 3h of X: on the lines")]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.08))
    fig.subplots_adjust(wspace=0.06, bottom=0.08, top=0.98)
    fig.savefig(sys.argv[2], format="svg", bbox_inches="tight", metadata={"Date": None})
    if len(sys.argv) > 3:
        fig.savefig(sys.argv[3], dpi=110, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
