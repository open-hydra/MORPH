"""Draws start-obtuse.svg: the start's extension at an end where the propellant's wedge is wider than 90 degrees.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/start-obtuse.py build docs/theory/regression/images/start-obtuse.svg

An optional third argument names a directory for PNG previews. The script compiles start-obtuse.f90, next to it,
against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory and
plots what it wrote: the start (Morph_Regression_Init, M = 16, h = 1/32 m) on a notch in the propellant above the
plane y = 0, the wall from (3/8, 0) up to (0, 1/2) and down to (-3/8, 0), every segment burning; at both ends the
propellant's wedge between the flank and the plane is 126.87 degrees. Left: phi0 above the plane on the active
blocks, in units of h, the wall, the plane and the frame of the right panel. Right: the right end and its wedge (the
arc); the extension the start builds, along the plane's normal out, and the line of the end segment; the lines
phi0 = -4 h, -8 h and -12 h of the start, and the lines at the same distances from the wall extended on the lines
of its end segments, which the script computes from the wall's vertices; the two lines of 8 h meet the plane at the
two dots. The
script stops if the run does not give the numbers of the caption (10 burning segments, two extensions straight down
from the ends, phi0 = -13/32 at (3/4, 5/32) where the flank's line is 63/160 away, the lines of 8 h meeting the plane
8 h and 10 h from the end). Needs gfortran, numpy and matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "start-obtuse",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Arc  # noqa: E402
from matplotlib.text import Text  # noqa: E402

NAME = "start-obtuse"
HERE = os.path.dirname(os.path.abspath(__file__))
MAGENTA, GREY, AMBER, TEAL, INK = "#db2777", "#8c8c8c", "#f59e0b", "#14b8a6", "#1f2937"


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


def save(fig, out, preview):
    """The SVG; with a preview directory, NAME.png (white) and NAME-dark.png (the dark scheme, simulated) there."""
    fig.savefig(out, format="svg", bbox_inches="tight", metadata={"Date": None}, dpi=150)
    if preview:
        os.makedirs(preview, exist_ok=True)
        fig.savefig(os.path.join(preview, NAME + ".png"), dpi=110, bbox_inches="tight", facecolor="white")
        for t in fig.findobj(Text):
            t.set_color("#e3e5ea")
        fig.savefig(os.path.join(preview, NAME + "-dark.png"), dpi=110, bbox_inches="tight", facecolor="#1e2029")


def dist_seg(px, py, a, b, ray):
    """The distance of the points (px, py) from the segment a -> b; with ray, from the half line from a through b."""
    ab = b - a
    t = ((px - a[0]) * ab[0] + (py - a[1]) * ab[1]) / (ab @ ab)
    t = np.clip(t, 0.0, None if ray else 1.0)
    return np.hypot(px - (a[0] + t * ab[0]), py - (a[1] + t * ab[1]))


def dist_line(px, py, wx):
    """The distance from the wall extended, at both ends, on the line of its end segment."""
    d = np.full(np.shape(px), np.inf)
    for k in range(wx.shape[1] - 1):
        d = np.minimum(d, dist_seg(px, py, wx[:, k], wx[:, k + 1], False))
    d = np.minimum(d, dist_seg(px, py, wx[:, 1], wx[:, 0], True))
    return np.minimum(d, dist_seg(px, py, wx[:, -2], wx[:, -1], True))


def on_plane(xs, v, level):
    """Where the values v along the plane's nodes xs cross level, to the right of the end: linear between two nodes."""
    k = np.nonzero((v[:-1] - level) * (v[1:] - level) <= 0.0)[0]
    need(len(k) > 0, "a line of the figure meets the plane")
    k = k[-1]
    return xs[k] + (xs[k + 1] - xs[k]) * (level - v[k]) / (v[k + 1] - v[k])


def main():
    build, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    preview = sys.argv[3] if len(sys.argv) > 3 else None
    d = run(build)
    g = d["grid"][0]
    nbn, nblk, h, x0 = int(g[0]), (int(g[1]), int(g[2])), g[3], (g[4], g[5])
    nx, ny = nblk[0] * nbn, nblk[1] * nbn
    xs, ys = x0[0] + h * np.arange(nx), x0[1] + h * np.arange(ny)
    ext = [x0[0] - 0.5 * h, x0[0] + (nx - 0.5) * h, x0[1] - 0.5 * h, x0[1] + (ny - 0.5) * h]
    wx = d["wall_x"]
    xf, sf = d["frontE_x"], d["frontE_seg"].astype(int) - 1
    ns0, nwall = d["front0_seg"].shape[1], wx.shape[1]
    phi = d["phi0"]
    end, flank = wx[:, 0], wx[:, 0] - wx[:, 1]
    far = [s[0] if s[0] >= nwall else s[1] for s in sf[:, ns0:].T]   # the vertices the extensions add
    need(ns0 == 10 and sf.shape[1] == 12, "10 burning segments, two extensions")
    need(sorted(xf[0, far]) == [-0.375, 0.375] and max(xf[1, far]) < ys[0], "extensions straight down, beyond the grid")
    cos = flank @ np.array([1.0, 0.0]) / np.hypot(*flank)
    need(abs(np.degrees(np.arccos(-cos)) - 126.87) < 0.005, "a wedge of 126.87 degrees")
    i, j = int(round((0.75 - x0[0]) / h)), int(round((0.15625 - x0[1]) / h))
    need(phi[i, j] == -0.40625, "phi0 = -13/32 at (3/4, 5/32)")
    need(abs(dist_line(0.75, 0.15625, wx) - 63.0 / 160.0) < 1e-15, "the flank's line 63/160 from (3/4, 5/32)")
    j0 = int(round((0.0 - x0[1]) / h))                         # the row of nodes on the plane
    right = xs > end[0]
    px, py = np.meshgrid(xs, ys, indexing="ij")
    line = dist_line(px, py, wx)
    met = on_plane(xs[right], -phi[right, j0], 8.0 * h), on_plane(xs[right], line[right, j0], 8.0 * h)
    need(abs(met[0] - end[0] - 8.0 * h) < 1e-12 and abs(met[1] - end[0] - 10.0 * h) < 1e-12,
         "the lines of 8 h meet the plane 8 h and 10 h from the end")
    solid = np.isfinite(phi) & (phi < 0.0) & (py >= 0.0)       # the propellant's nodes in the band
    vmax = 16.0
    levels = [-12.0, -8.0, -4.0]
    cmap = LinearSegmentedColormap.from_list("band", plt.get_cmap("RdBu_r")(np.linspace(0.14, 0.86, 256)))
    halo = [pe.Stroke(linewidth=2.3, foreground="white"), pe.Normal()]      # dark lines on either page scheme
    shown = np.where(py >= 0.0, phi, np.nan)                                 # phi0 above the plane

    fig = plt.figure(figsize=(6.75, 2.85))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.36, 1.0], wspace=0.2, left=0.06, right=0.9, top=0.97, bottom=0.38)
    axa, axb = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    for ax in (axa, axb):
        ax.set_anchor("S")
        im = ax.imshow(np.ma.masked_invalid(shown.T / h), origin="lower", extent=ext, cmap=cmap,
                       vmin=-vmax, vmax=vmax, interpolation="nearest", rasterized=True)
        ax.plot([-2.0, 2.0], [0.0, 0.0], color=TEAL, lw=0.9, ls="-.")
        ax.add_collection(LineCollection([xf[:, s].T for s in sf[:, :ns0].T], colors=MAGENTA, linewidths=1.3))
        for s in sf[:, ns0:].T:
            ax.plot(xf[0, s], xf[1, s], color=MAGENTA, lw=1.1, ls=(0, (4, 2)))
        ax.set_aspect("equal")
        ax.set_xlabel("x (m)")

    # left: the notch, phi0 on the active blocks
    axa.plot([0.2, 0.95, 0.95, 0.2, 0.2], [-0.12, -0.12, 0.5, 0.5, -0.12], color=GREY, lw=0.8)
    axa.set_xlim(ext[0], ext[1])
    axa.set_ylim(-0.14, 0.8)
    axa.set_xticks([-1, -0.5, 0, 0.5])
    axa.set_yticks([0, 0.5])
    axa.set_ylabel("y (m)")

    # right: the right end; the start's lines of equal phi0 and those of the wall extended on its end segment's line
    unit = flank / np.hypot(*flank)
    axb.plot([end[0], end[0] + 0.14 * unit[0]], [end[1], end[1] + 0.14 * unit[1]], color=GREY, lw=1.0, ls=":")
    axb.add_patch(Arc(end, 0.1, 0.1, theta1=0.0, theta2=np.degrees(np.arccos(-cos)), color=GREY, lw=0.9))
    axb.contour(xs, ys, np.where(solid, line, np.nan).T / h, levels=[4.0, 8.0, 12.0], colors=AMBER,
                linewidths=1.1, linestyles=[(0, (3, 2))])
    cs = axb.contour(xs, ys, np.where(solid, phi, np.nan).T / h, levels=levels, colors=INK, linewidths=0.9,
                     linestyles="solid")
    cs.set_path_effects(halo)
    axb.plot(met[0], 0.0, "o", ms=4.0, mfc=INK, mec="white", mew=0.6)
    axb.plot(met[1], 0.0, "o", ms=4.0, mfc=AMBER, mec="white", mew=0.6)
    axb.annotate("8 h", (met[0], 0.0), xytext=(-7, -13), textcoords="offset points", ha="center", fontsize=9)
    axb.annotate("10 h", (met[1], 0.0), xytext=(10, -13), textcoords="offset points", ha="center", fontsize=9)
    axb.set_xlim(0.2, 0.95)
    axb.set_ylim(-0.12, 0.5)
    axb.set_xticks([0.25, 0.5, 0.75])
    axb.set_yticks([0, 0.25, 0.5])
    cb = fig.colorbar(im, cax=axb.inset_axes([1.04, 0.0, 0.045, 1.0]), ticks=np.arange(-vmax, vmax + 1, 8))
    cb.set_label("φ0 / h")
    cb.outline.set_edgecolor(GREY)
    handles = [Line2D([], [], color=MAGENTA, lw=1.3, label="wall, every segment burning"),
               Line2D([], [], color=MAGENTA, lw=1.1, ls=(0, (4, 2)), label="extension, the plane's normal out"),
               Line2D([], [], color=TEAL, lw=0.9, ls="-.", label="plane y = 0"),
               Line2D([], [], color=GREY, lw=1.0, ls=":", label="line of the end segment"),
               Line2D([], [], color=INK, lw=0.9, path_effects=halo, label="φ0 = −4 h, −8 h, −12 h"),
               Line2D([], [], color=AMBER, lw=1.1, ls=(0, (3, 2)), label="the same, the wall extended on that line")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.48, 0.0),
               fontsize=9, handlelength=2.2, columnspacing=1.2)
    save(fig, out, preview)


if __name__ == "__main__":
    main()
