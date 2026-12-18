"""Draws startup-inert.svg: the inert field phiI of the casing and the head-end plane, and the fluid region that psi
gives, at the start of the regression on a grain in its casing.

From the root of a checkout whose library is built in build:

    python3 docs/theory/regression/images/startup-inert.py build docs/theory/regression/images/startup-inert.svg

An optional third argument names a directory for PNG previews. The script compiles startup-inert.f90, next to it,
against the build (gfortran, the build's modules, libMORPHL.a and libORION.a), runs it in a temporary directory and
plots what it wrote: the start (Morph_Regression_Init, h = 1/32 m, M = 64 so that every block is active and the fields
cover the grid) on a grain in the meridian plane (x, r), a central bore, a slot and a conical aft face, every wall
segment burning, its head end on the plane x = 0 and its casing the line r = 1 m. Left: phiI in units of h with its
levels every 8 h, its zero level, and the line where the body that gives it (Morph_LS_Inert_Value) changes from the
casing to the plane. Right: where psi = Morph_LS_Psi(phi, phiP0, phiI) > 0, the fluid, with the zero levels of psi,
phi and phiI. The script stops if the run does not give what the caption states (max(phiP0, phi) of the sign of phi
at every node). Needs gfortran, numpy and matplotlib.
"""
import os
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "svg.fonttype": "none",
    "svg.hashsalt": "startup-inert",
    "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none",
    "font.size": 10,
    "axes.edgecolor": "#8c8c8c", "xtick.color": "#8c8c8c", "ytick.color": "#8c8c8c",
    "grid.color": "#8c8c8c", "legend.edgecolor": "#8c8c8c",
})
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.text import Text  # noqa: E402

NAME = "startup-inert"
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


def main():
    build, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    preview = sys.argv[3] if len(sys.argv) > 3 else None
    d = run(build)
    nbn, nblk, h, x0, xs, ys, ext = grid(d)
    phi, phii, psi, body = d["phi"].T / h, d["phiI"].T / h, d["psi"].T / h, d["body"].T
    need(not np.isnan(phi).any(), "every block active")
    need(np.array_equal(np.maximum(d["phiP0"], d["phi"]) > 0, d["phi"] > 0), "max(phiP0, phi) of the sign of phi")
    need(set(np.unique(body)) == {1.0, 2.0}, "phiI given by the casing and by the plane")
    vmax = 32.0                  # the colour scale of phiI, in units of h

    fig = plt.figure(figsize=(6.4, 3.0))
    gs = fig.add_gridspec(1, 2, wspace=0.1, left=0.07, right=0.97, top=0.93, bottom=0.36)
    axa, axb = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    # left: phiI, its levels, its zero level, where the body that gives it changes
    im = axa.imshow(phii, origin="lower", extent=ext, cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                    interpolation="nearest", rasterized=True)
    axa.contour(xs, ys, phii, levels=[-8, 8, 16, 24, 32], colors=GREY, linewidths=0.6, linestyles="solid")
    axa.contour(xs, ys, body, levels=[1.5], colors=AMBER, linewidths=1.1, linestyles=[(0, (3, 2))])
    axa.contour(xs, ys, phii, levels=[0.0], colors=TEAL, linewidths=1.6)
    axa.set_title("φI, the casing and the plane", fontsize=10, pad=4)
    # right: the fluid, psi > 0, and the zero levels of psi, phi and phiI
    axb.contourf(xs, ys, psi, levels=[0.0, np.inf], colors=[ROSE], alpha=0.35)
    axb.contour(xs, ys, phii, levels=[0.0], colors=TEAL, linewidths=1.6)
    axb.contour(xs, ys, phi, levels=[0.0], colors=BLUE, linewidths=1.1, linestyles=[(0, (4, 2))])
    axb.contour(xs, ys, psi, levels=[0.0], colors=MAGENTA, linewidths=1.3)
    axb.set_title("ψ = min(max(φP0, φ), φI) > 0, the fluid", fontsize=10, pad=4)
    for ax in (axa, axb):
        ax.set_xlim(ext[0], ext[1])
        ax.set_ylim(ext[2], ext[3])
        ax.set_aspect("equal")
        ax.set_xticks([0, 0.5, 1, 1.5, 2])
        ax.set_yticks([0, 0.5, 1])
        ax.set_xlabel("x (m)")
    axa.set_ylabel("r (m)")
    axb.set_yticklabels([])
    cb = fig.colorbar(im, cax=axa.inset_axes([0.1, -0.5, 0.8, 0.06]), orientation="horizontal", extend="both",
                      ticks=np.arange(-vmax, vmax + 1, 16))
    cb.set_label("φI / h")
    cb.outline.set_edgecolor(GREY)
    handles = [Line2D([], [], color=TEAL, lw=1.6, label="zero level of φI"),
               Line2D([], [], color=AMBER, lw=1.1, ls=(0, (3, 2)), label="the nearest body changes"),
               Line2D([], [], color=BLUE, lw=1.1, ls=(0, (4, 2)), label="zero level of φ"),
               Line2D([], [], color=MAGENTA, lw=1.3, label="zero level of ψ"),
               Patch(fc=ROSE, alpha=0.35, ec="none", label="ψ > 0")]
    axb.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.36), ncol=2, frameon=False,
               fontsize=9, handlelength=2.0, columnspacing=1.0)
    save(fig, out, preview)


if __name__ == "__main__":
    main()
