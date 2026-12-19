"""Draws docs/theory/images/quality-minima.svg: the two minima of the quality check, step after step, as a receding
face with a bump is run on until MORPH refuses a step.

    python3 docs/theory/images/quality-minima.py build bin/MORPH docs/theory/images/quality-minima.svg [preview.png]

Arguments: a build directory of MORPH (its modules/, src/lib/libMORPHL.a and lib/ORION/src/fortran/lib/libORION.a),
the driver, the SVG to write, and optionally a PNG preview on white. In a temporary directory the script

1. compiles quality-minima.f90, next to it, against the build: for every mesh file named on its command line it
   writes, per block, the smallest signed cell volume and the smallest corner Jacobian that Morph_Quality_Check
   returns, the check Morph_Update runs after every step;
2. runs the driver, at one thread, on the mesh of test/driver/multiblock/generate.py with two of the driver's test
   inputs, input-nodeshift-bump-line.ini (interior = line) and input-nodeshift-bump.ini (interior = smooth), each with
   steps = 60 in place of 20 and a snapshot of every step (out-diter = 1, which the smoothed input already has);
   nothing else changes, and each run goes on until MORPH refuses a step;
3. runs the program on the mesh as read and on every snapshot, and plots block 1's two minima against the step; the
   other blocks do not move.

The steps of the test runs are shaded. The refused step writes no mesh: a dotted line marks it, with the status the
driver's log gives. The numbers of the caption are printed. Needs gfortran, numpy and matplotlib.
"""
import glob
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
NAME = "quality-minima"
GREY, MAGENTA, BLUE = "#8c8c8c", "#db2777", "#3b82f6"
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

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
CASES = os.path.join(REPO, "test", "driver", "multiblock")
STEPS, TEST_STEPS = 60, 20
#: (input of the driver tests, label, colour)
RUNS = [("input-nodeshift-bump-line.ini", "interior = line", BLUE),
        ("input-nodeshift-bump.ini", "interior = smooth", MAGENTA)]


def compile_program(build, work):
    exe = os.path.join(work, "quality-minima")
    subprocess.run(["gfortran", "-O2", "-fopenmp", "-I" + os.path.join(build, "modules"),
                    os.path.join(HERE, "quality-minima.f90"),
                    os.path.join(build, "src", "lib", "libMORPHL.a"),
                    os.path.join(build, "lib", "ORION", "src", "fortran", "lib", "libORION.a"),
                    "-o", exe], check=True, cwd=work)
    return exe


def run_driver(morph, ini, work):
    """The driver on the test mesh with the test input, steps = 60 and a snapshot of every step; its log."""
    os.makedirs(work)
    subprocess.run([sys.executable, os.path.join(CASES, "generate.py"), os.path.join("INPUT", "mesh.p3d")],
                   check=True, cwd=work, stdout=subprocess.DEVNULL)
    with open(os.path.join(CASES, ini)) as f:
        text = f.read()
    text, n = re.subn(r"(?m)^steps\s*=\s*%d\s*$" % TEST_STEPS, "steps = %d" % STEPS, text)
    assert n == 1, "steps = %d not found in %s" % (TEST_STEPS, ini)
    if not re.search(r"(?m)^out-diter\s*=", text):
        text = re.sub(r"(?m)^(gcl-log\s*=.*)$", r"\1\nout-diter   = 1", text, count=1)
    assert re.search(r"(?m)^out-diter\s*=\s*1\s*$", text), "out-diter = 1 missing in the input of " + ini
    with open(os.path.join(work, "input.ini"), "w") as f:
        f.write(text)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    with open(os.path.join(work, "run.log"), "w") as log:
        rc = subprocess.run([morph], cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    with open(os.path.join(work, "run.log")) as f:
        return rc, f.read()


def minima(exe, work):
    """[(step, min_vol, min_jac, status)] of block 1: the mesh as read, then every snapshot (and the final mesh)."""
    files = [(0, os.path.join(work, "INPUT", "mesh.p3d"))]
    for path in glob.glob(os.path.join(work, "OUTPUT", "mesh_*.p3d")):
        files.append((int(re.search(r"mesh_(\d+)\.p3d$", path).group(1)), path))
    final = os.path.join(work, "OUTPUT", "mesh.p3d")
    if os.path.exists(final):
        files.append((STEPS, final))
    files.sort()
    out = subprocess.run([exe] + [p for _, p in files], check=True, capture_output=True, text=True,
                         env=dict(os.environ, OMP_NUM_THREADS="1")).stdout
    rows = {}
    for line in out.splitlines():
        path, block, vol, jac, code = line.rsplit(None, 4)
        if int(block) == 1:
            rows[path] = (float(vol), float(jac), int(code))
    return [(s,) + rows[p] for s, p in files]


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    build, morph, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
    png = sys.argv[4] if len(sys.argv) > 4 else None
    tmp = tempfile.mkdtemp(prefix="quality-minima-")
    try:
        exe = compile_program(build, tmp)
        results = []
        for ini, label, colour in RUNS:
            rc, log = run_driver(morph, ini, os.path.join(tmp, ini[:-4]))
            m = re.search(r"\[ERROR\].*", log)
            refusal = m.group(0) if m else None
            data = np.array(minima(exe, os.path.join(tmp, ini[:-4])))
            last = int(data[-1, 0])
            refused = last + 1 if refusal else None
            print("%s: exit status %d, %d steps taken; %s" % (ini, rc, last, refusal or "no refusal"))
            print("    as read: min volume %.4g, min corner Jacobian %.4g m^3" % (data[0, 1], data[0, 2]))
            print("    step %d: min volume %.4g, min corner Jacobian %.4g m^3" % (TEST_STEPS, data[TEST_STEPS, 1],
                                                                              data[TEST_STEPS, 2]))
            print("    step %d (the last taken): min volume %.4g (%.0f%% of as read), min corner Jacobian %.4g m^3"
                  % (last, data[-1, 1], 100.0 * data[-1, 1] / data[0, 1], data[-1, 2]))
            results.append((label, colour, data, refused, refusal))
    finally:
        shutil.rmtree(tmp)

    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    ax.axvspan(0, TEST_STEPS, color=GREY, alpha=0.14, lw=0)
    ax.text(TEST_STEPS / 2.0, 6.75, "the %d steps of the driver tests" % TEST_STEPS, ha="center", va="bottom",
            fontsize=9)
    for n, (label, colour, data, refused, refusal) in enumerate(results):
        ax.plot(data[:, 0], 1.0e5 * data[:, 2], "-", color=colour, lw=1.8,
                label="smallest corner Jacobian, " + label)
        ax.plot(data[:, 0], 1.0e5 * data[:, 1], "--", color=colour, lw=1.4,
                label="smallest signed volume, " + label)
        if refused:
            status = re.search(r"status (\d+)", refusal).group(1)
            why = "mesh tangled" if "tangled" in refusal else ("line consumed" if "consumes" in refusal
                                                                else refusal)
            ax.axvline(refused, color=colour, lw=1.0, ls=(0, (1, 2)))
            right = refused == max(r[3] or 0 for r in results)      # the later refusal: its label to the right
            ax.text(refused + (0.6 if right else -0.6), 6.9, "step %d refused:\n%s (status %s)" % (refused, why, status),
                    ha="left" if right else "right", va="top", fontsize=9)
    ax.set_xlim(0, 50)
    ax.set_ylim(0.0, 7.2)
    ax.set_xlabel("step")
    ax.set_ylabel("smallest in block 1 (10⁻⁵ m³)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.04),
               fontsize=9, columnspacing=2.0, handlelength=2.6)
    fig.subplots_adjust(bottom=0.3)
    fig.savefig(out, format="svg", bbox_inches="tight", metadata={"Date": None})
    with open(out) as f:                         # matplotlib ends many path lines with a blank: drop them
        lines = [line.rstrip() for line in f]
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    if png:
        fig.savefig(png, format="png", dpi=110, bbox_inches="tight", facecolor="white")
    print("%s: %s (%.1f kB)" % (NAME, out, os.path.getsize(out) / 1024.0))


if __name__ == "__main__":
    main()
