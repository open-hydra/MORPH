#!/usr/bin/env python3
"""A mesh file of the MORPH driver replaces the previous one only when it is complete ([MORPH-IO] atomic-output).

    atomic_output.py <case-dir> <workdir> <MORPH>

On the three-block mesh of <case-dir> (generate.py), the translation law of input-translation.ini, each leg in a
folder of <workdir> of its own:

  snapshot     snapshots every step; the temporary name of the first one, OUTPUT/mesh_1.part.p3d, a directory and a
               previous OUTPUT/mesh_1.p3d there: the warning ' [WARNING] OUTPUT/mesh_1.p3d was not written (status N)'
               once, the run goes on to its end (exit 0), OUTPUT/mesh_1.p3d is the previous file, and the other
               snapshot and the mesh are those of the same run without the directory, byte for byte
  final        the temporary name of mesh-out, OUTPUT/mesh.part.p3d, a directory and a previous OUTPUT/mesh.p3d there:
               the mesh is the product of the run, so the warning for OUTPUT/mesh.p3d and exit status 1, the previous
               file kept, byte for byte
  in-place     atomic-output = false with both temporary names directories: every file is written in its place, no
               warning, the same bytes as with true and with nosync; in p3d, and in tecplot (the mesh of generate.py
               as Tecplot ASCII zones, mesh-out OUTPUT/mesh.tec)
  start        temporary files that a killed run left (mesh.part.p3d, mesh_7.part.p3d, mesh.p3d.part) and other files
               (other.part.p3d, meshes.txt), and a mesh-in that does not exist: the run stops on it at once (exit 1),
               the temporary files already removed, the others kept
  end          a long run of the static law: temporary files put there while it runs (mesh_9.part.p3d,
               mesh.p3d.part) are gone at its normal end, the others kept

One PASS or FAIL line per leg; exit status 1 when any fails.
"""
import os
import shutil
import subprocess
import sys
import time

CASE, WORK, EXE = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
PY = os.environ.get('PYTHON', sys.executable)
WARNING = ' [WARNING] %s was not written (status '


def ini(steps, law='translation', out_diter=0, mesh_in='INPUT/mesh.p3d', mode=None, fmt='p3d'):
    ext = '.p3d' if fmt == 'p3d' else '.tec'
    if fmt != 'p3d':
        mesh_in = mesh_in[:-len('.p3d')] + ext
    text = ['[MORPH-IO]', 'mesh-in     = ' + mesh_in, 'mesh-out    = OUTPUT/mesh' + ext, 'mesh-format = ' + fmt,
            'gcl-log     = OUTPUT/gcl.dat', 'shell-diter = 0', 'out-diter   = %d' % out_diter]
    if mode is not None:
        text.append('atomic-output = ' + mode)
    text += ['', '[MORPH-Time]', 'dt    = 1.0e-3', 'steps = %d' % steps, '', '[MORPH-Motion]', 'law = ' + law]
    if law == 'translation':
        text += ['vel = 0.75 -0.5 0.25', 'gcl-tolerance = 1.0e-10']
    return '\n'.join(text) + '\n'


def case(name, text):
    """A folder with the mesh of generate.py (INPUT/mesh.p3d, and INPUT/mesh.tec), input.ini and an empty OUTPUT/."""
    d = os.path.join(WORK, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, 'OUTPUT'))
    subprocess.check_call([PY, os.path.join(CASE, 'generate.py'), 'INPUT/mesh.p3d'], cwd=d, stdout=subprocess.DEVNULL)
    write_tec(os.path.join(d, 'INPUT', 'mesh.p3d'), os.path.join(d, 'INPUT', 'mesh.tec'))
    with open(os.path.join(d, 'input.ini'), 'w') as f:
        f.write(text)
    return d


def write_tec(p3d, tec):
    """The blocks of a PLOT3D ASCII mesh as Tecplot ASCII zones, the nodes in the order of the file (x, then y, z)."""
    with open(p3d) as f:
        tok = f.read().split()
    nb, pos = int(tok[0]), 1
    shape = [tuple(int(t) for t in tok[pos + 3 * b:pos + 3 * b + 3]) for b in range(nb)]
    pos += 3 * nb
    lines = ['VARIABLES = "x" "y" "z"']
    for b, (ni, nj, nk) in enumerate(shape):
        n = ni * nj * nk
        lines.append('ZONE T="block%d", I=%d, J=%d, K=%d, DATAPACKING=BLOCK' % (b + 1, ni, nj, nk))
        lines += tok[pos:pos + 3 * n]
        pos += 3 * n
    with open(tec, 'w') as f:
        f.write('\n'.join(lines) + '\n')


def run(d):
    env = dict(os.environ, OMP_NUM_THREADS='1')
    with open(os.path.join(d, 'run.log'), 'w') as out:
        rc = subprocess.call([EXE], cwd=d, stdout=out, stderr=subprocess.STDOUT, env=env)
    with open(os.path.join(d, 'run.log'), errors='replace') as f:
        return rc, f.read()


def read(path):
    with open(path, 'rb') as f:
        return f.read()


def outputs(d):
    """{name: bytes} of the mesh files in OUTPUT/."""
    out = os.path.join(d, 'OUTPUT')
    return {n: read(os.path.join(out, n)) for n in sorted(os.listdir(out))
            if n.startswith('mesh') and n.endswith(('.p3d', '.tec')) and os.path.isfile(os.path.join(out, n))}


def plant(d, names, text='left\n'):
    for n in names:
        with open(os.path.join(d, 'OUTPUT', n), 'w') as f:
            f.write(text)


def report(name, ok, detail):
    print('%s: %s  %s' % ('PASS' if ok else 'FAIL', name, detail))
    return 0 if ok else 1


def snapshot():
    r = case('snapshot-reference', ini(3, out_diter=1))
    rc_ref, _ = run(r)
    reference = outputs(r)
    d = case('snapshot', ini(3, out_diter=1))
    os.mkdir(os.path.join(d, 'OUTPUT', 'mesh_1.part.p3d'))
    plant(d, ['mesh_1.p3d'], 'previous\n')
    rc, log = run(d)
    warned, warnings = log.count(WARNING % 'OUTPUT/mesh_1.p3d'), log.count(' was not written (status ')
    got = outputs(d)
    kept = got.get('mesh_1.p3d') == b'previous\n'
    others = rc_ref == 0 and sorted(reference) == ['mesh.p3d', 'mesh_1.p3d', 'mesh_2.p3d'] and \
        all(got.get(n) == reference[n] for n in ('mesh_2.p3d', 'mesh.p3d'))
    ok = rc == 0 and warned == warnings == 1 and kept and others
    return report('snapshot', ok, 'exit %d, warning %d time(s) (%d in all), mesh_1.p3d %s, mesh_2.p3d and mesh.p3d %s' % (
        rc, warned, warnings, 'kept' if kept else 'CHANGED', 'those of the run without the directory' if others else
        'MISSING or DIFFERENT'))


def final():
    d = case('final', ini(3))
    os.mkdir(os.path.join(d, 'OUTPUT', 'mesh.part.p3d'))
    plant(d, ['mesh.p3d'], 'previous\n')
    rc, log = run(d)
    warned, warnings = log.count(WARNING % 'OUTPUT/mesh.p3d'), log.count(' was not written (status ')
    kept = read(os.path.join(d, 'OUTPUT', 'mesh.p3d')) == b'previous\n'
    ok = rc == 1 and warned == warnings == 1 and kept and 'MORPH: done' not in log
    return report('final', ok, 'exit %d, warning %d time(s) (%d in all), mesh.p3d %s' % (
        rc, warned, warnings, 'kept' if kept else 'CHANGED'))


def in_place(fmt):
    ext = '.p3d' if fmt == 'p3d' else '.tec'
    name = 'in-place' if fmt == 'p3d' else 'in-place-' + fmt
    got = {}
    for mode in ('false', 'true', 'nosync'):
        d = case(name + '-' + mode, ini(3, out_diter=1, mode=mode, fmt=fmt))
        if mode == 'false':
            for n in ('mesh_1.part', 'mesh.part'):
                os.mkdir(os.path.join(d, 'OUTPUT', n + ext))
        rc, log = run(d)
        got[mode] = (rc, log.count(' was not written (status '), outputs(d))
    rc, warned, files = got['false']
    complete = sorted(files) == ['mesh' + ext, 'mesh_1' + ext, 'mesh_2' + ext]
    same = complete and files == got['true'][2] == got['nosync'][2]
    ok = rc == 0 and warned == 0 and same and got['true'][0] == got['nosync'][0] == 0
    return report(name, ok, 'false: exit %d, %d warning(s), %d mesh files %s; true and nosync exit %d and %d' % (
        rc, warned, len(files), 'with the bytes of true and nosync' if same else 'MISSING or DIFFERENT',
        got['true'][0], got['nosync'][0]))


LEFT, KEPT = ['mesh.part.p3d', 'mesh_7.part.p3d', 'mesh.p3d.part'], ['other.part.p3d', 'meshes.txt']


def start():
    d = case('start', ini(3, mesh_in='INPUT/none.p3d'))
    plant(d, LEFT + KEPT)
    rc, log = run(d)
    left = [n for n in LEFT if os.path.exists(os.path.join(d, 'OUTPUT', n))]
    kept = [n for n in KEPT if os.path.exists(os.path.join(d, 'OUTPUT', n))]
    ok = rc == 1 and not left and kept == KEPT
    return report('start', ok, 'exit %d (mesh-in missing); %d of %d temporary files left (%s), %d of %d others kept' % (
        rc, len(left), len(LEFT), ' '.join(left) or '-', len(kept), len(KEPT)))


def end(steps):
    d = case('end', ini(steps, law='static'))
    plant(d, KEPT)
    log = os.path.join(d, 'OUTPUT', 'gcl.dat')
    env = dict(os.environ, OMP_NUM_THREADS='1')
    planted = False
    with open(os.path.join(d, 'run.log'), 'w') as out:
        proc = subprocess.Popen([EXE], cwd=d, stdout=out, stderr=subprocess.STDOUT, env=env)
        clock = time.time()
        while proc.poll() is None and time.time() - clock < 300:
            if os.path.exists(log) and os.path.getsize(log) > 0:
                plant(d, ['mesh_9.part.p3d', 'mesh.p3d.part'])
                # put there while the run goes on, after its start: else the end could not be told from the start
                planted = proc.poll() is None
                break
            time.sleep(0.005)
        try:
            rc = proc.wait(timeout=300)
        except subprocess.TimeoutExpired:
            proc.kill()
            rc = proc.wait()
    if not planted:
        return report('end', False, 'exit %d, the run ended before the harness saw it going: make it longer' % rc)
    left = [n for n in ('mesh_9.part.p3d', 'mesh.p3d.part') if os.path.exists(os.path.join(d, 'OUTPUT', n))]
    kept = [n for n in KEPT if os.path.exists(os.path.join(d, 'OUTPUT', n))]
    ok = rc == 0 and not left and kept == KEPT
    return report('end', ok, 'exit %d after %d steps; %d of 2 temporary files left (%s), %d of %d others kept' % (
        rc, steps, len(left), ' '.join(left) or '-', len(kept), len(KEPT)))


if __name__ == '__main__':
    fails = snapshot() + final() + in_place('p3d') + in_place('tecplot') + start() + \
        end(int(os.environ.get('MORPH_ATOMIC_STEPS', '20000')))
    print('atomic_output: %s' % ('PASS' if fails == 0 else 'FAIL'))
    sys.exit(1 if fails else 0)
