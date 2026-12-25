"""
femwell solves of the last checks (results/final_checks/). Femwell environment, from src/:
    C:/Users/unmol/.venvs/femwell/Scripts/python.exe final_checks_batch.py <group>[,<group>...] [max_workers] [--battery]
Every solve is appended to results/final_checks/cache/<kind>.jsonl; a restart resumes. --battery skips the AC check and
runs down to 15% charge, then finishes the running solves, saves and waits.

  tilt, tilt_half, tilt_r8   derivatives at 10 and 15 deg (nominal_tilt_batch.solve)      -> cache/trapezoid.jsonl
  shape                      wall-shape columns at 10 and 15 deg (wall_shape_batch.solve) -> cache/shape.jsonl
  mc_train, mc_truth         Monte Carlo with wall shapes and local offsets               -> cache/mc.jsonl
     training points move the nodes of the nominal 5 deg mesh; every truth trapezoid is meshed on its own, so data and
     fit model do not share a mesh. Design: final_checks_mc.py design.
"""
import dataclasses
import gc
import json
import os
import sys
import time

import nominal_tilt_batch as nb
import wall_shape_batch as wb
import femwell_batch as fb
import numpy as np
from skfem import Basis, ElementTriP0

OUT = os.path.join(fb.REPO, 'results', 'final_checks')
_modes = nb.modes


def modes(*a):
    """nominal_tilt_batch.modes, then free the factorization (held in a reference cycle, about 100 MB per call)."""
    r = _modes(*a)
    gc.collect()
    return r


nb.modes = modes          # also used by nb.solve and wall_shape_batch.solve
A0S = (10, 15)
UNITS = nb.STRIPS + nb.RIBS_C[:2]
GB = 0.4                         # measured: about 0.3 GB per worker on the r12 mesh
SH = ('bow', 'foot20', 'round20')


def distort(m, g, amps):
    """Move the walls of trapezoid g = (w, t, a, 0) by the sum of the three shape offsets (nm)."""
    w, t, a, s = g
    x, y = m.p
    xw0 = nb.wall(y, w, a, s, t)
    xw = xw0 + sum(A * wb.profile(k, np.clip(y, s, t) - s, t - s) for k, A in zip(SH, amps)) / 1000
    X0, ax = w / 2 + 0.4, np.abs(x)
    xn = np.where(ax <= xw0, ax * xw / xw0, np.where(ax <= X0, xw + (ax - xw0) * (X0 - xw) / (X0 - xw0), ax))
    k = np.clip(np.minimum((y - (s - 0.2)) / 0.2, ((t + 0.2) - y) / 0.2), 0, 1)
    return np.vstack([np.sign(x) * (ax + k * (xn - ax)), y])


def mc_solve(task):
    """x = (w nm, t nm, a deg, nsi 1e-3, nox 1e-3, bow, foot20, round20 nm), departures from (W, 220, 5 deg, ...)."""
    role, pol, W, x, guess = task
    t0 = time.time()
    g0 = (W / 1000, 0.22, 5.0, 0.0)
    g1 = (g0[0] + x[0] / 1000, 0.22 + x[1] / 1000, 5.0 + x[2], 0.0)
    n_si, n_ox = fb.N_SI + x[3] * 1e-3, fb.N_OX + x[4] * 1e-3
    basis0, eps = nb.build('strip', *(g0 if role == 'train' else g1), 'r12', n_si, n_ox, 1)
    m = basis0.mesh
    if role == 'train':
        m = dataclasses.replace(m, doflocs=nb.morph(m.p, g0, g1))
    q = distort(m, g1, x[5:])
    v = lambda p: ((p[0][m.t[1]] - p[0][m.t[0]]) * (p[1][m.t[2]] - p[1][m.t[0]]) -
                   (p[0][m.t[2]] - p[0][m.t[0]]) * (p[1][m.t[1]] - p[1][m.t[0]]))
    area = float(np.min(v(q) / v(basis0.mesh.p)))
    basis, M = nb.assemble(Basis(dataclasses.replace(m, doflocs=q), ElementTriP0()), eps)
    v0 = np.random.default_rng(1).standard_normal(basis.N)
    n, notes = [], []
    for wl in nb.BANDS[3]:
        gs = guess if not n else n[0] - (wl - 1.55) * 1.1
        b = nb.pick(nb.modes(M, wl, gs, 3, v0), pol)
        if b is None or abs(b[0] - gs) > 0.05 * gs:
            notes.append(f'wl {wl}: fallback to 8 modes')
            b = nb.pick(nb.modes(M, wl, gs, 8, v0), pol)
        n.append(b[0])
    return dict(key=mc_key(task), n=n, min_area_ratio=area, seconds=time.time() - t0, notes=notes)


def mc_key(t):
    return f'{t[0]}|{t[1]}|{t[2]}|' + ','.join(f'{v:+.6f}' for v in t[3])


def mc_tasks(role):
    D = json.load(open(os.path.join(OUT, 'data', 'mc_design.json')))
    out = [(q['role'], q['pol'], q['W'], tuple(q['x']), nb.guess_of(('strip', q['pol'], q['W'], None), 5)) for q in D['solves'] if q['role'] == role]
    return out


def group(nm):
    many = lambda us, **k: [t for a in A0S for u in us for t in nb.unit(u, a, **k)]
    geo = ['w', 't', 'a']
    return {
        'tilt': lambda: ('trapezoid', many(UNITS), nb.solve, nb.key_of),
        'tilt_half': lambda: ('trapezoid', many(nb.STRIPS, factors=(0.5,), params=geo), nb.solve, nb.key_of),
        'tilt_r8': lambda: ('trapezoid', many(nb.STRIPS, mesh='r8', params=geo), nb.solve, nb.key_of),
        'shape': lambda: ('shape', wb.many(UNITS, A0S), wb.solve, wb.key_of),
        'mc_train': lambda: ('mc', mc_tasks('train'), mc_solve, mc_key),
        'mc_truth': lambda: ('mc', mc_tasks('truth'), mc_solve, mc_key),
    }[nm]()


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    if '--battery' in sys.argv:
        fb.allow_battery(15)
    cap = int(args[1]) if len(args) > 1 else 6
    for nm in args[0].split(','):
        kind, tasks, solver, keyer = group(nm)
        log = os.path.join(OUT, 'logs', f'batch_{nm}.log')
        failed = fb.run(tasks, os.path.join(OUT, 'cache', kind + '.jsonl'), log, fb.choose_workers(GB, max_workers=cap, logpath=log), GB,
                        solver=solver, keyer=keyer)
        with open(os.path.join(OUT, 'logs', f'batch_{nm}_failed.json'), 'w') as f:
            json.dump(failed, f, indent=1)
