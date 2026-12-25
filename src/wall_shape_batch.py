"""
femwell solves for strips and ribs whose walls are not straight (results/wall_shape/).

Runs in the femwell virtual environment, from src/:
    C:/Users/unmol/.venvs/femwell/Scripts/python.exe wall_shape_batch.py <group>[,<group>...] [max_workers]
Every solve is appended to results/wall_shape/cache/solves.jsonl; a restart resumes. Matrices, mesh, mode choice and
runner are those of nominal_tilt_batch.py / femwell_batch.py.

Wall shapes are half-width offsets in nm, equal on both walls, positive outward. With y the height above the bottom of
the etched wall, h the wall height, eta = y/h:
  bow      4 eta (1 - eta)
  footL    exp(-y / L nm)            bottom footing
  roundL  -exp(-(h - y) / L nm)      top rounding
The nodes of the mesh of the nominal tilted trapezoid are moved; no geometry is remeshed. The wall is a polyline
through the mesh nodes, so r8 (and r5 for a few structures) check how well short decay lengths are resolved.
"""
import dataclasses
import json
import os
import sys
import time

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
from skfem import Basis, ElementTriP0

import femwell_batch as fb
import nominal_tilt_batch as nb

OUT = os.path.join(fb.REPO, 'results', 'wall_shape')
CACHE = os.path.join(OUT, 'cache', 'solves.jsonl')
STEP = 2.0                       # nm
fb.MESH['r5'] = (0.005, 0.3, 0.2)
ALL = ('bow', 'foot20', 'round20', 'foot10', 'round10', 'foot40', 'round40')
MAIN = ALL[:3]
RIBS = nb.RIBS_C[:2]             # 300 and 500 nm on the 50 nm slab


def profile(shape, y, h):
    """Half-width offset per unit amplitude; y and h in um."""
    if shape == 'bow':
        return 4 * (y / h) * (1 - y / h)
    if shape.startswith('foot'):
        return np.exp(-y * 1000 / float(shape[4:]))
    return -np.exp(-(h - y) * 1000 / float(shape[5:]))


def move(p, g0, shape, amp):
    """nominal_tilt_batch.morph with the wall displaced by amp (nm) times the shape profile."""
    w, t, a, s = g0
    x, y = p
    xw0 = nb.wall(y, w, a, s, t)
    xw = xw0 + amp / 1000 * profile(shape, np.clip(y, s, t) - s, t - s)
    X0 = w / 2 + 0.4
    ax = np.abs(x)
    xn = np.where(ax <= xw0, ax * xw / xw0, np.where(ax <= X0, xw + (ax - xw0) * (X0 - xw) / (X0 - xw0), ax))
    g = np.clip(np.minimum((y - (s - 0.2)) / 0.2, ((t + 0.2) - y) / 0.2), 0, 1)
    return np.vstack([np.sign(x) * (ax + g * (xn - ax)), y])


def key_of(task):
    mesh, geom, pol, W, slab, a0, shape, amp, guess = task
    return f'{mesh}|{geom}|{pol}|{W}|{slab}|a0={a0:g}|{shape}|{amp:+.4f}'


def solve(task):
    mesh, geom, pol, W, slab, a0, shape, amp, guess = task
    t0 = time.time()
    s = (slab or 0) / 1000
    g0 = (W / 1000, 0.22, float(a0), s)
    basis0, eps = nb.build(geom, *g0, mesh, fb.N_SI, fb.N_OX, 1)
    m = basis0.mesh
    q = move(m.p, g0, shape, amp) if amp else m.p
    v = lambda p: ((p[0][m.t[1]] - p[0][m.t[0]]) * (p[1][m.t[2]] - p[1][m.t[0]]) -
                   (p[0][m.t[2]] - p[0][m.t[0]]) * (p[1][m.t[1]] - p[1][m.t[0]]))
    area = float(np.min(v(q) / v(m.p)))
    basis0 = Basis(dataclasses.replace(m, doflocs=q), ElementTriP0())
    basis, M = nb.assemble(basis0, eps)
    v0 = np.random.default_rng(1).standard_normal(basis.N)
    n, te, notes = [], [], []
    for wl in nb.BANDS[3]:
        gs = guess if not n else n[0] - (wl - 1.55) * 1.1
        b = nb.pick(nb.modes(M, wl, gs, 3, v0), pol)
        if b is None or abs(b[0] - gs) > 0.03 * gs:
            notes.append(f'wl {wl}: fallback to 8 modes')
            b = nb.pick(nb.modes(M, wl, gs, 8, v0), pol)
        n.append(b[0])
        te.append(b[1])
    return dict(key=key_of(task), n=n, te_fraction=te, min_area_ratio=area, n_elements=int(m.nelements),
                seconds=time.time() - t0, notes=notes)


def many(units, a0s, shapes=MAIN, amp=STEP, mesh='r12'):
    out = []
    for a in a0s:
        for u in units:
            g = nb.guess_of(u, a)
            out += [(mesh, *u, a, sh, sg * amp, g) for sh in shapes for sg in (1, -1)]
    return out


def group(name):
    U = nb.STRIPS + RIBS
    few = [nb.STRIPS[2], nb.STRIPS[7], nb.STRIPS[9], RIBS[0]]
    return {
        'main': lambda: many(U, [5, 2]),
        'decay': lambda: many(U, [5, 2], ALL[3:]),
        'half': lambda: many(U, [5], amp=1.0),
        'tilts': lambda: many(U, [0, 3, 8]),
        'r8': lambda: many(U, [5], mesh='r8'),
        'r8_decay': lambda: many(U, [5], ('foot10', 'round10'), mesh='r8'),
        'r5': lambda: many(few, [5], ('foot20', 'round20', 'foot10', 'round10'), mesh='r5'),
    }[name]()


if __name__ == '__main__':
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    for nm in sys.argv[1].split(','):
        log = os.path.join(OUT, 'logs', f'batch_{nm}.log')
        gb = {'r8': 1.4, 'r5': 2.2}.get(nm.split('_')[0], 0.8)
        failed = fb.run(group(nm), CACHE, log, fb.choose_workers(gb, max_workers=cap, logpath=log), gb, solver=solve, keyer=key_of)
        with open(os.path.join(OUT, 'logs', f'batch_{nm}_failed.json'), 'w') as f:
            json.dump(failed, f, indent=1)
