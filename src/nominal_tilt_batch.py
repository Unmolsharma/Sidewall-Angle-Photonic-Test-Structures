"""
femwell solves for strips and ribs whose NOMINAL sidewall angle a0 is not zero (results/nominal_tilt/).

Runs in the femwell virtual environment, from src/:
    C:/Users/unmol/.venvs/femwell/Scripts/python.exe nominal_tilt_batch.py <group>[,<group>...] [max_workers]
Every solve is appended to results/nominal_tilt/cache/solves.jsonl; a restart resumes. Runner, power check, RAM rule,
geometry (femwell_batch.build / shapes) and mode choice are those of femwell_batch.py.

A task is (method, mesh, dom, geom, pol, W, slab, a0, delta, band):
  method  'moved'  mesh of the nominal tilted geometry with its nodes moved onto the perturbed geometry (main method)
          'remesh' each perturbed geometry meshed on its own (as in femwell_batch.py)
          'clad'   the nox step is applied to the cladding only (buried oxide kept at 1.44)
  mesh    r12 | r8;  dom: 1 | 1.5 (domain scale, as in domain_check.py)
  delta   (w nm, t nm, a deg, s nm, nsi 1e-3, nox 1e-3) departures from (W, 220, a0, slab, 3.48, 1.44)
  band    3: 1.55 and +-5 nm;  9: also 1.50 ... 1.60 um in 20 nm steps (broadband readout)
Bottom width, pivot at the bottom of the wall (slab top for a rib), top narrower, as in the paper.

Eigenvalue solver: the matrices are those of femwell.maxwell.waveguide.compute_modes (order 2, natural boundaries),
assembled once per geometry; the shift-invert factorization uses a symmetric-pattern ordering (MMD_AT_PLUS_A), which is
5-10x faster than the default. n_eff agrees with compute_modes to about 1e-12 (checked by group 'solvercheck').
"""
import dataclasses
import json
import os
import sys
import time
from collections import OrderedDict

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
import scipy.sparse.linalg as sla
from shapely.geometry import box
from skfem import Basis, BilinearForm, ElementTriN2, ElementTriP0, ElementTriP2
from skfem.helpers import curl, dot, grad, inner
from skfem.io.meshio import from_meshio

import femwell_batch as fb
from femwell.mesh import mesh_from_OrderedDict

OUT = os.path.join(fb.REPO, 'results', 'nominal_tilt')
CACHE = os.path.join(OUT, 'cache', 'solves.jsonl')
P = ('w', 't', 'a', 's', 'nsi', 'nox')
H = dict(w=5.0, t=2.0, a=1.0, s=2.0, nsi=2.0, nox=2.0)       # nm, nm, deg, nm, 1e-3, 1e-3 (steps of the paper)
FACTORS = (0.5, 1.0, 2.0)
BANDS = {3: (1.55, 1.555, 1.545), 9: (1.55, 1.555, 1.545, 1.50, 1.52, 1.54, 1.56, 1.58, 1.60)}
STRIPS = [('strip', pol, w, None) for pol in ('TE', 'TM') for w in (400, 450, 500, 550, 600)]
RIBS_C = [('rib', 'TE', w, s) for s in (50, 90) for w in (300, 500)]
RIBS_X = [('rib', 'TE', w, s) for s in (50, 90) for w in (400, 600)]
SLABS_J = [('rib', 'TE', w, s) for s in (30, 40, 70, 110, 130, 150) for w in (300, 500)]


def wall(y, w, a, s, t):
    return w / 2 - np.tan(np.radians(a)) * (np.clip(y, s, t) - s)


def morph(p, g0, g1):
    """Nodes (um) of the mesh of geometry g0 = (w, t, a, s) moved onto g1. Vertical piecewise-linear map of the slab
    top and film top, then a horizontal map that sends the tilted wall of g0 onto that of g1 (scaling inside the core,
    linear stretch over 0.4 um outside, tapered to zero over 0.2 um above and below). Material lines stay on lines."""
    (w0, t0, a0, s0), (w, t, a, s) = g0, g1
    x, y = p
    top = t0 + 0.3
    knots = [(0, 0)] + ([(s0, s)] if s0 > 0 else []) + [(t0, t), (top, top)]
    ky, kv = zip(*knots)
    yn = np.where((y > 0) & (y < top), np.interp(y, ky, kv), y)
    xw0, xw = wall(y, w0, a0, s0, t0), wall(yn, w, a, s, t)
    X0 = w0 / 2 + 0.4
    ax = np.abs(x)
    xn = np.where(ax <= xw0, ax * xw / xw0, np.where(ax <= X0, xw + (ax - xw0) * (X0 - xw) / (X0 - xw0), ax))
    g = np.clip(np.minimum((yn - (s - 0.2)) / 0.2, ((t + 0.2) - yn) / 0.2), 0, 1)
    return np.vstack([np.sign(x) * (ax + g * (xn - ax)), yn])


def build(geom, w, t, a, slab, mesh, n_si, n_ox, dom):
    """femwell_batch.build with a domain scale (dom = 1 calls it unchanged)."""
    if dom == 1:
        return fb.build(geom, w, t, a, slab, 'oxide', mesh, n_si, n_ox)
    hx, hy = 1.4 * dom, 1.2 * dom
    core = fb.shapes(geom, w, t, a, slab)[0].intersection(box(-hx, -hy, hx, hy))
    polys = OrderedDict(core0=core)
    polys['box'] = box(-hx, -hy, hx, 0).difference(core)
    polys['clad'] = box(-hx, 0, hx, hy).difference(core)
    res, dist, rmax = fb.MESH[mesh]
    m = from_meshio(mesh_from_OrderedDict(polys, {'core0': dict(resolution=res, distance=dist)}, default_resolution_max=rmax))
    basis0 = Basis(m, ElementTriP0())
    eps = basis0.zeros() + n_ox ** 2
    eps[basis0.get_dofs(elements='core0')] = n_si ** 2
    return basis0, eps


def assemble(basis0, eps):
    basis = basis0.with_element(ElementTriN2() * ElementTriP2())
    e = basis.with_element(basis0.elem).interpolate(eps)
    f = lambda form, **k: BilinearForm(form).assemble(basis, **k)
    M = dict(cc=f(lambda et, ez, vt, vz, w: curl(et) * curl(vt)),
             tt=f(lambda et, ez, vt, vz, w: w.epsilon * dot(et, vt), epsilon=e),
             g=f(lambda et, ez, vt, vz, w: dot(grad(ez), vt) + w.epsilon * inner(et, grad(vz)), epsilon=e),
             zz=f(lambda et, ez, vt, vz, w: w.epsilon * ez * vz, epsilon=e),
             m=f(lambda et, ez, vt, vz, w: dot(et, vt)),
             mx=f(lambda et, ez, vt, vz, w: et[0] * vt[0]))
    return basis, M


def modes(M, wl, guess, k, v0):
    """[(n_eff, te_fraction)] of the k modes nearest the guess, highest n_eff first (matrices of compute_modes)."""
    k0 = 2 * np.pi / wl
    A = -(M['cc'] / k0 ** 2 - M['tt'] + M['g'] - M['zz'] * k0 ** 2)
    B = M['m'] / k0 ** 2
    sig = (k0 * guess) ** 2
    lu = sla.splu((A - sig * B).tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.01, options=dict(SymmetricMode=True))
    lam, X = sla.eigs(A, M=B, k=k, sigma=sig, v0=v0, OPinv=sla.LinearOperator(A.shape, matvec=lu.solve, dtype=float))
    out = []
    for l, x in zip(lam, X.T):
        te = float(np.real(x.conj() @ (M['mx'] @ x)) / np.real(x.conj() @ (M['m'] @ x)))
        out.append((float(np.sqrt(l).real / k0), te))
    return sorted(out, reverse=True)


def pick(ms, pol):
    ok = [m for m in ms if (m[1] > 0.5) == (pol == 'TE')]
    return ok[0] if ok else None


def solve(task):
    method, mesh, dom, geom, pol, W, slab, a0, d, band, guess = task
    t0 = time.time()
    s0 = (slab or 0) / 1000
    g0 = (W / 1000, 0.22, float(a0), s0)
    g1 = (g0[0] + d[0] / 1000, 0.22 + d[1] / 1000, a0 + d[2], s0 + d[3] / 1000)
    n_si, n_ox = fb.N_SI + d[4] * 1e-3, fb.N_OX + d[5] * 1e-3
    gm = g0 if method == 'moved' else g1
    basis0, eps = build(geom, gm[0], gm[1], gm[2], gm[3], mesh, n_si, fb.N_OX if method == 'clad' else n_ox, dom)
    if method == 'clad':
        eps[basis0.get_dofs(elements='clad')] = n_ox ** 2
    area = 1.0
    if method == 'moved':
        m = basis0.mesh
        q = morph(m.p, g0, g1)
        v = lambda p: ((p[0][m.t[1]] - p[0][m.t[0]]) * (p[1][m.t[2]] - p[1][m.t[0]]) -
                       (p[0][m.t[2]] - p[0][m.t[0]]) * (p[1][m.t[1]] - p[1][m.t[0]]))
        area = float(np.min(v(q) / v(m.p)))            # > 0: no element is inverted by the move
        basis0 = Basis(dataclasses.replace(m, doflocs=q), ElementTriP0())
    basis, M = assemble(basis0, eps)
    v0 = np.random.default_rng(1).standard_normal(basis.N)
    n, te, near, notes = [], [], [], []
    for wl in BANDS[band]:
        gs = guess if n == [] else n[0] - (wl - 1.55) * 1.1
        ms = modes(M, wl, gs, 3, v0)
        b = pick(ms, pol)
        if b is None or abs(b[0] - gs) > 0.03 * gs:
            notes.append(f'wl {wl}: fallback to 8 modes')
            ms = modes(M, wl, gs, 8, v0)
            b = pick(ms, pol)
        n.append(b[0])
        te.append(b[1])
        if len(n) == 1:
            near = ms
    return dict(key=key_of(task), n=n, te_fraction=te, modes_1550=near, min_area_ratio=area,
                n_elements=int(basis0.mesh.nelements), seconds=time.time() - t0, notes=notes)


def key_of(task):
    method, mesh, dom, geom, pol, W, slab, a0, d, band, guess = task
    return f'{method}|{mesh}|{dom:g}|{geom}|{pol}|{W}|{slab}|a0={a0:g}|' + ','.join(f'{x:+.6f}' for x in d) + f'|{band}'


_G = None


def guess_of(u, a0):
    """Mode-search guess: a0 = 0 n_eff of the earlier r12 cache moved linearly with the angle."""
    global _G
    if _G is None:
        _G = fb.load_cache(os.path.join(fb.OUT, 'cache', 'solves_r12.jsonl'))
        _G.update(fb.load_cache(os.path.join(fb.REPO, 'results', 'etchdepth_femwell', 'cache', 'solves_r12.jsonl')))
    k = f'{u[0]}|{u[1]}|{u[2]}|{u[3]}|oxide|r12|'
    v = lambda p, d: _G[f'{k}{p}|{d:+.4f}']['n'][0]
    return v('nom', 0.0) + a0 * (v('a', 1.0) - v('a', -1.0)) / 2


def unit(u, a0, method='moved', mesh='r12', dom=1, factors=(1.0,), band=3, params=None):
    g = guess_of(u, a0)
    z = (0.0,) * 6
    out = [(method, mesh, dom, *u, a0, z, band, g)]
    for p in params or [q for q in P if q != 's' or u[0] == 'rib']:
        for f in factors:
            for sg in (1, -1):
                d = list(z)
                d[P.index(p)] = sg * f * H[p]
                out.append((method, mesh, dom, *u, a0, tuple(d), band, g))
    return out


def group(name):
    """Task lists; names are run in the order given on the command line."""
    many = lambda us, a0s, **k: [t for a in a0s for u in us for t in unit(u, a, **k)]
    half = (0.5, 2.0)
    geo_s, geo_r = ['w', 't', 'a'], ['w', 't', 'a', 's']
    return {
        'solvercheck': lambda: many([STRIPS[2], STRIPS[7], RIBS_C[0]], [0], method='remesh', params=['w']),
        'strips5': lambda: many(STRIPS, [5], band=9),
        'strips0': lambda: many(STRIPS, [0], band=9),
        'strips_steps': lambda: many(STRIPS, [5, 0], factors=half),
        'strips_remesh': lambda: many(STRIPS, [5, 0], method='remesh', factors=FACTORS, params=geo_s),
        'strips_r8': lambda: many(STRIPS, [5], mesh='r8'),
        'strips_dom': lambda: many(STRIPS, [5], dom=1.5),
        'strips_r8_0': lambda: many(STRIPS, [0], mesh='r8', params=geo_s),
        'ribs5': lambda: many(RIBS_C, [5], band=9),
        'ribs0': lambda: many(RIBS_C, [0], band=9),
        'ribs_steps': lambda: many(RIBS_C, [5, 0], factors=half),
        'ribs_remesh': lambda: many(RIBS_C, [5], method='remesh', params=geo_r),
        'ribs_r8': lambda: many(RIBS_C[:2], [5], mesh='r8', params=geo_r),
        'ribs_dom': lambda: many(RIBS_C[:2], [5], dom=1.5, params=geo_r),
        'ribs_x': lambda: many(RIBS_X, [5, 0]),
        'strips_a0': lambda: many(STRIPS, [2, 3, 8, 1]),
        'ribs_a0': lambda: many(RIBS_C, [2, 3, 8]),
        'ribs70': lambda: many([('rib', 'TE', w, 70) for w in (300, 500)], [0, 2, 3, 8]),
        'slabs5': lambda: many(SLABS_J, [5]),
        'bb_half': lambda: many(STRIPS, [5], factors=(0.5,), band=9) + many(STRIPS[:5], [0], factors=(0.5,), band=9) + many(RIBS_C[:2], [0, 5], factors=(0.5,), band=9),
        'bb_r8': lambda: many(STRIPS, [5], mesh='r8', band=9) + many(STRIPS[:5], [0], mesh='r8', band=9) + many(RIBS_C[:2], [0, 5], mesh='r8', band=9),
        'clad': lambda: many(STRIPS + RIBS_C[:2], [5, 2, 0], method='clad', params=['nox']),
        'mc': lambda: mc_tasks('mc_design.json'),
    }[name]()


def mc_tasks(fn):
    D = json.load(open(os.path.join(OUT, 'data', fn)))
    out = []
    for q in D['solves']:
        u = (q['geom'], q['pol'], q['W'], q['slab'])
        d = tuple(round(float(x), 6) for x in q['delta'])
        out.append((q['method'], 'r12', 1, *u, q['a0'], d, 3, guess_of(u, q['a0'])))
    return out


if __name__ == '__main__':
    names = sys.argv[1].split(',')
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    for nm in names:
        logpath = os.path.join(OUT, 'logs', f'batch_{nm}.log')
        failed = fb.run(group(nm), CACHE, logpath, fb.choose_workers(0.8, max_workers=cap, logpath=logpath), 0.8,
                        solver=solve, keyer=key_of)
        with open(os.path.join(OUT, 'logs', f'batch_{nm}_failed.json'), 'w') as f:
            json.dump(failed, f, indent=1)
