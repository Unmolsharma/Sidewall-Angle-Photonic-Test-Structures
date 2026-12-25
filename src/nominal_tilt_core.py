"""
Shared pieces of the nominal-tilt analysis (results/nominal_tilt/): derivatives from the nominal_tilt_batch.py cache and
Cramer-Rao bounds with exactly the model of the paper (stage D, realistic priors, sigma_lambda = 1 pm).

The bounds come from review_analyses.py / review_feasibility.py / review_systematic.py; use(D, NG) points those modules
at another derivative set, so noise, priors, parameters and rank test are the paper's. The strip relation
(angle column = -t (pi/180) x width column) is imposed only where a caller asks for it, and only at a0 = 0.
Main environment.
"""
import json
import os

import numpy as np

import etchdepth_femwell_analysis as ed
import fullvector_sensitivity as fv
import noise_sourced
import review_analyses as ra
import review_feasibility as rf
import review_systematic as rs

REPO = ed.REPO
OUT = os.path.join(REPO, 'results', 'nominal_tilt')
DATA = os.path.join(OUT, 'data')
CACHE = os.path.join(OUT, 'cache', 'solves.jsonl')
P = ('w', 't', 'a', 's', 'nsi', 'nox')
H = dict(w=5.0, t=2.0, a=1.0, s=2.0, nsi=2.0, nox=2.0)
BANDS = {3: (1.55, 1.555, 1.545), 9: (1.55, 1.555, 1.545, 1.50, 1.52, 1.54, 1.56, 1.58, 1.60)}
TE = [f'strip_TE_{w}' for w in (400, 450, 500, 550, 600)]
TM = [f'strip_TM_{w}' for w in (400, 450, 500, 550, 600)]
TWO = TE + ['rib_TE_300_slab50', 'rib_TE_500_slab50']
RING, MZI = ('ring',), ('ring', 'mzi')
KAPPA = 220 * np.tan(np.radians(1.0))        # 3.8401 nm per degree

_s = noise_sourced.sigmas(1e-12)
fv.SIGMA_NEFF, fv.SIGMA_NG, fv.SIGMA_PHASE = _s['SIGMA_NEFF'], _s['SIGMA_NG'], _s['SIGMA_PHASE']


def load():
    rows = {}
    with open(CACHE, encoding='utf-8') as f:
        for line in f:
            if line.strip():
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:      # line being written by a running batch
                    continue
                rows[r['key']] = r
    return rows


def unit(uid):
    g, pol, W = uid.split('_')[:3]
    return g, pol, int(W), int(uid.split('slab')[1]) if 'slab' in uid else None


def solve_row(rows, uid, a0, d=None, method='moved', mesh='r12', dom=1, band=None):
    """Cached solve, preferring the requested band and falling back to the other one."""
    g, pol, W, S = unit(uid)
    x = ','.join(f'{(d or {}).get(p, 0.0):+.6f}' for p in P)
    for b in ([band] if band else [9, 3]):
        r = rows.get(f'{method}|{mesh}|{dom:g}|{g}|{pol}|{W}|{S}|a0={a0:g}|{x}|{b}')
        if r:
            return r
    raise KeyError((uid, a0, d, method, mesh, dom))


def nng(n):
    return np.array([n[0], n[0] - 1.55 * (n[1] - n[2]) / 0.01])


def deriv(rows, uid, a0, f=1.0, imposed=False, **kw):
    """{p: [dn_eff, dn_g]} per nm, deg or 1e-3 of index; t_d = thickness at fixed etch depth."""
    D = {}
    for p in P:
        if p == 's' and uid.startswith('strip'):
            continue
        h = f * H[p]
        try:
            up, dn = (solve_row(rows, uid, a0, {p: s * h}, **kw)['n'] for s in (1, -1))
        except KeyError:
            continue
        D[p] = (nng(up) - nng(dn)) / (2 * h)
    if 's' in D:
        D['t_d'] = D['t'] + D['s']
    if imposed and uid.startswith('strip'):
        assert a0 == 0, 'the strip relation is only exact for vertical walls'
        D['a'] = -220.0 * np.radians(1.0) * D['w']
    return D


def dset(rows, uids, a0, f=1.0, imposed=False, fill=None, **kw):
    """D[uid][1.0][p] in the format of the review_* modules, and the nominal n_g. Columns missing for a variant (index
    steps of the remeshed runs) are taken from fill."""
    D, NG = {}, {}
    for u in uids:
        d = deriv(rows, u, a0, f, imposed, **kw)
        if fill is not None:
            d = {**fill[u][1.0], **d}
        D[u] = {1.0: d}
        try:
            NG[u] = float(nng(solve_row(rows, u, a0, **kw)['n'])[1])
        except KeyError:
            NG[u] = float(nng(solve_row(rows, u, a0)['n'])[1])
    return D, NG


def use(D, NG=None):
    ra.D = D
    if NG is not None:
        ra.ng0 = lambda u: NG[u]


def bound(units, D, readouts=RING, **kw):
    ra.D = D
    params, bl = rf.blocks(list(units), readouts)
    return rf.bound(params, bl, **kw)


def ratios(D, uid):
    d = D[uid][1.0]
    return [float(-d['a'][k] / d['w'][k] / KAPPA) for k in (0, 1)]


def dump(name, obj):
    def conv(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        return float(o)
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, name), 'w', encoding='utf-8') as f:
        json.dump(obj, f, indent=1, default=conv)
    print('wrote', name, flush=True)
