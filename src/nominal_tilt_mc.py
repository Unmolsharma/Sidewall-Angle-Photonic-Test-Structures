"""
Monte Carlo on femwell data at a0 = 5 deg, ring only, stage D, realistic priors, 1 pm, for the best strips-only set and the
two-width rib set (method of review_surrogate_check.py; no strip relation anywhere).

    python nominal_tilt_mc.py design       -> data/mc_design.json
    (femwell venv) nominal_tilt_batch.py mc   solves it
    python nominal_tilt_mc.py fit          -> data/mc.json

Forward model of the fit: per structure a polynomial (all quadratic terms plus pure cubes) in the structure's own inputs
(w, t, a, slab, nsi, nox), trained on moved-mesh femwell solves in a +-6 sigma box. Data: direct femwell solves at N_TRUTH
parameter vectors drawn from the CRLB covariance, plus N_NOISE noise draws each; prior centres = truth + sigma_p N(0, 1).
Two data sets: 'moved' (same moved mesh as the training points) and 'remeshed' (each truth meshed on its own, which adds the
meshing error of an independent solve). Also solved: the mirror image of a strip, (w - 2 t tan a0, -a0).
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc

import nominal_tilt_core as c

rf = c.rf
A0, N_TRUTH, N_NOISE, SEED, NSTART = 5, 20, 100, 20261225, 4
FLOOR = np.array([0.3, 0.3, 0.1, 0.5, 0.1, 0.1])         # box floors: w, t nm; a deg; slab nm; index 1e-3
SN = np.array([c.fv.SIGMA_NEFF, c.fv.SIGMA_NG])


def in_map(uid, params):
    """structure inputs (order c.P) = M @ global deviations"""
    M = np.zeros((6, len(params)))
    i = params.index
    M[0, i('w')] = M[1, i('t')] = M[4, i('nsi')] = M[5, i('nox')] = 1
    if uid.startswith('strip'):
        M[2, i('a')] = 1
    else:
        s = uid.split('slab')[1]
        M[2, i(f'ar{s}')] = M[3, i('t')] = 1
        M[3, i(f'd{s}')] = -1
    return M


def model(units, rows):
    D, NG = c.dset(rows, units, A0)
    c.use(D, NG)
    params, bl = rf.blocks(units, c.RING)
    J = np.vstack([rf.whiten(b['J'], b['S']) for b in bl] + rf.prior_rows(params))
    return params, np.linalg.inv(J.T @ J), rf.bound(params, bl)


def design():
    rows = c.load()
    sets = {'strips': json.load(open(os.path.join(c.DATA, 'robust.json')))['best_strips'], 'two': c.TWO}
    solves, cases, boxes = [], {}, {}
    def add(uid, x, method, **tag):
        g, pol, W, S = c.unit(uid)
        q = dict(geom=g, pol=pol, W=W, slab=S, a0=tag.pop('a0', A0), delta=[round(float(v), 6) for v in x], method=method, unit=uid, **tag)
        solves.append(q)
    for name, units in sets.items():
        params, C, b = model(units, rows)
        th = np.random.default_rng([SEED, len(units)]).multivariate_normal(np.zeros(len(params)), C, size=N_TRUTH)
        cases[name] = dict(units=units, params=params, bound=b, sd=np.sqrt(np.diag(C)), truths=th)
        for u in units:
            M = in_map(u, params)
            hw = np.maximum(6 * np.sqrt(np.einsum('ij,jk,ik->i', M, C, M)), FLOOR)
            if u.startswith('strip'):
                hw[3] = 0
            boxes[u] = np.maximum(boxes.get(u, 0), hw)
            for j, t in enumerate(th):
                for meth in ('moved', 'remesh'):
                    add(u, M @ t, meth, role='truth', case=name, truth=j)
    for k, (u, hw) in enumerate(boxes.items()):
        act = np.flatnonzero(hw)
        ntr = 42 if len(act) == 5 else 56
        z = qmc.LatinHypercube(d=len(act), seed=SEED + k).random(ntr + 8) * 2 - 1
        for i, zi in enumerate(z):
            x = np.zeros(6)
            x[act] = zi * hw[act]
            add(u, x, 'moved', role='train' if i < ntr else 'test')
    for u in ('strip_TE_500', 'strip_TM_500', 'strip_TE_600'):
        add(u, [-2 * 220 * np.tan(np.radians(A0)), 0, 0, 0, 0, 0], 'remesh', role='mirror', a0=-A0)
        add(u, np.zeros(6), 'remesh', role='mirror_ref')
    c.dump('mc_design.json', dict(cases=cases, boxes=boxes, solves=solves))
    print(len(solves), 'solves', {k: v['bound'] for k, v in cases.items()}, {u: np.round(b, 3).tolist() for u, b in boxes.items()})


def basis(z):
    i, j = np.triu_indices(z.shape[-1])
    return np.concatenate([np.ones(z.shape[:-1] + (1,)), z, z[..., i] * z[..., j], z ** 3], -1)


def fit():
    rows = c.load()
    D = json.load(open(os.path.join(c.DATA, 'mc_design.json')))
    val = lambda q: c.nng(c.solve_row(rows, q['unit'], q['a0'], dict(zip(c.P, q['delta'])), method=q['method'], band=3)['n'])
    out = dict(a0=A0, n_truth=N_TRUTH, n_noise=N_NOISE, surrogates={}, cases={}, mirror={})
    for q in D['solves']:
        if q['role'].startswith('mirror'):
            out['mirror'].setdefault(q['unit'], {})[q['role']] = val(q)
    sur = {}
    for u, hw in D['boxes'].items():
        hw = np.array(hw)
        act = np.flatnonzero(hw)
        g = {r: [q for q in D['solves'] if q['unit'] == u and q['role'] == r] for r in ('train', 'test')}
        X = {r: np.array([q['delta'] for q in v])[:, act] / hw[act] for r, v in g.items()}
        Y = {r: np.array([val(q) for q in v]) for r, v in g.items()}
        co, *_ = np.linalg.lstsq(basis(X['train']), Y['train'], rcond=None)
        err = (basis(X['test']) @ co - Y['test']) / SN
        sur[u] = (act, hw[act], co)
        out['surrogates'][u] = dict(box=hw, test_rms_in_sigma=np.sqrt(np.mean(err ** 2, 0)))
        print(u, 'surrogate test rms (sigma_neff, sigma_ng)', np.sqrt(np.mean(err ** 2, 0)))
    for name, cs in D['cases'].items():
        units, params = cs['units'], cs['params']
        Ms = [in_map(u, params) for u in units]
        pri = np.array(rf.prior_rows(params))
        sd = np.array(cs['sd'])
        def pred(t):
            return np.concatenate([(basis((M @ t)[sur[u][0]] / sur[u][1]) @ sur[u][2]) / SN for u, M in zip(units, Ms)])
        ia = params.index('a')
        res = dict(units=units, bound=cs['bound'])
        for meth in ('moved', 'remesh'):
            rng = np.random.default_rng([SEED, 7])
            data = {(q['truth'], q['unit']): val(q) for q in D['solves'] if q['role'] == 'truth' and q['case'] == name and q['method'] == meth}
            errs, fail, bnd, multi, model_err = [], 0, 0, 0, []
            for j, t in enumerate(np.array(cs['truths'])):
                y0 = np.concatenate([data[(j, u)] / SN for u in units])
                model_err.append(pred(t) - y0)
                for _ in range(N_NOISE):
                    y = y0 + rng.standard_normal(len(y0))
                    p0 = pri @ t + rng.standard_normal(len(pri))
                    fun = lambda q: np.concatenate([pred(q * sd) - y, pri @ (q * sd) - p0])
                    sols = [least_squares(fun, s, bounds=(-9, 9), x_scale=1.0, max_nfev=60) for s in
                            [np.zeros(len(sd))] + [rng.uniform(-3, 3, len(sd)) for _ in range(NSTART - 1 if _ < 5 else 0)]]
                    sols = [s for s in sols if s.status > 0]
                    if not sols:
                        fail += 1
                        continue
                    s = min(sols, key=lambda s: s.cost)
                    multi += any(abs(q.x[ia] - s.x[ia]) > 0.1 for q in sols if q.cost < s.cost + 1)
                    bnd += bool(np.any(np.abs(s.x) > 8.99))
                    errs.append(s.x[ia] * sd[ia] - t[ia])
            errs = np.array(errs)
            by = errs.reshape(N_TRUTH, -1) if not fail else None
            boot = np.random.default_rng(1).integers(0, N_TRUTH, (1000, N_TRUTH))
            r = dict(n=len(errs), rms_error=float(np.sqrt(np.mean(errs ** 2))), std=float(errs.std(ddof=1)), mean=float(errs.mean()), failed=fail, at_bound=bnd, ambiguous=multi,
                     rms_over_bound=float(np.sqrt(np.mean(errs ** 2)) / cs['bound']), model_error_rms_sigma=float(np.sqrt(np.mean(np.square(model_err)))))
            if by is not None:
                r['rms_ci95_truth_bootstrap'] = np.percentile([np.sqrt(np.mean(by[b] ** 2)) for b in boot], [2.5, 97.5])
                r['per_truth_bias_std'] = float(by.mean(1).std(ddof=1))
            res[meth] = r
            print(name, meth, cs['bound'], r, flush=True)
        out['cases'][name] = res
    c.dump('mc.json', out)


if __name__ == '__main__':
    {'design': design, 'fit': fit}[sys.argv[1]]()
