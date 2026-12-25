"""
Monte Carlo of the ten TE+TM strips at 5 deg with wall shapes (2 nm priors) and local variation, one copy, 1 pm, ring only.

    python final_checks_mc.py design                          -> data/mc_design.json
    (femwell environment) final_checks_batch.py mc_train,mc_truth
    python final_checks_mc.py fit                             -> data/mc.json

Truths: shared parameters from the CRLB covariance, wall shapes and local offsets from their priors. Each truth is a fresh
set of ten different trapezoids, meshed on its own and solved with femwell. Fit: every local offset is an explicit unknown
(38 unknowns), nonlinear least squares, forward model = polynomial trained on other femwell solves. 'surrogate' repeats the
experiment with data from the polynomial and many more truths.
"""
import itertools
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc

import wall_shape_analysis as wa
import wall_shape_core as w

c = w.c
OUT = os.path.join(c.REPO, 'results', 'final_checks', 'data')
N_TRUTH, N_NOISE, N_SUR, NTR, NTE, SEED = 60, 20, 3000, 125, 8, 20261226
U = w.STRIPS
#      mid-height width nm, angle deg, bow, foot, round nm, t nm, nsi, nox 1e-3
BOX = np.array([8.0, 6.0, 6.5, 6.5, 6.5, 0.6, 0.4, 2.5])
SN = np.array([c.fv.SIGMA_NEFF, c.fv.SIGMA_NG])
T5 = np.tan(np.radians(5.0))
SHAPES = w.S20


def to_z(x):
    """(w, t, a, nsi, nox, bow, foot, round) -> polynomial inputs (mid-height width first)."""
    x = np.asarray(x, float)
    wm = x[..., 0] - (220 + x[..., 1]) * np.tan(np.radians(5 + x[..., 2])) + 220 * T5
    return np.stack([wm, x[..., 2], x[..., 5], x[..., 6], x[..., 7], x[..., 1], x[..., 3], x[..., 4]], -1)


def monomials():
    e = [()] + [t for d in (1, 2) for t in itertools.combinations_with_replacement(range(8), d)]
    e += list(itertools.combinations_with_replacement(range(5), 3)) + [(1, 1, 1, 1), (0, 1, 1, 1)]
    P = np.zeros((len(e), 8), int)
    for i, t in enumerate(e):
        for k in t:
            P[i, k] += 1
    return P


MONO = monomials()


def basis(u, grad=False):
    pw = np.stack([np.ones_like(u), u, u ** 2, u ** 3, u ** 4], -1)          # (..., 8, 5)
    f = pw[..., np.arange(8), MONO]                                            # (..., nb, 8)
    B = f.prod(-1)
    if not grad:
        return B
    G = np.empty(B.shape + (8,))
    for k in range(8):
        d = MONO[:, k] * np.take_along_axis(pw[..., k, :], np.broadcast_to(np.maximum(MONO[:, k] - 1, 0), B.shape), -1)
        o = [j for j in range(8) if j != k]
        G[..., k] = d * f[..., o].prod(-1)
    return B, G


def linear_model():
    s = w.Set(U, 5)
    names, A, P, _ = s.system(shape=wa.P(2), sd=w.MOD)
    F = np.vstack(A + P)
    return names, np.linalg.inv(F.T @ F), s.bound(shape=wa.P(2), sd=w.MOD)


def truths(rng, n):
    """(n, 38) unknowns: w t a nsi nox | bow foot round | local w t a of the ten strips."""
    names, C, b = linear_model()
    idx = [names.index(k) for k in ('w', 't', 'a', 'nsi', 'nox')]
    sh = rng.multivariate_normal(np.zeros(5), C[np.ix_(idx, idx)], size=n)
    return np.hstack([sh, rng.normal(0, 2, (n, 3)), (rng.normal(size=(n, 10, 3)) * np.array(w.MOD)).reshape(n, 30)])


def inputs(q):
    """unknowns (..., 38) -> inputs of each strip (..., 10, 8) in the order of final_checks_batch.mc_solve."""
    loc = q[..., 8:].reshape(q.shape[:-1] + (10, 3))
    x = np.broadcast_to(q[..., None, :8], q.shape[:-1] + (10, 8)).copy()
    x[..., :3] += loc
    return x


def design():
    rng = np.random.default_rng(SEED)
    q = truths(rng, N_TRUTH)
    X = inputs(q)
    solves = []
    for i, u in enumerate(U):
        _, pol, W, _ = c.unit(u)
        solves += [dict(role='truth', pol=pol, W=W, truth=j, x=np.round(X[j, i], 6).tolist()) for j in range(N_TRUTH)]
        z = (qmc.LatinHypercube(d=8, seed=SEED + i).random(NTR + NTE) * 2 - 1) * BOX
        a, t = z[:, 1], z[:, 5]
        wb = z[:, 0] + (220 + t) * np.tan(np.radians(5 + a)) - 220 * T5
        x = np.column_stack([wb, t, a, z[:, 6], z[:, 7], z[:, 2:5]])
        solves += [dict(role='train', pol=pol, W=W, test=k >= NTR, x=np.round(v, 6).tolist()) for k, v in enumerate(x)]
    print('truth inputs beyond the box (fraction):', np.mean(np.abs(to_z(X)) > BOX, axis=(0, 1)))
    json.dump(dict(truths=q.tolist(), solves=solves), open(os.path.join(OUT, 'mc_design.json'), 'w'))
    print(len(solves), 'solves')


PRI = np.r_[[np.inf, np.inf, np.inf, 0.1, 1.0], [2.0] * 3, np.tile(w.MOD, 10)]


def fit_many(co, Y, P0, q0):
    """Fits of data Y (n, 10, 2) in units of sigma; P0 prior centres. Returns fitted unknowns and flags."""
    use = np.isfinite(PRI)
    R = np.arange(10)
    sc = np.r_[[5, .1, 1.4, .1, .3], PRI[5:]]

    def fj(v, y, p0):
        q = v * sc
        x = inputs(q)
        a, t = 5 + x[:, 2], 220 + x[:, 1]
        B, G = basis(to_z(x) / BOX, True)
        r = np.einsum('ib,ibk->ik', B, co) - y
        gz = np.einsum('ibz,ibk->ikz', G, co) / BOX                              # d/dz
        tn, dtn = np.tan(np.radians(a)), np.radians(1) / np.cos(np.radians(a)) ** 2
        gx = np.zeros((10, 2, 8))
        gx[..., 0] = gz[..., 0]
        gx[..., 1] = gz[..., 5] - gz[..., 0] * tn[:, None]
        gx[..., 2] = gz[..., 1] - gz[..., 0] * (t * dtn)[:, None]
        gx[..., 3], gx[..., 4], gx[..., 5:] = gz[..., 6], gz[..., 7], gz[..., 2:5]
        J = np.zeros((10, 2, 38))
        J[..., :8] = gx
        for k in range(3):
            J[R, :, 8 + 3 * R + k] = gx[..., k]
        r = np.r_[r.ravel(), ((q - p0) / PRI)[use]]
        J = np.vstack([J.reshape(20, 38), np.diag(1 / PRI)[use]]) * sc
        return r, J

    est, ok = [], []
    for y, p0 in zip(Y, P0):
        best = None
        for s in q0:
            m = least_squares(lambda v: fj(v, y, p0)[0], s / sc, jac=lambda v: fj(v, y, p0)[1], method='trf', x_scale='jac', max_nfev=200)
            if best is None or m.cost < best.cost:
                best = m
        q = best.x * sc
        est.append(q)
        ok.append([best.status > 0, np.all(np.abs(to_z(inputs(q))) <= 1.05 * BOX), best.cost])
    return np.array(est), np.array(ok)


def stats(err, bound, group=None):
    rng = np.random.default_rng(2)
    g = err.reshape(group, -1) if group else err[:, None]
    boot = [np.sqrt(np.mean(g[rng.integers(0, len(g), len(g))] ** 2)) for _ in range(4000)]
    rms = float(np.sqrt(np.mean(err ** 2)))
    return dict(rms_error_deg=rms, ci95=np.percentile(boot, [2.5, 97.5]).tolist(), std=float(err.std(ddof=1)), mean=float(err.mean()), median_abs=float(np.median(np.abs(err))),
                rms_over_bound=rms / bound, bound=bound, fits=len(err))


START = [np.zeros(38)] + [np.r_[7.7 / 2 * s, 0, s, np.zeros(35)] for s in (-3, 3)]


def fit():
    t0 = time.time()
    D = json.load(open(os.path.join(OUT, 'mc_design.json')))
    rows = {}
    for line in open(os.path.join(OUT, '..', 'cache', 'mc.jsonl'), encoding='utf-8'):
        r = json.loads(line)
        rows[r['key']] = r
    val = lambda q: c.nng(rows[f"{q['role']}|{q['pol']}|{q['W']}|" + ','.join(f'{v:+.6f}' for v in q['x'])]['n']) / SN
    co, sur = [], {}
    Yt = np.zeros((N_TRUTH, 10, 2))
    truth = np.array(D['truths'])
    for i, u in enumerate(U):
        _, pol, W, _ = c.unit(u)
        S = [q for q in D['solves'] if (q['pol'], q['W']) == (pol, W)]
        tr = [q for q in S if q['role'] == 'train']
        X, Y = np.array([q['x'] for q in tr]), np.array([val(q) for q in tr])
        te = np.array([q['test'] for q in tr])
        B = basis(to_z(X) / BOX)
        k = np.linalg.lstsq(B[~te], Y[~te], rcond=None)[0]
        co.append(k)
        for q in S:
            if q['role'] == 'truth':
                Yt[q['truth'], i] = val(q)
        e1 = B[te] @ k - Y[te]
        e2 = basis(to_z(inputs(truth))[:, i] / BOX) @ k - Yt[:, i]
        sur[u] = dict(test_rms_sigma=np.sqrt(np.mean(e1 ** 2, 0)).tolist(), truth_rms_sigma=np.sqrt(np.mean(e2 ** 2, 0)).tolist())
        print(u, {a: np.round(b, 2).tolist() for a, b in sur[u].items()}, flush=True)
    co = np.array(co)
    names, C, bound = linear_model()
    rng = np.random.default_rng([SEED, 7])
    out = dict(bound=bound, surrogate=sur, cases={})

    def run(name, q, Y0, nn, group=None):
        n = len(q)
        Y = np.repeat(Y0, nn, 0) + rng.standard_normal((n * nn, 10, 2))
        qq = np.repeat(q, nn, 0)
        P0 = np.zeros((n * nn, 38))
        P0[:, 3:5] = qq[:, 3:5] + rng.standard_normal((n * nn, 2)) * PRI[3:5]
        cut = np.array_split(np.arange(n * nn), 24)
        one = START[:1]
        r = pool.starmap(fit_many, [(co, Y[k], P0[k], one) for k in cut])
        est, ok = np.vstack([x[0] for x in r]), np.vstack([x[1] for x in r])
        sub = np.arange(n * nn)[:: max(1, n * nn // 200)]                        # three starts for a subset: other minima?
        r = pool.starmap(fit_many, [(co, Y[k], P0[k], START[1:]) for k in np.array_split(sub, 24)])
        e2, o2 = np.vstack([x[0] for x in r]), np.vstack([x[1] for x in r])
        other = (np.abs(e2[:, 2] - est[sub, 2]) > 0.05)
        err = est[:, 2] - qq[:, 2]
        e = stats(err, bound, group)
        inside = ok[:, 1] > 0
        e.update(failed=int(np.sum(ok[:, 0] == 0)), outside_training_box=int(np.sum(~inside)), rms_inside_box=float(np.sqrt(np.mean(err[inside] ** 2))),
                 multistart_fits=len(sub), multistart_other_angle=int(other.sum()), multistart_better=int(np.sum(o2[:, 2] < ok[sub, 2] - 0.01)))
        out['cases'][name] = e
        print(name, {k: (np.round(v, 4).tolist() if k != 'fits' else v) for k, v in e.items()}, round(time.time() - t0), 's', flush=True)
        return err

    with Pool(8) as pool:
        run('femwell data', truth, Yt, N_NOISE, N_TRUTH)
        run('polynomial data, same truths', truth, np.einsum('nib,ibk->nik', basis(to_z(inputs(truth)) / BOX), co), N_NOISE, N_TRUTH)
        q = truths(np.random.default_rng([SEED, 9]), N_SUR)
        run('polynomial data, new truths', q, np.einsum('nib,ibk->nik', basis(to_z(inputs(q)) / BOX), co), 1)
    json.dump(out, open(os.path.join(OUT, 'mc.json'), 'w'), indent=1)


if __name__ == '__main__':
    {'design': design, 'fit': fit}[sys.argv[1]]()
