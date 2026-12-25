"""
Monte Carlo of the ten TE+TM strips for the full realistic case (final_checks_mc.py plus unknown dispersion slopes and the
trends of width and angle with drawn width), for 1 and 10 copies, and with the true tilt held at 5 deg or spread about it.

    python final_checks_mc_full.py        -> data/mc_full.json     (about a minute)

Data and fit both use the polynomial of final_checks_mc.py, which was trained on femwell solves; on the same truths it gave
the same error as femwell data. Copies: every copy has its own local offsets, and the fit sees the mean of the copies.
Unknowns: the 38 of final_checks_mc.py, then nsi_slope, nox_slope, w_trend, a_trend.
"""
import json
import os
import time
from multiprocessing import Pool

import numpy as np
from scipy.optimize import least_squares

import final_checks_mc as m
import wall_shape_analysis as wa
import wall_shape_core as w

X10 = np.array([(m.c.unit(u)[2] - 500) / 100 for u in m.U])
CASE = {'shape and local variation': dict(shape=wa.P(2), sd=w.MOD), 'realistic': wa.REAL}
NT = 2000


def surrogate():
    D = json.load(open(os.path.join(m.OUT, 'mc_design.json')))
    rows = {r['key']: r for r in map(json.loads, open(os.path.join(m.OUT, '..', 'cache', 'mc.jsonl'), encoding='utf-8'))}
    co = []
    for u in m.U:
        _, pol, W, _ = m.c.unit(u)
        tr = [q for q in D['solves'] if (q['pol'], q['W'], q['role']) == (pol, W, 'train') and not q['test']]
        Y = np.array([m.c.nng(rows[f'train|{pol}|{W}|' + ','.join(f'{v:+.6f}' for v in q['x'])]['n']) / m.SN for q in tr])
        co.append(np.linalg.lstsq(m.basis(m.to_z([q['x'] for q in tr]) / m.BOX), Y, rcond=None)[0])
    return np.array(co)


def slope_cols():
    s = w.Set(m.U, 5)
    return np.array([[-1.55 * s.D[u][1.0][k][0] / 0.05 / m.SN[1] for k in ('nsi', 'nox')] for u in m.U])


def predict(q, co, sl):
    x = m.inputs(q[..., :38])
    x[..., 0] += q[..., 40, None] * X10
    x[..., 2] += q[..., 41, None] * X10
    y = np.einsum('...ib,ibk->...ik', m.basis(m.to_z(x) / m.BOX), co)
    y[..., 1] += q[..., 38:40] @ sl.T
    return y


def fit_many(co, sl, Y, P0, full, N, sc):
    """Y: data in units of the one-copy readout error, mean of N copies."""
    pri = np.r_[m.PRI, [np.inf, np.inf], w.TREND]
    pri[8:38] /= np.sqrt(N)
    free = np.ones(42, bool)
    free[38:] = full
    use = np.isfinite(pri) & free
    R, g = np.arange(10), np.sqrt(N)

    def fj(v, y, p0):
        q = np.zeros(42)
        q[free] = v * sc[free]
        x = m.inputs(q[:38])
        x[:, 0] += q[40] * X10
        x[:, 2] += q[41] * X10
        a, t = 5 + x[:, 2], 220 + x[:, 1]
        B, G = m.basis(m.to_z(x) / m.BOX, True)
        r = np.einsum('ib,ibk->ik', B, co)
        r[:, 1] += sl @ q[38:40]
        gz = np.einsum('ibz,ibk->ikz', G, co) / m.BOX
        tn, dtn = np.tan(np.radians(a)), np.radians(1) / np.cos(np.radians(a)) ** 2
        gx = np.concatenate([gz[..., :1], gz[..., 5:6] - gz[..., :1] * tn[:, None, None], gz[..., 1:2] - gz[..., :1] * (t * dtn)[:, None, None],
                             gz[..., 6:8], gz[..., 2:5]], -1)
        J = np.zeros((10, 2, 42))
        J[..., :8] = gx
        for k in range(3):
            J[R, :, 8 + 3 * R + k] = gx[..., k]
        J[:, 1, 38:40] = sl
        J[..., 40], J[..., 41] = gx[..., 0] * X10[:, None], gx[..., 2] * X10[:, None]
        return np.r_[(g * (r - y)).ravel(), ((q - p0) / pri)[use]], (np.vstack([g * J.reshape(20, 42), np.diag(1 / pri)[use]]) * sc)[:, free]

    out = []
    for y, p0 in zip(Y, P0):
        s = least_squares(lambda v: fj(v, y, p0)[0], np.zeros(free.sum()), jac=lambda v: fj(v, y, p0)[1], x_scale='jac', max_nfev=200)
        q = np.zeros(42)
        q[free] = s.x * sc[free]
        out.append(np.r_[q[2], s.status > 0, np.all(np.abs(m.to_z(m.inputs(q[:38]))) <= 1.05 * m.BOX)])
    return np.array(out)


def main():
    t0, co, sl, out = time.time(), surrogate(), slope_cols(), {}
    with Pool(8) as pool:
        for ci, (case, kw) in enumerate(CASE.items()):
            full = case == 'realistic'
            for N in (1, 10):
                s = w.Set(m.U, 5)
                names, A, P, _ = s.system(**dict(kw, N=N))
                F = np.vstack(A + P)
                C, bound = np.linalg.inv(F.T @ F), s.bound(**dict(kw, N=N))
                i0 = [names.index(k) for k in ('w', 't', 'a', 'nsi', 'nox')]
                sc = np.r_[np.sqrt(np.diag(C))[i0], m.PRI[5:], np.sqrt(np.diag(C))[[names.index(k) for k in ('nsi_slope', 'nox_slope')]] if full else [1, 1], w.TREND]
                for fixed in (True, False):
                    rng = np.random.default_rng([m.SEED, 11, ci, N, fixed])
                    q = np.zeros((NT, 42))
                    q[:, :5] = rng.multivariate_normal(np.zeros(5), C[np.ix_(i0, i0)], size=NT)
                    if fixed:                                     # tilt exactly 5 deg; width shifted along, so mid-height width keeps its spread
                        q[:, 0] -= q[:, 2] * C[i0[0], i0[2]] / C[i0[2], i0[2]]
                        q[:, 2] = 0
                    q[:, 5:8] = rng.normal(0, 2, (NT, 3))
                    if full:
                        q[:, 40:] = rng.normal(size=(NT, 2)) * w.TREND
                    Y = np.zeros((NT, 10, 2))
                    for _ in range(N):
                        p = q.copy()
                        p[:, 8:38] = (rng.normal(size=(NT, 10, 3)) * np.array(w.MOD)).reshape(NT, 30)
                        Y += (predict(p, co, sl) + rng.standard_normal((NT, 10, 2))) / N
                    P0 = np.zeros((NT, 42))
                    P0[:, 3:5] = q[:, 3:5] + rng.standard_normal((NT, 2)) * m.PRI[3:5]
                    r = np.vstack(pool.starmap(fit_many, [(co, sl, Y[k], P0[k], full, N, sc) for k in np.array_split(np.arange(NT), 32)]))
                    e = m.stats(r[:, 0] - q[:, 2], bound)
                    e.update(failed=int((r[:, 1] == 0).sum()), outside_training_box=int((r[:, 2] == 0).sum()))
                    key = f"{case}, {N} cop{'y' if N == 1 else 'ies'}, tilt {'5 deg' if fixed else 'spread'}"
                    out[key] = e
                    print(key, {k: np.round(v, 3).tolist() for k, v in e.items()}, round(time.time() - t0), 's', flush=True)
    json.dump(out, open(os.path.join(m.OUT, 'mc_full.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
