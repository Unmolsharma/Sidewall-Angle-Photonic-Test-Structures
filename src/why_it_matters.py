"""
Why the angle matters: prediction of other devices with the angle fitted or fixed, a handbook value used as a prior,
angle maps relative to the wafer average, and TE and TM read from one ring. Linear estimates in the realistic case at 5 deg,
from saved femwell derivatives only (no new solves).

    python why_it_matters.py        -> results/why_it_matters/data/why.json and REPORT.md     (from src/, main environment)

Prediction. The rings of the ten strips give the shared unknowns q (width, thickness, angle, indices, wall shapes, slopes,
trends). The resonance of another device is g.q. Fitted: its error is sqrt(g C g), C the covariance of the fit. Fixed: the
angle is held at the handbook value; if the true angle is d degrees away, the error is sqrt(g C0 g + (b d)^2), where b is the
resonance error per degree that the fit cannot remove. In this linear model both are equal at d = bound on the angle.
The device's own local offsets add the same amount to both and are reported separately. The rib shares the width offset, wall
angle, film thickness and indices of the strips. As everywhere in the paper, the wall shapes of a rib are its own, so the
strips say nothing about them; what they add to both errors is reported separately. 'rib, shapes of the strips' is a side
check with the opposite assumption (one shape for both etches); the paper does not use it.
"""
import json
import os

import numpy as np

import wall_shape_analysis as wa
import wall_shape_core as w

c, ed, rf = w.c, w.ed, w.rf
OUT = os.path.join(c.REPO, 'results', 'why_it_matters')
A0, NS, RIB, STRIP = 5, (1, 10, 30), 'rib_TE_500_slab50', 'strip_TE_500'
FOUR = ['strip_TE_400', 'strip_TE_600', 'strip_TM_400', 'strip_TM_600']
ETCH_SD = 2.0
GRID = [round(0.1 * k, 1) for k in range(31)]


def fit(s, N=1, kw=None, a_prior=None):
    names, A, P, _ = s.system(**dict(kw or wa.REAL, N=N))
    F = np.vstack(A + P)
    if a_prior:
        r = np.zeros(len(names))
        r[names.index('a')] = 1 / a_prior
        F = np.vstack([F, r])
    return names, F


def cov(F):
    n = np.linalg.norm(F, axis=0)
    Q, R = np.linalg.qr(F / n)
    Ri = np.linalg.inv(R) / n[:, None]
    return Ri @ Ri.T


def device(names, uid, rib_shapes):
    """Resonance shift (pm) of a 500 nm device per unit of each fitted unknown; the trends vanish at 500 nm."""
    D, NG = c.dset(w.rows(), [uid], A0)
    d, pm = D[uid][1.0], 1.55e6 / NG[uid]
    rib = uid.startswith('rib')
    g = np.zeros(len(names))
    for i, n in enumerate(names):
        if n in ('w', 'a', 'nsi', 'nox'):
            g[i] = d[n][0]
        elif n == 't':
            g[i] = d['t_d' if rib else 't'][0]
        elif n.endswith(':strip') and (not rib or rib_shapes):
            g[i] = w.shape_col(uid, A0, n.split(':')[0])[0]
    own = pm * np.sqrt(sum((sd * d[k][0]) ** 2 for sd, k in zip(w.MOD, ('w', 't_d' if rib else 't', 'a'))))
    return g * pm, float(own), float(-d['s'][0] * pm) if rib else None


def predict(s):
    out = {}
    for lab, uid, rs in (('strip', STRIP, False), ('rib', RIB, False), ('rib, shapes of the strips', RIB, True)):
        for N in (1, 10):
            names, F = fit(s, N)
            g, own, etch = device(names, uid, rs)
            C, ia = cov(F), names.index('a')
            keep = [i for i in range(len(names)) if i != ia]
            C0 = cov(F[:, keep])
            x = np.linalg.lstsq(F[:, keep], F[:, ia], rcond=None)[0]           # what the other unknowns absorb per degree
            b = float(g[keep] @ x - g[ia])                                       # predicted minus true, pm per degree
            fitted, base = float(np.sqrt(g @ C @ g)), float(np.sqrt(g[keep] @ C0 @ g[keep]))
            e = dict(error_per_degree_pm=b, fitted_error_pm=fitted, fixed_error_pm_if_handbook_right=base, angle_bound_deg=float(np.sqrt(C[ia, ia])),
                     crossover_deg=float(np.sqrt(fitted ** 2 - base ** 2) / abs(b)), own_local_variation_pm=own,
                     fixed_error_pm={f'{d:g}': float(np.hypot(base, b * d)) for d in GRID})
            if etch is not None:
                e['own_wall_shape_pm'] = float(1.55e6 / c.dset(w.rows(), [uid], A0)[1][uid] * 2 * np.sqrt(sum(w.shape_col(uid, A0, q)[0] ** 2 for q in w.S20)))
                e['etch_depth_pm_per_nm'] = etch
                e['etch_depth_error_pm'] = abs(etch) * ETCH_SD
                e['fitted_error_pm_with_etch_error'] = float(np.hypot(fitted, etch * ETCH_SD))
                e['fixed_error_pm_with_etch_error'] = {f'{d:g}': float(np.sqrt(base ** 2 + (b * d) ** 2 + (etch * ETCH_SD) ** 2)) for d in GRID}
            out.setdefault(lab, {})[str(N)] = e
    return out


def shared(s, units, N):
    """Bound when TE and TM of one width are read from the same ring: one local offset for both."""
    names, _, P, _ = s.system(**wa.REAL)
    one = {}
    for b in s.bl:
        one.setdefault(c.unit(b['uid'])[2], []).append(b)
    full = {b['uid']: J for b, J in zip(s.bl, jac(s))}
    A = []
    for bs in one.values():
        J, D = np.vstack([full[b['uid']] for b in bs]), np.vstack([b['D'] for b in bs])
        S = np.diag(np.concatenate([np.diag(b['S']) for b in bs]))
        A.append(rf.whiten(J, (S + D @ np.diag(np.square(w.MOD)) @ D.T) / N))
    return ed.marginal_std(np.vstack(A + P), names.index('a'))


def jac(s):
    """Unwhitened Jacobian blocks of the realistic system."""
    _, A, _, V = s.system(**wa.REAL)
    out = []
    for a, v in zip(A, V):
        d = np.sqrt(np.diag(v))
        out.append(d[:, None] * (np.linalg.cholesky(v / np.outer(d, d)) @ a))
    return out


def main():
    ten, four = w.Set(w.STRIPS, A0), None
    R = dict(prediction=predict(ten))
    R['handbook_prior'] = {f'{p} deg': {str(N): (lambda n, F: ed.marginal_std(F, n.index('a')))(*fit(ten, N, a_prior=p)) for N in NS} for p in (1, 2, 3)}
    R['handbook_prior']['none'] = {str(N): ten.bound(**dict(wa.REAL, N=N)) for N in NS}
    # Many dies: everything common to the wafer cancels in the difference to the average, which leaves w, t and a per die.
    names = ten.params
    keep = [names.index(k) for k in ('w', 't', 'a')]
    R['wafer_map'] = {str(N): ed.marginal_std(np.vstack([rf.whiten(b['J'][:, keep], rf.V_of(b, N, w.MOD)) for b in ten.bl]), 2) for N in NS}
    R['same_ring'] = {'ten measurements, five rings': {str(N): shared(ten, w.STRIPS, N) for N in NS}}
    R['separate_rings'] = {'ten rings': R['handbook_prior']['none']}
    four = w.Set(FOUR, A0)
    R['same_ring']['four measurements, two rings'] = {str(N): shared(four, FOUR, N) for N in NS}
    R['separate_rings']['four rings'] = {str(N): four.bound(**dict(wa.REAL, N=N)) for N in NS}
    P = R['prediction']
    exp = [('strip error per degree (pm), 1 copy', 50, abs(P['strip']['1']['error_per_degree_pm'])), ('strip error per degree (pm), 10 copies', 36, abs(P['strip']['10']['error_per_degree_pm']))]
    exp += [(f'{k}, error per degree (pm), {N} cop{"y" if N == "1" else "ies"} [630-660]', 645, abs(P[k][N]['error_per_degree_pm'])) for k in P if k != 'strip' for N in ('1', '10')]
    exp += [('etch depth (pm per nm)', 670, abs(P['rib']['1']['etch_depth_pm_per_nm'])), ('crossover (deg), 1 copy', 1.5, P['strip']['1']['crossover_deg']), ('crossover (deg), 10 copies', .58, P['strip']['10']['crossover_deg']),
            ('2 deg handbook prior, 1 copy', 1.22, R['handbook_prior']['2 deg']['1']), ('2 deg handbook prior, 10 copies', .56, R['handbook_prior']['2 deg']['10'])]
    exp += [(f'wafer map, {N}', v, R['wafer_map'][N]) for N, v in (('1', 1.04), ('10', .33), ('30', .19))]
    exp += [(f'{k}, {N}', v, R['same_ring'][k][N]) for k, q in (('four measurements, two rings', (1.66, .62)), ('ten measurements, five rings', (1.51, .58))) for N, v in zip(('1', '10'), q)]
    R['comparison'] = [dict(quantity=a, independent=b, here=float(v), difference_percent=float(100 * (v / b - 1)), agrees=bool(abs(v / b - 1) <= .1)) for a, b, v in exp]
    json.dump(R, open(os.path.join(OUT, 'data', 'why.json'), 'w'), indent=1)
    for q in R['comparison']:
        print(f"{q['quantity']:62s} {q['independent']:8} {q['here']:9.4g} {q['difference_percent']:+6.1f}% {'' if q['agrees'] else 'DISAGREES'}")
    for k, v in P.items():
        for N, e in v.items():
            print(k, N, {a: round(b, 3) for a, b in e.items() if not isinstance(b, dict)})
    print({k: R[k] for k in ('handbook_prior', 'wafer_map', 'same_ring', 'separate_rings')})
    L = ['<!-- generated by src/why_it_matters.py; do not edit -->', '# Why the angle matters', '', 'Realistic case at 5 deg, ten strips unless stated. Linear estimates from saved derivatives; no new solves.', '',
         '## Check against the independent estimates (limit 10%)', '', '| quantity | independent | here | difference | agrees |', '|---|---|---|---|---|']
    L += [f"| {q['quantity']} | {q['independent']} | {q['here']:.4g} | {q['difference_percent']:+.1f}% | {'yes' if q['agrees'] else 'NO: not used in the paper'} |" for q in R['comparison']]
    L += ['', '## Prediction of a 500 nm device (pm)', '', '| device | copies | error per degree | angle fitted | angle fixed, handbook right | fixed, 1 deg wrong | fixed, 3 deg wrong | crossover (deg) | own local variation |', '|---|---|---|---|---|---|---|---|---|']
    L += [f"| {k} | {N} | {e['error_per_degree_pm']:.1f} | {e['fitted_error_pm']:.0f} | {e['fixed_error_pm_if_handbook_right']:.0f} | {e['fixed_error_pm']['1']:.0f} | {e['fixed_error_pm']['3']:.0f} | {e['crossover_deg']:.2f} | {e['own_local_variation_pm']:.0f} |" for k, v in P.items() for N, e in v.items()]
    e = P['rib']['10']
    L += ['', f"Rib: {abs(e['etch_depth_pm_per_nm']):.0f} pm per nm of etch depth, so {e['etch_depth_error_pm']:.0f} pm for a 2 nm error; its own wall shapes (2 nm priors) add {e['own_wall_shape_pm']:.0f} pm. Both add in quadrature to the fitted and to the fixed case and do not move the crossover."]
    for t, k in (('Handbook value as a prior (deg)', 'handbook_prior'), ('TE and TM from the same ring (deg)', 'same_ring'), ('Separate rings (deg)', 'separate_rings')):
        L += ['', f'## {t}', '', '| case | 1 copy | 10 copies | 30 copies |', '|---|---|---|---|'] + [f"| {a} | {v['1']:.3f} | {v['10']:.3f} | {v['30']:.3f} |" for a, v in R[k].items()]
    v = R['wafer_map']
    L += ['', '## Angle of one die relative to the wafer average (deg)', '', f"{v['1']:.3f}, {v['10']:.3f}, {v['30']:.3f} for 1, 10, 30 copies. Limit of many dies; everything common to the wafer cancels in the difference."]
    open(os.path.join(OUT, 'REPORT.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
    return R


if __name__ == '__main__':
    main()
