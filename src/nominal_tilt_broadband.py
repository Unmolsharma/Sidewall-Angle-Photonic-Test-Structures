"""
Broadband ring readout: every resonance of a 100 um ring between 1500 and 1600 nm located to 1 pm (independent errors,
known orders and circumference), instead of n_eff plus one free spectral range.

Observable of resonance m: lambda_m with m lambda_m = n_eff(lambda_m) L, so d lambda_m = lambda_m / n_g(lambda_m) d n_eff(lambda_m).
n_eff and its derivatives at nine wavelengths (1500-1600 nm) are interpolated with a polynomial in wavelength (degree 5; the
result with degree 4 is stored as a check). Parameters: stage D with realistic priors. Material dispersion enters as
delta n(lambda) = c0 + c1 x + c2 x^2, x = (lambda - 1550 nm)/50 nm, for silicon and oxide separately; c0 has the realistic
prior, c1 and c2 are (known) fixed at zero, (free) unknown without prior, or (prior) given the realistic prior of c0.

Run from src/ (main environment):  python nominal_tilt_broadband.py
Reads results/nominal_tilt/cache/solves.jsonl; writes results/nominal_tilt/data/broadband.json
"""
import json
import os

import numpy as np

import nominal_tilt_core as c

ed = c.ed
WL = np.array(c.BANDS[9])
SIG = 1e-6            # um
L = 100.0             # um
PRI = dict(d=2.0, nsi=0.1, nox=1.0)


def curves(rows, u, a0, imposed, deg, f=1.0, mesh='r12'):
    x = (WL - 1.55) / 0.05
    fit = lambda y: np.polynomial.Polynomial.fit(x, y, deg, domain=[-1, 1])
    n0 = fit(np.array(c.solve_row(rows, u, a0, band=9, mesh=mesh)['n']))
    D = {}
    for p in c.P:
        if p == 's' and u.startswith('strip'):
            continue
        h = f * c.H[p]
        up, dn = (np.array(c.solve_row(rows, u, a0, {p: s * h}, band=9, mesh=mesh)['n']) for s in (1, -1))
        D[p] = (up - dn) / (2 * h)
    if 's' in D:
        D['t_d'] = D['t'] + D['s']
    if imposed and u.startswith('strip'):
        assert a0 == 0
        D['a'] = -220 * np.radians(1) * D['w']
    return n0, {p: fit(v) for p, v in D.items()}


def ring_rows(n0, D, uid):
    """Whitened rows: one per resonance; also x, and the row per pm of a wavelength error common to the ring."""
    x = np.linspace(-1, 1, 20001)
    lam = 1.55 + 0.05 * x
    n = n0(x)
    order = n * L / lam                           # falls with wavelength
    ms = np.arange(np.ceil(order[-1]), np.floor(order[0]) + 1)
    lm = np.interp(ms[::-1], order[::-1], lam[::-1])
    xm = (lm - 1.55) / 0.05
    ng = n0(xm) - lm * n0.deriv()(xm) / 0.05
    g = lm / ng / SIG
    cols = {p: v(xm) * g for p, v in D.items()}
    rib = uid.startswith('rib')
    out = dict(w=cols['w'], t=cols['t_d'] if rib else cols['t'], nsi=cols['nsi'], nox=cols['nox'])
    out['ar' if rib else 'a'] = cols['a']
    if rib:
        out['d'] = -cols['s']
    return out, xm, lm * n0(xm) / ng / (1.55 * n0(0) / (n0(0) - 1.55 * n0.deriv()(0) / 0.05))


def bound(rows, units, a0, disp='free', imposed=False, deg=5, f=1.0, ring_err_pm=0.0, mesh='r12'):
    base = ['w', 't', 'a', 'd', 'ar', 'nsi', 'nox']
    extra = [] if disp == 'known' else ['nsi1', 'nsi2', 'nox1', 'nox2']
    pars = base + extra
    J = []
    nres = {}
    for u in units:
        n0, D = curves(rows, u, a0, imposed, deg, f, mesh)
        r, x, e = ring_rows(n0, D, u)
        nres[u] = len(x)
        for m in ('nsi', 'nox'):
            r[m + '1'], r[m + '2'] = r[m] * x, r[m] * x ** 2
        A = np.column_stack([r.get(p, np.zeros(len(x))) for p in pars])
        if ring_err_pm:
            A = np.linalg.solve(np.linalg.cholesky(np.eye(len(x)) + ring_err_pm ** 2 * np.outer(e, e)), A)
        J.append(A)
    J = np.vstack(J)
    keep = [j for j in range(len(pars)) if np.any(J[:, j])]
    if not any(u.startswith('strip') for u in units):
        return np.inf, nres
    pr = dict(PRI, **({k: PRI[k[:3]] for k in extra} if disp == 'prior' else {}))
    P = [np.eye(len(pars))[pars.index(p)] / s for p, s in pr.items() if pars.index(p) in keep]
    Jt = np.vstack([J] + P)[:, keep]
    return ed.marginal_std(Jt, keep.index(pars.index('a'))), nres


def main():
    rows = c.load()
    best = json.load(open(os.path.join(c.DATA, 'search.json')))['5']['strips_only|ring']
    best = best[max(best, key=int)]['set']
    S = {'one rib 500, slab 50': c.TE + ['rib_TE_500_slab50'], 'one rib 500, slab 90': c.TE + ['rib_TE_500_slab90'], 'two-width, slab 50': c.TWO,
         'two-width, slab 90': c.TE + ['rib_TE_300_slab90', 'rib_TE_500_slab90'],
         'strips TE': c.TE, 'strips TE+TM': c.TE + c.TM, 'best strips-only set': best}
    out = {}
    for a0 in (0, 5):
        for name, units in S.items():
            e = {}
            for disp in ('known', 'prior', 'free'):
                e[disp] = bound(rows, units, a0, disp, imposed=(a0 == 0))[0]
            e['free, polynomial degree 4'] = bound(rows, units, a0, 'free', imposed=(a0 == 0), deg=4)[0]
            if a0 == 0:
                e['free, strip relation not imposed (numerical floor)'] = bound(rows, units, a0, 'free')[0]
            for lab, kw in (('free, h/2', dict(f=0.5)), ('free, mesh r8', dict(mesh='r8'))):
                try:
                    e[lab] = bound(rows, units, a0, 'free', imposed=(a0 == 0), **kw)[0]
                except KeyError:
                    e[lab] = None
            for q in (1, 5, 10, 50):
                e[f'free, ring error {q} pm'] = bound(rows, units, a0, 'free', imposed=(a0 == 0), ring_err_pm=q)[0]
            e['resonances per ring'] = bound(rows, units, a0)[1]
            out.setdefault(str(a0), {})[name] = e
            print(a0, name, {k: (v if isinstance(v, dict) else v if v is None else round(v, 5)) for k, v in e.items()}, flush=True)
    c.dump('broadband.json', out)


if __name__ == '__main__':
    main()
