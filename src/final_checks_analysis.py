"""
Bounds of the last checks. Main environment, from src/:  python final_checks_analysis.py extra|drivers|noise|readout|search|copies|tilts|no_tm400|tilt_checks
Writes results/final_checks/data/<name>.json. Model of wall_shape_core.py (ring only, 1 pm, stage D, realistic priors).
A ring error (pm, independent between structures, the same in every copy) shifts the resonance, so it enters n_eff and
does not average.
"""
import json
import os
import sys

import numpy as np

import wall_shape_analysis as wa
import wall_shape_core as w

c, ed, rf = w.c, w.ed, w.rf
OUT = os.path.join(c.REPO, 'results', 'final_checks')
SETS = {'ten strips TE+TM': w.STRIPS, 'two-width': c.TWO, 'five strips TE': c.TE}
ROUGH = (0.6, 0.2, 0.6)                 # w nm, t nm, a deg
NS = (1, 2, 3, 5, 10, 20, 30, 50, 100)
CLAIM = {'ring error 50 pm': (1.56, .63, .49), 'rough local variation': (2.2, .80, .54)}


def bound(s, N=1, ring_pm=0.0, average_readout=True, **kw):
    names, A, P, V = s.system(N=N, average_readout=average_readout, **kw)
    if ring_pm:
        kw0 = dict(kw, sd=kw.get('sd', (0, 0, 0)))
        B = []
        for b, a, v in zip(s.bl, A, V):
            e = np.array([rf.cal_factor(b, k, b['uid']) * ring_pm for k in b['kinds']])
            d = np.sqrt(np.diag(v))                               # undo the whitening of system(), then whiten with the ring error
            J = np.linalg.cholesky(v / np.outer(d, d)) @ a * d[:, None]
            B.append(rf.whiten(J, v + np.outer(e, e)))
        A = B
    return ed.marginal_std(np.vstack(A + P), names.index('a'))


def dump(name, obj):
    with open(os.path.join(OUT, 'data', name), 'w', encoding='utf-8') as f:
        json.dump(obj, f, indent=1, default=float)
    print('wrote', name, flush=True)


REAL = wa.REAL
VAR = {'realistic': (REAL, {}), 'ring error 50 pm': (REAL, dict(ring_pm=50.0)), 'rough local variation': (dict(REAL, sd=ROUGH), {}),
       'rough local variation + ring error 50 pm': (dict(REAL, sd=ROUGH), dict(ring_pm=50.0)), 'readout not averaged': (REAL, dict(average_readout=False)),
       'ring error 10 pm': (REAL, dict(ring_pm=10.0)), 'rough, readout not averaged': (dict(REAL, sd=ROUGH), dict(average_readout=False)),
       'no local angle variation': (dict(REAL, sd=(.3, .1, 0)), {}), 'only local angle variation': (dict(REAL, sd=(0, 0, .3)), {})}


def extra():
    out = dict(bounds={}, comparison=[])
    for a0 in (5, 2):
        for name, u in SETS.items():
            s = w.Set(u, a0)
            for v, (kw, x) in VAR.items():
                e = [bound(s, N, **x, **kw) for N in (1, 10, 30)]
                out['bounds'].setdefault(str(a0), {}).setdefault(name, {})[v] = dict(zip(('1', '10', '30'), e))
                print(a0, name, v, np.round(e, 3))
                if a0 == 5 and name.startswith('ten') and v in CLAIM:
                    out['comparison'] += [dict(case=v, copies=N, independent=q, here=h, difference_percent=100 * (h / q - 1)) for N, q, h in zip((1, 10, 30), CLAIM[v], e)]
    for q in out['comparison']:
        print(q)
    dump('extra.json', out)


def drivers():
    """Realistic case: which local offset matters? Each one alone, removed and doubled."""
    out = {}
    for a0 in (5, 2):
        for name in ('ten strips TE+TM', 'two-width'):
            s = w.Set(SETS[name], a0)
            e = {'all': REAL['sd'], 'none': (0, 0, 0), 'double all': tuple(2 * v for v in w.MOD)}
            for i, q in enumerate(('width', 'thickness', 'angle')):
                e['only ' + q] = tuple(v if j == i else 0 for j, v in enumerate(w.MOD))
                e['without ' + q] = tuple(0 if j == i else v for j, v in enumerate(w.MOD))
                e['double ' + q] = tuple(2 * v if j == i else v for j, v in enumerate(w.MOD))
            r = {k: {str(N): bound(s, N, **dict(REAL, sd=v)) for N in (1, 10)} for k, v in e.items()}
            out.setdefault(str(a0), {})[name] = r
            print(a0, name, {k: [round(x, 3) for x in v.values()] for k, v in r.items()})
    dump('drivers.json', out)


def noise():
    """Bounds when the resonance is read less precisely (every readout sigma scaled)."""
    out = {}
    for a0 in (5, 2):
        for name in ('ten strips TE+TM', 'two-width'):
            for pm in (1, 4, 10, 100):
                s = w.Set(SETS[name], a0)
                for b in s.bl:
                    b['S'] = b['S'] * pm ** 2
                e = {'ideal': bound(s), **{f'realistic, {N}': bound(s, N, **REAL) for N in (1, 10, 30)}}
                out.setdefault(str(a0), {}).setdefault(name, {})[f'{pm} pm'] = e
                print(a0, name, pm, {k: round(v, 3) for k, v in e.items()})
    dump('noise.json', out)


def readout():
    """Which readout error limits the realistic case: n_eff (resonance position) or n_g (free spectral range)?"""
    out = {}
    V = {'1 pm': (1, 1), 'n_eff 4x worse (Xing level)': (4, 1), 'n_g 4x worse': (1, 4), 'n_eff 100x worse': (100, 1), 'n_eff 500x worse (1.4e-3)': (500, 1),
         'n_g 3x better': (1, 1 / 3), 'n_g 10x better': (1, .1), 'n_g 10x better, n_eff 4x worse': (4, .1), 'n_g perfect': (1, 1e-3)}
    for a0 in (5, 2):
        for name in ('ten strips TE+TM', 'two-width'):
            for lab, f in V.items():
                s = w.Set(SETS[name], a0)
                for b in s.bl:
                    b['S'] = b['S'] * np.outer(f, f)
                e = {'ideal': bound(s), **{f'realistic, {N}': bound(s, N, **REAL) for N in (1, 10, 30)}}
                out.setdefault(str(a0), {}).setdefault(name, {})[lab] = e
                print(a0, name, lab, {k: round(v, 3) for k, v in e.items()})
    dump('readout.json', out)


def search():
    """Exhaustive search over the ten strips, realistic case, and the ten strips with the two ribs added."""
    out = {}
    for a0 in (5, 2):
        full = w.Set(w.STRIPS, a0)
        for N in (1, 10):
            names, A, P, _ = full.system(N=N, **REAL)
            FP = sum(np.outer(p, p) for p in P)
            Fi = [a.T @ a for a in A]
            ia = names.index('a')
            d = np.sqrt(np.diag(sum(Fi) + FP))
            best = {}
            for m in range(1, 1024):
                q = [i for i in range(10) if m >> i & 1]
                F = (sum(Fi[i] for i in q) + FP) / np.outer(d, d)
                ev, U = np.linalg.eigh(F)
                b = np.inf if ev[0] < 1e-13 * ev[-1] else float(np.sqrt(np.sum(U[ia] ** 2 / ev)) / d[ia])
                if b < best.get(len(q), (np.inf,))[0]:
                    best[len(q)] = (b, [w.STRIPS[i] for i in q])
            out.setdefault(str(a0), {})[str(N)] = {str(k): dict(bound=v[0], set=v[1]) for k, v in sorted(best.items())}
            for k, v in sorted(best.items()):
                print(a0, N, k, round(v[0], 3), [x[6:] for x in v[1]])
        no600 = [u for u in w.STRIPS if '600' not in u]
        for lab, u in (('ten strips + two ribs', w.STRIPS + c.TWO[5:]), ('TM only', c.TM), ('no 600 nm strips', no600), ('no TM 400', [u for u in w.STRIPS if u != 'strip_TM_400'])):
            s = w.Set(u, a0)
            out[str(a0)][lab] = {str(N): s.bound(**dict(REAL, N=N)) for N in (1, 10, 30)}
            print(a0, lab, out[str(a0)][lab])
    dump('search.json', out)


def copies():
    out = {}
    for a0 in (5, 2):
        for name in ('ten strips TE+TM', 'two-width'):
            s = w.Set(SETS[name], a0)
            for v in ('realistic', 'rough local variation', 'readout not averaged', 'ring error 50 pm'):
                kw, x = VAR[v]
                out.setdefault(str(a0), {}).setdefault(name, {})[v] = {str(N): bound(s, N, **x, **kw) for N in NS}
    dump('copies.json', out)


def merge():
    """Add the 10 and 15 deg solves to the caches of the earlier studies (in memory only)."""
    r, q = w.rows(), w.shapes()
    for fn, d in (('trapezoid.jsonl', r), ('shape.jsonl', q)):
        for line in open(os.path.join(OUT, 'cache', fn), encoding='utf-8'):
            try:
                e = json.loads(line)
            except json.JSONDecodeError:
                continue
            d[e['key']] = e


def tilts():
    merge()
    K = [k for k in wa.CASES if not k.startswith('shape prior 1') and not k.startswith('shape free')]
    out = {}
    for a0 in (0, 2, 3, 5, 8, 10, 15):
        for name, u in SETS.items():
            s = w.Set(u, a0)
            e = {k: s.bound(**wa.CASES[k]) for k in K}
            for v in ('rough local variation', 'readout not averaged'):
                kw, x = VAR[v]
                e.update({f'{v}, {N}': bound(s, N, **x, **kw) for N in (1, 10, 30)})
            e['copies_for_1_deg_realistic'] = s.copies(1.0, **REAL)
            out.setdefault(name, {})[str(a0)] = e
            print(a0, name, {k: round(v, 4) if v else v for k, v in e.items() if 'realistic' in k or k in ('shape known', 'shape prior 2 nm')}, flush=True)
    rat = {str(a0): {u: c.ratios(c.dset(w.rows(), [u], a0, imposed=False)[0], u) for u in w.STRIPS} for a0 in (0, 2, 5, 8, 10, 15)}
    dump('tilts.json', dict(bounds=out, strip_ratio_neff_ng=rat))


def no_tm400():
    """The strip set without TM 400 nm, whose bend loss grows at large tilts."""
    merge()
    out = {}
    for a0 in (5, 10, 15):
        s = w.Set([u for u in w.STRIPS if u != 'strip_TM_400'], a0)
        out[str(a0)] = {k: s.bound(**wa.CASES[k]) for k in ('shape known', 'realistic, 1 copy', 'realistic, 10 copies')}
        print(a0, out[str(a0)])
    dump('no_tm400.json', out)


def tilt_checks():
    merge()
    out = {}
    for a0 in (10, 15):
        for lab, base in (('standard', None), ('half step', dict(f=.5))):
            s = w.Set(w.STRIPS, a0, base=base)
            out.setdefault(str(a0), {})[lab] = {k: s.bound(**wa.CASES[k]) for k in ('shape known', 'shape prior 2 nm', 'realistic, 1 copy', 'realistic, 10 copies')}
            print(a0, lab, out[str(a0)][lab])
    dump('tilt_checks.json', out)


if __name__ == '__main__':
    for q in sys.argv[1:]:
        globals()[q]()
