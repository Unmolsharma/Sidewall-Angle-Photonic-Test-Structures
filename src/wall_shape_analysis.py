"""
Part A of the wall-shape study. Main environment, from src/:  python wall_shape_analysis.py bounds|bias|copies|checks|tilts|gap
Writes results/wall_shape/data/<name>.json. Ring only, 1 pm, stage D, realistic priors.
"""
import sys

import numpy as np

import wall_shape_core as w

c = w.c
SETS = {'ten strips TE+TM': w.STRIPS, 'five strips TE': c.TE, 'best eight strips': w.BEST8, 'two-width': c.TWO}
P = lambda x, L=20: {k: x for k in ('bow', f'foot{L}', f'round{L}')}
REAL = dict(shape=P(2), slopes=True, trends=w.TREND, sd=w.MOD)
CASES = {'shape known': {}, 'shape prior 1 nm': dict(shape=P(1)), 'shape prior 2 nm': dict(shape=P(2)), 'shape prior 5 nm': dict(shape=P(5)),
         'shape free': dict(shape=P(None)), 'local variation': dict(sd=w.MOD), 'shape prior 2 nm + local variation': dict(shape=P(2), sd=w.MOD),
         'dispersion slopes free': dict(slopes=True)}
CASES.update({f'realistic, {N} cop' + ('y' if N == 1 else 'ies'): dict(REAL, N=N) for N in (1, 10, 30)})
CLAIM = {('ten strips TE+TM', 5): {'shape known': .030, 'shape prior 1 nm': .18, 'shape prior 2 nm': .35, 'shape prior 5 nm': .77, 'shape free': 1.66,
                                   'shape prior 2 nm + local variation': 1.36, 'realistic, 1 copy': 1.5, 'realistic, 10 copies': .58, 'realistic, 30 copies': .44},
         ('ten strips TE+TM', 2): {'realistic, 1 copy': 3.2, 'realistic, 10 copies': 1.1, 'realistic, 30 copies': .69},
         ('two-width', 5): {'shape known': .22, 'shape prior 2 nm': .54, 'shape prior 2 nm + local variation': 3.2, 'dispersion slopes free': .45,
                            'realistic, 1 copy': 5.2, 'realistic, 10 copies': 3.2, 'realistic, 30 copies': 2.7}}


def bounds():
    out, cmp_ = {}, []
    for a0 in (5, 2):
        for name, u in SETS.items():
            s = w.Set(u, a0)
            e = {k: s.bound(**kw) for k, kw in CASES.items()}
            for L in (10, 40):
                for x in (1, 2, 5, None):
                    e[f'decay {L} nm, ' + (f'prior {x} nm' if x else 'free')] = s.bound(shape=P(x, L))
            for sh in w.S20:
                e[f'only {sh}, prior 2 nm'] = s.bound(shape={sh: 2})
            out.setdefault(str(a0), {})[name] = e
            for k, v in CLAIM.get((name, a0), {}).items():
                cmp_.append(dict(set=name, a0=a0, case=k, independent=v, here=e[k], difference_percent=100 * (e[k] / v - 1)))
    for q in cmp_:
        print(f"{q['a0']} {q['set']:18s} {q['case']:38s} {q['independent']:6} {q['here']:8.4f} {q['difference_percent']:+6.1f}%")
    w.dump('bounds.json', dict(bounds=out, comparison=cmp_))


def bias():
    out = {}
    for a0 in (5, 2):
        for name, u in SETS.items():
            s = w.Set(u, a0)
            for fam in ('strip', 'rib'):
                if fam == 'rib' and name != 'two-width':
                    continue
                for sh in ('bow', 'foot10', 'foot20', 'foot40', 'round10', 'round20', 'round40'):
                    out.setdefault(str(a0), {}).setdefault(name, {})[f'{sh} on {fam}s'] = dict(
                        shared_fit=s.bias(sh, fam), fit_weighted_for_local_variation=s.bias(sh, fam, sd=w.MOD))
            print(a0, name, {k: [round(x, 3) for x in v.values()] for k, v in out[str(a0)][name].items()}, flush=True)
    w.dump('bias.json', out)


def copies():
    out = {}
    for a0 in (5, 2):
        for name, u in SETS.items():
            s = w.Set(u, a0)
            q = dict(shape=P(2), sd=w.MOD)
            e = {}
            for lab, kw in (('shape prior 2 nm + local variation', q), ('realistic', REAL)):
                e[lab] = dict(copies_for_1_deg=s.copies(1.0, **kw), copies_for_0p5_deg=s.copies(0.5, **kw),
                              floor_many_copies=s.bound(N=1e6, **kw), bound={str(N): s.bound(N=N, **kw) for N in (1, 2, 3, 5, 10, 30, 100)})
            out.setdefault(str(a0), {})[name] = e
            print(a0, name, {k: (v['copies_for_1_deg'], v['copies_for_0p5_deg'], round(v['floor_many_copies'], 3)) for k, v in e.items()}, flush=True)
    w.dump('copies.json', out)


def checks():
    out = {}
    K = ('shape known', 'shape prior 2 nm', 'shape free', 'shape prior 2 nm + local variation', 'realistic, 1 copy', 'realistic, 10 copies', 'realistic, 30 copies')
    V = {'standard': {}, 'shape step 1 nm': dict(amp=1.0), 'shape columns r8': dict(mesh='r8'), 'trapezoid h/2': dict(base=dict(f=.5)),
         'trapezoid 2h': dict(base=dict(f=2.)), 'trapezoid r8': dict(base=dict(mesh='r8')), 'all r8': dict(mesh='r8', base=dict(mesh='r8')),
         'trapezoid domain x1.5': dict(base=dict(dom=1.5)), 'trapezoid remeshed': dict(base=dict(method='remesh'))}
    for name in ('ten strips TE+TM', 'two-width'):
        for lab, kw in V.items():
            s = w.Set(SETS[name], 5, **kw)
            out.setdefault(name, {})[lab] = {k: s.bound(**CASES[k]) for k in K}
            print(name, lab, [round(v, 4) for v in out[name][lab].values()], flush=True)
    col = {}
    for u in c.TWO + c.TM:
        for sh in ('foot20', 'round20', 'foot10', 'round10', 'bow'):
            for m in ('r8', 'r5'):
                try:
                    a, b = w.shape_col(u, 5, sh), w.shape_col(u, 5, sh, mesh=m)
                except KeyError:
                    continue
                col.setdefault(sh, {}).setdefault(m, {})[u] = [float(100 * (x / y - 1)) for x, y in zip(a, b)]
    out['column_difference_percent_r12_vs_finer'] = col
    out['worst'] = {sh: {m: max(abs(v[0]) for v in e.values()) for m, e in q.items()} for sh, q in col.items()}
    print(out['worst'])
    w.dump('checks.json', out)


def tilts():
    """Ideal and realistic bounds against the nominal tilt, and against the shape prior."""
    out = dict(tilt={}, prior={})
    for a0 in (0, 2, 3, 5, 8):
        for name, u in SETS.items():
            s = w.Set(u, a0)
            out['tilt'].setdefault(name, {})[str(a0)] = {k: s.bound(**CASES[k]) for k in ('shape known', 'dispersion slopes free', 'local variation', 'shape prior 2 nm',
                                                          'shape prior 2 nm + local variation', 'realistic, 1 copy', 'realistic, 10 copies', 'realistic, 30 copies')}
            print(a0, name, {k: round(v, 3) for k, v in out['tilt'][name][str(a0)].items()}, flush=True)
    for name in ('ten strips TE+TM', 'two-width'):
        s = w.Set(SETS[name], 5)
        out['prior'][name] = {f'{x:g}': dict(shared=s.bound(shape=P(x)), local=s.bound(shape=P(x), sd=w.MOD)) for x in (.01, .03, .1, .2, .3, .5, 1, 2, 3, 5, 10, 20)}
    w.dump('tilts.json', out)


def gap():
    """Which model choice could explain the realistic two-width difference (6.6 here, 5.2 independent)?"""
    s = w.Set(c.TWO, 5)
    T = w.Set(w.STRIPS, 5)
    out = {}
    V = {'as specified': {}, 'no trends': dict(trends=None), 'dispersion slopes known': dict(slopes=False), 'shape known': dict(shape=None)}
    V.update({f'slope prior {x:g}e-3 per 50 nm': dict(slope_prior=x) for x in (.1, .2, .3, .5, .7, 1, 3, 10)})
    for lab, k in V.items():
        out[lab] = {n: {str(N): q.bound(**{**REAL, **k}, N=N) for N in (1, 10, 30)} for n, q in (('two-width', s), ('ten strips TE+TM', T))}
        print(f'{lab:32s}', {n: [round(x, 3) for x in e.values()] for n, e in out[lab].items()}, flush=True)
    lab = 'readout noise not averaged by copies'
    out[lab] = {n: {str(N): q.bound(**REAL, N=N, average_readout=False) for N in (1, 10, 30)} for n, q in (('two-width', s), ('ten strips TE+TM', T))}
    q = dict(shape=P(2), sd=w.MOD, average_readout=False)
    out['copies for 1 deg, readout noise not averaged'] = {n: {str(a): w.Set(u, a).copies(1.0, **q) for a in (5, 2)} for n, u in (('two-width', c.TWO), ('ten strips TE+TM', w.STRIPS))}
    print(out[lab], out['copies for 1 deg, readout noise not averaged'])
    w.dump('gap.json', out)


if __name__ == '__main__':
    for q in sys.argv[1:]:
        globals()[q]()
