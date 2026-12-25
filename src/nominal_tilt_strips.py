"""
Strips at a tilted nominal angle: angle/width ratios, strips-only bounds and the numerical checks on them.
Run from src/ (main environment):  python nominal_tilt_strips.py
Reads results/nominal_tilt/cache/solves.jsonl; writes results/nominal_tilt/data/strips.json
"""
import numpy as np

import nominal_tilt_core as c

ALL = c.TE + c.TM
NO600 = [u for u in ALL if not u.endswith('600')]
SETS = {'TE': c.TE, 'TM': c.TM, 'TE+TM': ALL, 'TE no 600': c.TE[:4], 'TM no 600': c.TM[:4], 'TE+TM no 600': NO600}


def bounds(D):
    return {k: {r: c.bound(u, D, ro) for r, ro in (('ring', c.RING), ('ring_mzi', c.MZI))} for k, u in SETS.items()}


def block(D):
    return dict(ratio_neff={u: c.ratios(D, u)[0] for u in ALL}, ratio_ng={u: c.ratios(D, u)[1] for u in ALL}, bounds=bounds(D))


def main():
    rows = c.load()
    res = {}
    have = lambda a0, **k: c.dset(rows, ALL, a0, **k)
    main_ = {a: have(a)[0] for a in (0, 1, 2, 3, 5, 8) if any(f'moved|r12|1|strip|TM|600|None|a0={a}|' in k for k in rows)}
    variants = {'h': {}, 'h/2': dict(f=0.5), '2h': dict(f=2.0), 'remeshed h': dict(method='remesh'),
                'remeshed h/2': dict(method='remesh', f=0.5), 'remeshed 2h': dict(method='remesh', f=2.0),
                'mesh r8': dict(mesh='r8'), 'domain x1.5': dict(dom=1.5)}
    for a0 in main_:
        res[str(a0)] = {}
        for name, kw in variants.items():
            try:
                D, _ = have(a0, fill=main_[a0] if kw.get('method') or kw.get('mesh') or kw.get('dom') else None, **kw)
                if name != 'h' and not any(k.startswith(f"{kw.get('method', 'moved')}|{kw.get('mesh', 'r12')}|{kw.get('dom', 1):g}|strip|TM|600|None|a0={a0}|") for k in rows):
                    continue
                if name in ('h/2', '2h') and not np.isfinite(c.ratios(D, ALL[-1])[0]):
                    continue
                res[str(a0)][name] = block(D)
            except KeyError as e:
                print('skip', a0, name, e)
    # a0 = 0 residual (computed minus exact angle column) added to the angle column at a0: does numerical noise of that size
    # change the bound?
    D0 = main_[0]
    for a0 in main_:
        if a0 == 0:
            continue
        for sg, lab in ((1, 'plus'), (-1, 'minus')):
            D = {u: {1.0: dict(main_[a0][u][1.0], a=main_[a0][u][1.0]['a'] + sg * (D0[u][1.0]['a'] + 220 * np.radians(1) * D0[u][1.0]['w']))} for u in ALL}
            res[str(a0)][f'a0=0 residual {lab}'] = block(D)
    modes = {}
    for a0 in main_:
        for u in ALL:
            r = c.solve_row(rows, u, a0)
            modes[f'{a0}|{u}'] = dict(n_eff=r['n'][0], n_g=float(c.nng(r['n'])[1]), te_fraction=r['te_fraction'][0], nearest_modes=r['modes_1550'],
                                      min_area_ratio=r['min_area_ratio'])
    # strips measure the square of the angle: sigma(a^2) = 2 a0 sigma(a0); its square root is the tilt distinguishable from 0
    small = {str(a): {k: dict(sigma_a2_deg2=2 * a * res[str(a)]['h']['bounds'][k]['ring'], detectable_tilt_deg=float(np.sqrt(2 * a * res[str(a)]['h']['bounds'][k]['ring'])))
                      for k in ('TE', 'TE+TM')} for a in main_ if a}
    print(small)
    c.dump('strips.json', dict(small_angle=small, kappa_nm_per_deg=c.KAPPA, variants=res, modes=modes))
    for a0, d in res.items():
        for name, b in d.items():
            print(f'\na0={a0} [{name}]')
            for pol in ('TE', 'TM'):
                print('  ', pol, 'neff', ' '.join(f"{b['ratio_neff'][u]:.4f}" for u in ALL if pol in u), '| ng', ' '.join(f"{b['ratio_ng'][u]:.4f}" for u in ALL if pol in u))
            print('  ', ' | '.join(f"{k}: {v['ring']:.4g} / {v['ring_mzi']:.4g}" for k, v in b['bounds'].items()))
    for k, m in modes.items():
        if '600' in k and 'TM' in k:
            print(k, m)


if __name__ == '__main__':
    main()
