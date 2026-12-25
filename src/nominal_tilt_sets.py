"""
Rib sets, exhaustive search, robustness and the 711 pm figure at a tilted nominal angle.
Run from src/ (main environment):  python nominal_tilt_sets.py [ribs|search|robust|predict|slabs ...]   (default: all)
Reads results/nominal_tilt/cache/solves.jsonl; writes results/nominal_tilt/data/{ribs,search,robust,predict,slabs}.json
"""
import itertools
import json
import os
import sys

import numpy as np

import nominal_tilt_core as c

ed, ra, rf, rs = c.ed, c.ra, c.rf, c.rs
ANGLES = (0, 2, 3, 5, 8)
STRIPS = c.TE + c.TM
RO = (('ring', c.RING), ('ring_mzi', c.MZI))
MOD = (0.3, 0.1, 0.3)            # w nm, t nm, angle deg (the paper's 'moderate' local variation)


def done(rows):
    """Nominal angles whose strip solves at step h are complete (a partial batch can be analysed)."""
    return [a for a in ANGLES if len(available(rows, STRIPS, a)) == len(STRIPS)]


def rib(w, s):
    return f'rib_TE_{w}_slab{s}'


def available(rows, uids, a0, need=('w', 't', 'a', 'nsi', 'nox'), **kw):
    out = []
    for u in uids:
        d = c.deriv(rows, u, a0, **kw)
        if all(p in d for p in need) and (u.startswith('strip') or 's' in d):
            out.append(u)
    return out


def R_of(D, u):
    H = 220 - c.unit(u)[3]
    d = D[u][1.0]
    return [float(-d['a'][k] / d['w'][k] / (H * np.tan(np.radians(1)))) for k in (0, 1)]


def both(units, D):
    return {r: c.bound(units, D, ro) for r, ro in RO}


def ribs():
    rows = c.load()
    out = {}
    ribs_all = [rib(w, s) for s in (50, 70, 90) for w in (300, 400, 500, 600)]
    for a0 in done(rows):
        us = available(rows, ribs_all, a0)
        for name, kw in {'h': {}, 'h/2': dict(f=0.5), '2h': dict(f=2.0), 'remeshed h': dict(method='remesh'), 'mesh r8': dict(mesh='r8'),
                         'domain x1.5': dict(dom=1.5)}.items():
            base = c.dset(rows, STRIPS + us, a0, imposed=(a0 == 0))[0]
            if name == 'h':
                D, uu = base, us
            else:
                uu = available(rows, us, a0, need=('w', 't', 'a'), **kw)
                if not uu:
                    continue
                D = c.dset(rows, STRIPS + uu, a0, imposed=(a0 == 0), fill=base, **kw)[0]
            e = dict(R={u: R_of(D, u) for u in uu}, derivatives={u: {p: list(map(float, v)) for p, v in D[u][1.0].items()} for u in uu},
                     one_rib={u: both(c.TE + [u], D) for u in uu},
                     one_rib_TE_TM={u: both(STRIPS + [u], D) for u in uu} if a0 else {},
                     two_width={str(s): both(c.TE + [rib(300, s), rib(500, s)], D) for s in (50, 70, 90) if rib(300, s) in uu and rib(500, s) in uu})
            if a0 == 0 and name == 'h':
                Draw = c.dset(rows, STRIPS + us, 0)[0]
                e['two_width_relation_not_imposed'] = {str(s): both(c.TE + [rib(300, s), rib(500, s)], Draw) for s in (50, 70, 90) if rib(300, s) in us and rib(500, s) in us}
            if a0 and name == 'h':       # the relation wrongly kept at a0 > 0: what the ribs alone contribute
                Dw = {u: {1.0: dict(D[u][1.0], a=-c.KAPPA * D[u][1.0]['w']) if u.startswith('strip') else D[u][1.0]} for u in D}
                e['two_width_if_relation_wrongly_kept'] = {s: both(c.TE + [rib(300, int(s)), rib(500, int(s))], Dw) for s in e['two_width']}
            out.setdefault(str(a0), {})[name] = e
            print(a0, name, 'R', {u: round(v[0], 4) for u, v in e['R'].items()}, 'two', e['two_width'], 'one', e['one_rib'], flush=True)
    c.dump('ribs.json', out)


def exhaustive(D, pool, readouts, kmax=8, keep=lambda s: True):
    ra.D = D
    params, bl = rf.blocks(pool, readouts)
    W = [rf.whiten(b['J'], b['S']) for b in bl]
    best = {}
    for k in range(1, kmax + 1):
        top = (np.inf, None)
        for combo in itertools.combinations(range(len(pool)), k):
            units = [pool[i] for i in combo]
            if not keep(units):
                continue
            J = np.vstack([W[i] for i in combo])
            cols = [j for j in range(len(params)) if np.any(J[:, j]) or params[j] == 'a']
            if not np.any(J[:, params.index('a')]):
                continue
            pp = [params[j] for j in cols]
            v = ed.marginal_std(np.vstack([J[:, cols]] + rf.prior_rows(pp)), pp.index('a'))
            if v < top[0]:
                top = (v, units)
        if top[1]:
            best[str(k)] = dict(a_deg=top[0], set=top[1])
    return best


def search():
    rows = c.load()
    out = {}
    for a0 in done(rows):
        res = {}
        us = available(rows, [rib(w, s) for s in (50, 90) for w in (300, 400, 500, 600)], a0)
        D = c.dset(rows, STRIPS + us, a0, imposed=(a0 == 0))[0]
        for r, ro in RO:
            if a0:
                res[f'strips_only|{r}'] = exhaustive(D, STRIPS, ro)
                res[f'strips_only_TE|{r}'] = exhaustive(D, c.TE, ro, 5)
                res[f'strips_only_no600|{r}'] = exhaustive(D, [u for u in STRIPS if '600' not in u], ro)
            if a0 in (0, 5):
                per = {s: exhaustive(D, STRIPS + [u for u in us if u.endswith(f'slab{s}')], ro) for s in (50, 90)}
                res[f'overall|{r}'] = {k: min((dict(per[s][k], slab=s) for s in per if k in per[s]), key=lambda e: e['a_deg']) for k in per[50]}
                with_rib = {s: exhaustive(D, STRIPS + [u for u in us if u.endswith(f'slab{s}')], ro, keep=lambda q: any('rib' in u for u in q)) for s in (50, 90)}
                res[f'overall_with_rib|{r}'] = {k: min((dict(with_rib[s][k], slab=s) for s in with_rib if k in with_rib[s]), key=lambda e: e['a_deg']) for k in with_rib[50]}
        out[str(a0)] = res
        for k, v in res.items():
            print(a0, k, {n: (round(e['a_deg'], 5), [x.replace('strip_', '').replace('rib_TE_', 'r') for x in e['set']]) for n, e in v.items() if n in ('2', '3', '4', '5', '8')}, flush=True)
    c.dump('search.json', out)


def best_strips(a0=5):
    S = json.load(open(os.path.join(c.DATA, 'search.json')))[str(a0)]['strips_only|ring']
    return S[max(S, key=int)]['set']


def robust():
    rows = c.load()
    out = dict(best_strips=best_strips(), two_width=c.TWO)
    for a0 in done(rows):
        sets = {'two': c.TWO}
        if a0:
            sets.update(strips=out['best_strips'], strips_TE=c.TE)
        D, NG = c.dset(rows, sorted(set(sum(sets.values(), []))), a0, imposed=(a0 == 0))
        c.use(D, NG)
        for name, units in sets.items():
            for r, ro in RO:
                params, bl = rf.blocks(units, ro)
                base = rf.bound(params, bl)
                e = dict(shared=base, local={str(N): rf.bound(params, bl, N, MOD) for N in (1, 4, 16, 64, 256)},
                         N_2x_own=rf.n_needed(params, bl, 2 * base, MOD), N_1p5x_own=rf.n_needed(params, bl, 1.5 * base, MOD),
                         N_for_0p778_deg=rf.n_needed(params, bl, 0.7782, MOD), N_for_1_deg=rf.n_needed(params, bl, 1.0, MOD),
                         local_single=dict(width=rf.bound(params, bl, 1, (0.3, 0, 0)), thickness=rf.bound(params, bl, 1, (0, 0.1, 0)), angle=rf.bound(params, bl, 1, (0, 0, 0.3))))
                rs.UNITS = units
                models = ['lin_all', 'quad_all', 'per_design'] + (['rib_offset', 'rib_offset_lin'] if name == 'two' else [])
                e['systematic'] = {m: {('none' if p is None else f'{p:g}'): rs.bound_sys(params, bl, m, p) for p in rs.PRIORS} for m in models}
                tm = np.array([u.startswith('strip_TM') for u in units], float)
                if tm.any():     # width offset between TM and TE monitor rings
                    old = rs.basis
                    rs.basis = lambda model: tm[:, None]
                    e['systematic']['TM_vs_TE_offset'] = {('none' if p is None else f'{p:g}'): rs.bound_sys(params, bl, 'x', p) for p in rs.PRIORS}
                    rs.basis = old
                e['calibration_offset_unknown'] = rf.offset_bound(params, bl)[0]
                e['calibration_offset_1pm'] = rf.offset_bound(params, bl, 1.0)[0]
                e['independent_ring_error_pm'] = {}
                for sc in (1, 5, 10, 50):
                    J = []
                    for b in bl:
                        k = np.array([rf.cal_factor(b, kind, b['uid']) for kind in b['kinds']])
                        J.append(rf.whiten(b['J'], b['S'] + np.outer(k, k) * sc ** 2))
                    e['independent_ring_error_pm'][str(sc)] = ed.marginal_std(np.vstack(J + rf.prior_rows(params)), params.index('a'))
                ia = params.index('a')
                Jt = np.vstack([rf.whiten(b['J'], b['S']) for b in bl] + rf.prior_rows(params))
                C = np.linalg.pinv(Jt.T @ Jt, rcond=1e-16)
                gain = lambda k: float(np.linalg.norm([(C @ b['J'].T @ np.linalg.inv(b['S']) @ b['D'][:, k])[ia] for b in bl]))
                e['bias_gain'] = dict(per_nm_width=gain(0), per_nm_thickness=gain(1), per_deg_angle=gain(2))
                out.setdefault(str(a0), {}).setdefault(name, {})[r] = e
                print(a0, name, r, json.dumps(e, default=float), flush=True)
    c.dump('robust.json', out)


def predict():
    """Resonance error of a 500 nm rib ring on the 90 (paper) and 50 nm slab, predicted from TE strip rings fitted with the
    angle held at nominal, per degree of unmodelled tilt. error = predicted - true, linear in the angle (as in the paper)."""
    rows = c.load()
    out = {}
    for a0 in done(rows):
        for dev in (rib(500, 90), rib(500, 50)):
            D, NG = c.dset(rows, c.TE + [dev], a0, imposed=(a0 == 0))
            sn, sg = c.fv.SIGMA_NEFF, c.fv.SIGMA_NG
            st = lambda p: np.concatenate([D[u][1.0][p] / np.array([sn, sg]) for u in c.TE])
            e = {}
            for lab, ps in (('fit width', ['w']), ('fit width and thickness', ['w', 't'])):
                x, *_ = np.linalg.lstsq(np.column_stack([st(p) for p in ps]), st('a'), rcond=None)
                d = D[dev][1.0]
                pm = 1.55e6 / NG[dev]
                pred = pm * sum(xi * d['w' if p == 'w' else 't_d'][0] for xi, p in zip(x, ps))
                true = pm * d['a'][0]
                e[lab] = dict(fitted={p: float(xi) for p, xi in zip(ps, x)}, strip_only_tilts_pm=float(pred), rib_only_tilts_pm=float(-true),
                              both_tilt_pm=float(pred - true), residual_chi2=float(np.sum((np.column_stack([st(p) for p in ps]) @ x - st('a')) ** 2)))
            out.setdefault(str(a0), {})[dev] = e
            print(a0, dev, e, flush=True)
    c.dump('predict.json', out)


def stages():
    """Stages C and D, with and without the realistic priors (ring only): does the strip result rest on the priors?"""
    rows = c.load()
    S = {'strips TE': c.TE, 'strips TE+TM': STRIPS, 'best strips-only set': best_strips(), 'one rib 500, slab 70': c.TE + [rib(500, 70)], 'two-width, slab 50': c.TWO}
    out = {}
    for a0 in done(rows):
        c.use(*c.dset(rows, sorted(set(sum(S.values(), []))), a0, imposed=(a0 == 0)))
        for name, units in S.items():
            for st in ('C', 'D'):
                params, bl = rf.blocks(units, c.RING, stage=st)
                W = [rf.whiten(b['J'], b['S']) for b in bl]
                for lab, pr in (('no priors', {}), ('realistic priors', None)):
                    v = ed.marginal_std(np.vstack(W + rf.prior_rows(params, pr)), params.index('a'))
                    out.setdefault(str(a0), {}).setdefault(name, {})[f'{st}, {lab}'] = v
            print(a0, name, {k: round(v, 4) for k, v in out[str(a0)][name].items()}, flush=True)
    c.dump('stages.json', out)


def cladding():
    """Ring-only bounds when the buried oxide and the cladding have separate unknown indices (nominally equal)."""
    rows = c.load()
    S = {'strips TE': c.TE, 'strips TE+TM': STRIPS, 'best strips-only set': best_strips(), 'two-width, slab 50': c.TWO}
    out = {}
    for a0 in (0, 2, 5):
        us = sorted(set(sum(S.values(), [])))
        D, NG = c.dset(rows, us, a0, imposed=(a0 == 0))
        c.use(D, NG)
        for name, units in S.items():
            params, bl = rf.blocks(units, c.RING)
            j = params.index('nox')
            J, e = [], {'one oxide index': rf.bound(params, bl)}
            for b in bl:
                cl = c.deriv(rows, b['uid'], a0, method='clad')['nox']
                J.append(rf.whiten(np.column_stack([np.delete(b['J'], j, 1), b['J'][:, j] - cl, cl]), b['S']))
            q = params[:j] + params[j + 1:]
            for lab, sg in (('separate, prior 1e-3 each', 1.0), ('separate, prior 1e-2 each', 10.0), ('separate, no prior', None)):
                pr = [np.r_[r, 0, 0] for r in rf.prior_rows(q, dict(d=2.0, nsi=0.1))]
                pr += [np.eye(len(q) + 2)[len(q) + i] / sg for i in (0, 1)] if sg else []
                e[lab] = ed.marginal_std(np.vstack(J + pr), q.index('a'))
            out.setdefault(str(a0), {})[name] = e
            print(a0, name, {k: round(v, 4) for k, v in e.items()}, flush=True)
    c.dump('cladding.json', out)


def slabs():
    rows = c.load()
    out = {}
    for s in (30, 40, 50, 70, 90, 110, 130, 150):
        us = available(rows, [rib(300, s), rib(500, s)], 5)
        if len(us) < 2:
            continue
        D = c.dset(rows, STRIPS + us, 5)[0]
        out[str(s)] = dict(two_width=both(c.TE + us, D), R={u: R_of(D, u) for u in us}, all_strips_plus_two_ribs=both(STRIPS + us, D))
        print(s, out[str(s)], flush=True)
    c.dump('slabs.json', out)


if __name__ == '__main__':
    for w in sys.argv[1:] or ['ribs', 'search', 'robust', 'predict', 'slabs', 'stages', 'cladding']:
        {'ribs': ribs, 'search': search, 'robust': robust, 'predict': predict, 'slabs': slabs, 'stages': stages, 'cladding': cladding}[w]()
