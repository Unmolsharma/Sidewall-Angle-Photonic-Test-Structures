"""
Bounds with wall-shape, dispersion and trend nuisance parameters (results/wall_shape/). Main environment.

Model of the paper (stage D, realistic priors, 1 pm, ring readout: n_eff and one-FSR n_g) plus, on request:
  shape   {name: prior nm or None}: shared half-width offsets (wall_shape_batch.py); strips and ribs have their own copy
  slopes  unknown linear dispersion of the silicon and oxide index (no prior): n_eff at 1550 nm is unchanged,
          n_g changes by -lambda (d n_eff/d n) (d n/d lambda)
  trends  width and angle offsets linear in the drawn width, x = (W - 500 nm)/100 nm, priors 1 nm and 0.3 deg per unit;
          for ribs the angle trend acts on the rib angle; coefficients shared by strips and ribs
  sd, N   independent local offsets (w nm, t nm, a deg) and copies; copies average these and the readout noise
          (average_readout=False: the local offsets only)
"""
import json
import os

import numpy as np

import nominal_tilt_core as c

ed, rf = c.ed, c.rf
OUT = os.path.join(c.REPO, 'results', 'wall_shape')
DATA = os.path.join(OUT, 'data')
MOD = (0.3, 0.1, 0.3)
STRIPS = c.TE + c.TM
BEST8 = json.load(open(os.path.join(c.DATA, 'search.json')))['5']['strips_only|ring']['8']['set']
S20 = ('bow', 'foot20', 'round20')
TREND = (1.0, 0.3)
_rows = _shape = None


def rows():
    global _rows
    if _rows is None:
        _rows = c.load()
    return _rows


def shapes():
    global _shape
    if _shape is None:
        _shape = {}
        for line in open(os.path.join(OUT, 'cache', 'solves.jsonl'), encoding='utf-8'):
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            _shape[r['key']] = r
    return _shape


def shape_col(uid, a0, sh, amp=2.0, mesh='r12'):
    g, pol, W, S = c.unit(uid)
    up, dn = (shapes()[f'{mesh}|{g}|{pol}|{W}|{S}|a0={a0:g}|{sh}|{x:+.4f}']['n'] for x in (amp, -amp))
    return (c.nng(up) - c.nng(dn)) / (2 * amp)


class Set:
    """Blocks of one structure set at one nominal tilt."""

    def __init__(self, units, a0, amp=2.0, mesh='r12', base=None):
        self.units, self.a0, self.kw = list(units), a0, dict(amp=amp, mesh=mesh)
        D, NG = c.dset(rows(), self.units, a0, imposed=(a0 == 0))
        if base:                       # other step, mesh or domain for the trapezoid derivatives
            D = c.dset(rows(), self.units, a0, fill=D, **base)[0]
        c.use(D, NG)
        self.D = D
        self.params, self.bl = rf.blocks(self.units, c.RING)

    def col(self, uid, sh):
        if self.a0 == 0 and uid.startswith('strip') and sh.startswith('round'):    # mirror symmetry at vertical walls
            return -shape_col(uid, 0, 'foot' + sh[5:], **self.kw)
        return shape_col(uid, self.a0, sh, **self.kw)

    def system(self, shape=None, slopes=False, trends=None, sd=(0, 0, 0), N=1, slope_prior=None, average_readout=True):
        fam = [f for f in ('strip', 'rib') if any(u.startswith(f) for u in self.units)]
        names, prior = list(self.params), []
        extra = []
        for sh, s in (shape or {}).items():
            for f in fam:
                extra.append((f'{sh}:{f}', s, lambda b, sh=sh, f=f: self.col(b['uid'], sh) if b['uid'].startswith(f) else np.zeros(2)))
        if slopes:
            for m in ('nsi', 'nox'):       # 1e-3 of index per 50 nm
                extra.append((m + '_slope', slope_prior, lambda b, m=m: np.array([0.0, -1.55 * self.D[b['uid']][1.0][m][0] / 0.05])))
        if trends:
            x = lambda b: (c.unit(b['uid'])[2] - 500) / 100
            extra.append(('w_trend', trends[0], lambda b: b['D'][:, 0] * x(b)))
            extra.append(('a_trend', trends[1], lambda b: b['D'][:, 2] * x(b)))
        names += [e[0] for e in extra]
        k = len(extra)
        A, Y = [], []
        for b in self.bl:
            J = np.column_stack([b['J']] + [e[2](b) for e in extra]) if k else b['J']
            V = rf.V_of(b, N, sd) + (0 if average_readout else b['S'] * (1 - 1 / N))
            A.append(rf.whiten(J, V))
            Y.append(V)
        P = [np.r_[r, np.zeros(k)] for r in rf.prior_rows(self.params)]
        P += [np.eye(len(names))[len(self.params) + i] / e[1] for i, e in enumerate(extra) if e[1]]
        return names, A, P, Y

    def bound(self, **kw):
        names, A, P, _ = self.system(**kw)
        return ed.marginal_std(np.vstack(A + P), names.index('a'))

    def copies(self, target, nmax=1e6, **kw):
        if self.bound(N=nmax, **kw) > target:
            return None
        lo, hi = 1, 1
        while self.bound(N=hi, **kw) > target:
            lo, hi = hi, hi * 2
        while hi - lo > 1:
            mid = (lo + hi) // 2
            lo, hi = (mid, hi) if self.bound(N=mid, **kw) > target else (lo, mid)
        return hi

    def bias(self, sh, family='strip', **kw):
        """Shift of the fitted strip angle (deg) when 1 nm of a shape is present and left out of the model."""
        names, A, P, V = self.system(**kw)
        F = np.vstack(A + P)
        y = [rf.whiten(self.col(b['uid'], sh)[:, None], v)[:, 0] if b['uid'].startswith(family) else np.zeros(2) for b, v in zip(self.bl, V)]
        s = np.linalg.norm(F, axis=0)
        x = np.linalg.lstsq(F / s, np.r_[np.concatenate(y), np.zeros(len(P))], rcond=1e-14)[0] / s
        return float(x[names.index('a')])


def dump(name, obj):
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, name), 'w', encoding='utf-8') as f:
        json.dump(obj, f, indent=1, default=float)
    print('wrote', name, flush=True)
