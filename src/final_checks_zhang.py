"""
Can one rib cross-section fix width, height, slab and sidewall angle together? (results/final_checks/data/zhang.json)

Rib of Zhang et al. 2024 as given by the user: 461 nm wide at the slab top, 197.4 nm total height, 68.2 nm slab, walls
14.4 deg from vertical, oxide-clad. Observables: n_eff at 1525 ... 1565 nm (9 points). For a changed angle, width, height
and slab are re-fitted by Gauss-Newton with DIRECT solves of the changed geometry at every iteration (nodes of one mesh
moved, so no remeshing noise). Reported: the compensating changes and the largest n_eff difference that is left.
The TM-like mode of this rib lies below the TE index of the 68.2 nm slab, so it leaks sideways; in a finite box its index
depends on the box. The TE+TM cases are therefore run in two box sizes and are indicative only.
Femwell environment, from src/:  python final_checks_zhang.py [workers]
"""
import dataclasses
import json
import os
import sys
import time
from multiprocessing import Pool

import nominal_tilt_batch as nb
import final_checks_batch                 # noqa: F401  (frees the solver memory after every call)
import femwell_batch as fb
import numpy as np
from skfem import Basis, ElementTriP0

OUT = os.path.join(fb.REPO, 'results', 'final_checks', 'data', 'zhang.json')
G0 = (0.461, 0.1974, 14.4, 0.0682)
WL = tuple(np.round(np.arange(1.525, 1.5651, 0.005), 4))
SI_SLOPE, OX_SLOPE = -0.078, -0.012         # d n / d lambda (1/um) of the case with material dispersion
STEP = np.array([2.0, 1.0, 1.0, 0.5])       # w nm, h nm, slab nm, angle deg


class Rib:
    def __init__(self, pols, mesh='r12', dom=1, disp=False):
        self.pols, self.disp, self.dom = pols, disp, dom
        self.b0, self.eps = nb.build('rib', *G0, mesh, fb.N_SI, fb.N_OX, dom)
        self.si = self.eps > 4
        self.guess = {}
        self.te = {}

    def n(self, w=0, h=0, s=0, a=0):
        g1 = (G0[0] + w / 1e3, G0[1] + h / 1e3, G0[2] + a, G0[3] + s / 1e3)
        m = self.b0.mesh
        b = Basis(dataclasses.replace(m, doflocs=nb.morph(m.p, G0, g1)), ElementTriP0())
        out = []
        M = None
        for pol in self.pols:
            row = []
            for wl in WL:
                if M is None or self.disp:
                    d = (wl - 1.55) * self.disp
                    basis, M = nb.assemble(b, np.where(self.si, (fb.N_SI + SI_SLOPE * d) ** 2, (fb.N_OX + OX_SLOPE * d) ** 2))
                    v0 = np.random.default_rng(1).standard_normal(basis.N)
                g = self.guess.get((pol, wl), {'TE': 2.45, 'TM': 1.65}[pol])
                ms = nb.modes(M, wl, g, 3 if (pol, wl) in self.guess else 14, v0)
                if (pol, wl) in self.guess:
                    p = min(ms, key=lambda q: abs(q[1] - self.te[pol, wl]) + 5 * abs(q[0] - g))
                else:
                    # TM: the most TM-like mode above the oxide index (below it there are only modes of the simulation box)
                    p = max(ms) if pol == 'TE' else min((q for q in ms if q[0] > fb.N_OX + 0.02), key=lambda q: q[1])
                    self.te[pol, wl] = p[1]
                    self.guess[pol, wl] = p[0]
                row.append(p[0])
            out += row
        return np.array(out)


def case(opt):
    t0 = time.time()
    lab, k = opt
    r = Rib(**k)
    n0 = r.n()
    names = ('w', 'h', 's', 'a')
    J = np.column_stack([(r.n(**{p: d}) - r.n(**{p: -d})) / (2 * d) for p, d in zip(names, STEP)])
    e = dict(case=lab, n_1550={p: float(n0[9 * i + 5]) for i, p in enumerate(r.pols)}, te_fraction={p: [float(r.te[p, w]) for w in WL] for p in r.pols},
             n_eff=n0.tolist(), jacobian=J.tolist(), hide={})
    for da in (5.0, -5.0, 1.0):
        x = -np.linalg.lstsq(J[:, :3], J[:, 3] * da, rcond=None)[0]
        for it in range(4):
            res = r.n(*x, da) - n0
            step = -np.linalg.lstsq(J[:, :3], res, rcond=None)[0]
            if it == 3 or np.max(np.abs(step)) < 1e-4:
                break
            x = x + step
        e['hide'][f'{da:+g}'] = dict(width_nm=x[0], height_nm=x[1], slab_nm=x[2], max_dn=float(np.abs(res).max()), rms_dn=float(np.sqrt(np.mean(res ** 2))),
                                     max_dn_if_not_refitted=float(np.abs(r.n(a=da) - n0).max()), iterations=it, last_step_nm=float(np.max(np.abs(step))))
    # one-sigma of the angle with no priors, independent n_eff error at every wavelength
    q, s = np.linalg.qr(J)
    e['sigma_a_per_unit_neff_error'] = float(1 / abs(s[3, 3]))
    e['sigma_a_deg'] = {f'{x:g}': e['sigma_a_per_unit_neff_error'] * x for x in (2.75e-6, 1.1e-5, 1.4e-3)}
    e['seconds'] = time.time() - t0
    return e


if __name__ == '__main__':
    T = [('TE', dict(pols=('TE',))), ('TE+TM', dict(pols=('TE', 'TM'))), ('TE, material dispersion', dict(pols=('TE',), disp=True)),
         ('TE+TM, larger domain', dict(pols=('TE', 'TM'), dom=1.25)), ('TE, finer mesh', dict(pols=('TE',), mesh='r8'))]
    out = json.load(open(OUT)) if os.path.exists(OUT) else []          # finished cases are kept
    T = [t for t in T if t[0] not in [r['case'] for r in out]]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 1, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(case, T):
            out.append(r)
            print(r['case'], r['n_1550'], {k: [round(v[0], 3), round(v[-1], 3)] for k, v in r['te_fraction'].items()}, json.dumps(r['hide']), r['sigma_a_deg'], round(r['seconds']), flush=True)
            json.dump(out, open(OUT, 'w'), indent=1)
