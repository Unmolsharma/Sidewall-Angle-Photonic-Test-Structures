"""
Bend loss of the ten strips in a ring of circumference 100 um (and 200, 400 um), 5 deg walls, oxide all around.

Exact transformation of the ring to a straight guide (h = 1 + x/R on the azimuthal metric): eps = n^2 diag(h, h, 1/h),
mu = diag(h, h, 1/h), with stretched-coordinate absorbing layers outside. Vector finite elements (Nedelec + Lagrange,
order 2) as in femwell. Loss from Im(beta) at the ring centre line. Option 'substrate': silicon below a 2 um buried
oxide, straight guide (leakage).

Femwell environment, from src/:  python wall_shape_bend.py [workers]   -> results/wall_shape/data/bend.json
"""
import json
import os
import sys
import time
from collections import OrderedDict
from multiprocessing import Pool

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
import scipy.sparse.linalg as sla
from shapely.geometry import box
from skfem import Basis, BilinearForm, ElementTriN2, ElementTriP0, ElementTriP2
from skfem.helpers import curl, grad
from skfem.io.meshio import from_meshio

import femwell_batch as fb
import nominal_tilt_batch as nb
from femwell.mesh import mesh_from_OrderedDict

DATA = os.path.join(fb.REPO, 'results', 'wall_shape', 'data')
WL = 1.55
K0 = 2 * np.pi / WL


def solve(task):
    pol, W, a0, Lring, opt = task
    t0 = time.time()
    o = dict(xout=4.0, xin=1.5, y=1.6, pml=1.5, res=0.02, rmax=0.2, sig=4.0, wall=None)
    o.update(opt)
    R = np.inf if Lring is None else Lring / (2 * np.pi)
    core = fb.trapezoid(0, W / 1000, 0, 0.22, a0)
    x0, x1, y0, y1 = -o['xin'] - o['pml'], o['xout'] + o['pml'], -(2.0 if o.get('substrate') else o['y']) - o['pml'], o['y'] + o['pml']
    polys = OrderedDict(core0=core)
    if o.get('substrate'):
        polys['sub'] = box(x0, y0, x1, -2.0)
    polys['clad'] = box(x0, y0 if not o.get('substrate') else -2.0, x1, y1).difference(core)
    r = dict(core0=dict(resolution=o['res'], distance=0.5))
    if o.get('substrate'):
        r['sub'] = dict(resolution=0.08, distance=0.3)
    m = from_meshio(mesh_from_OrderedDict(polys, r, default_resolution_max=o['rmax']))
    b0 = Basis(m, ElementTriP0())
    eps = b0.zeros() + fb.N_OX ** 2
    eps[b0.get_dofs(elements='core0')] = fb.N_SI ** 2
    if o.get('substrate'):
        eps[b0.get_dofs(elements='sub')] = fb.N_SI ** 2
    basis = b0.with_element(ElementTriN2() * ElementTriP2())
    e = basis.with_element(b0.elem).interpolate(eps)
    p, s = o['pml'], o['sig']
    xa, xb, ya, yb = x0 + p, x1 - p, y0 + p, y1 - p

    def tensors(w):
        x, y = w.x
        ux = np.where(x > xb, (x - xb) / p, np.where(x < xa, (x - xa) / p, 0))
        uy = np.where(y > yb, (y - yb) / p, np.where(y < ya, (y - ya) / p, 0))
        sx, sy = 1 - 1j * s * ux ** 2, 1 - 1j * s * uy ** 2
        h = 1 + (x - 1j * s * p * ux ** 3 / 3) / R
        return sx, sy, h

    @BilinearForm(dtype=complex)
    def A(et, ez, vt, vz, w):
        sx, sy, h = tensors(w)
        return h / (sx * sy) * curl(et) * curl(vt) - K0 ** 2 * w.eps * h * (sy / sx * et[0] * vt[0] + sx / sy * et[1] * vt[1])

    @BilinearForm(dtype=complex)
    def B(et, ez, vt, vz, w):
        sx, sy, h = tensors(w)
        gx, gy = grad(ez)[0] + et[0], grad(ez)[1] + et[1]
        qx, qy = grad(vz)[0] + vt[0], grad(vz)[1] + vt[1]
        return (sy / sx * gx * qx + sx / sy * gy * qy) / h - K0 ** 2 * w.eps * sx * sy / h * ez * vz

    @BilinearForm
    def Mx(et, ez, vt, vz, w):
        return (w.eps > 4) * et[0] * vt[0]

    @BilinearForm
    def Mt(et, ez, vt, vz, w):
        return (w.eps > 4) * (et[0] * vt[0] + et[1] * vt[1])

    AA, BB = A.assemble(basis, eps=e).tocsc(), B.assemble(basis, eps=e).tocsc()
    MX, MT = Mx.assemble(basis, eps=e), Mt.assemble(basis, eps=e)
    guess = nb.guess_of(('strip', pol, W, None), a0)
    sigma = (K0 * guess) ** 2
    lu = sla.splu(AA + sigma * BB, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.01, options=dict(SymmetricMode=True))
    op = sla.LinearOperator(AA.shape, matvec=lambda v: lu.solve(-(BB @ v)), dtype=complex)
    nu, X = sla.eigs(op, k=8, v0=np.random.default_rng(1).standard_normal(AA.shape[0]) + 0j)
    c = []
    for v, x in zip(nu, X.T):
        n = np.sqrt(sigma + 1 / v) / K0
        te = float(np.real(x.conj() @ (MX @ x)) / np.real(x.conj() @ (MT @ x)))
        conf = float(np.real(x.conj() @ (MT @ x)) / np.real(np.vdot(x, x)))
        c.append((complex(n), te, conf))
    ok = [q for q in c if (q[1] > 0.5) == (pol == 'TE') and abs(q[0].real - guess) < 0.05 and abs(q[0].imag) < 0.01]    # no radiation modes
    n, te, conf = max(ok, key=lambda q: q[2])
    alpha = 2 * K0 * abs(n.imag) * 1e6              # power attenuation, 1/m
    return dict(pol=pol, W=W, a0=a0, L_um=Lring, opt=opt, n_eff=n.real, n_imag=n.imag, straight=guess, te_fraction=te,
                loss_dB_per_cm=alpha * 4.342944819 / 100, alpha_per_m=alpha, ndof=int(AA.shape[0]), seconds=time.time() - t0)


if __name__ == '__main__':
    W = (400, 450, 500, 550, 600)
    T = [(p, w, 5, L, {}) for p in ('TE', 'TM') for w in W for L in (100, 200)]
    T += [('TM', w, 5, 400, {}) for w in W] + [('TM', w, 0, 100, {}) for w in W]
    for opt in (dict(sig=8.0), dict(xout=5.0, y=2.0), dict(res=0.012, rmax=0.15), dict(pml=2.0)):
        T += [('TM', w, 5, 100, opt) for w in (400, 500)] + [('TE', 400, 5, 100, opt)]
    T += [(p, w, 5, None, dict(substrate=True)) for p, w in (('TM', 400), ('TM', 500), ('TM', 600), ('TE', 400))]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as pool:
        out = []
        for r in pool.imap(solve, T, chunksize=1):
            out.append(r)
            print({k: (float(f'{v:.4g}') if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
            json.dump(out, open(os.path.join(DATA, 'bend.json'), 'w'), indent=1)
