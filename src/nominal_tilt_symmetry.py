"""
Is the strip angle information at a0 > 0 physical? Mirror symmetry makes n_eff of an oxide-clad strip a function of the
mid-height width, the thickness and the SQUARE of the angle: n = f(w - t tan a, t, a^2). The angle column beyond the width
column, X(a0) = dn/da + t (pi/180) sec^2(a0) dn/dw, must then be zero at a0 = 0 and grow in proportion to a0. The slope is
predicted here from curvature at a0 = 0 alone, using the solves already behind the paper (results/femwell/cache, remeshed,
a = +-2 deg and w = +-10 nm), and compared with X from the tilted-geometry solves.

Run from src/ (main environment):  python nominal_tilt_symmetry.py  -> results/nominal_tilt/data/symmetry.json
"""
import numpy as np

import nominal_tilt_core as c

ALL = c.TE + c.TM


def main():
    old, rows = c.ed.load(), c.load()
    out = {}
    for u in ALL:
        g, pol, W, _ = c.unit(u)
        n = lambda p, d: old[f'{g}|{pol}|{W}|None|oxide|r12|{p}|{d:+.4f}']['n'][0]
        n0 = n('nom', 0.0)
        shift = 220 * np.tan(np.radians(2))
        nww = (n('w', 10.0) + n('w', -10.0) - 2 * n0) / 100
        q = ((n('a', 2.0) + n('a', -2.0)) / 2 - n0 - 0.5 * nww * shift ** 2) / 4          # n = ... + q a^2, per deg^2
        e = dict(q_from_a0_0_curvature=q, predicted_X_per_deg_of_a0=2 * q, X={}, X_over_a0={})
        for a0 in (0, 1, 2, 3, 5, 8):
            for lab, kw in (('', {}), (' remeshed', dict(method='remesh')), (' r8', dict(mesh='r8'))):
                d = c.deriv(rows, u, a0, **kw)
                if 'a' not in d or 'w' not in d:
                    continue
                x = float(d['a'][0] + 220 * np.radians(1) / np.cos(np.radians(a0)) ** 2 * d['w'][0])
                e['X'][f'{a0}{lab}'] = x
                if a0:
                    e['X_over_a0'][f'{a0}{lab}'] = x / a0
        out[u] = e
        print(u, f"predicted {2 * q:+.3e}", 'X/a0', {k: f'{v:+.3e}' for k, v in e['X_over_a0'].items()}, 'X(0)', {k: f'{v:+.1e}' for k, v in e['X'].items() if k[0] == '0'})
    c.dump('symmetry.json', out)


if __name__ == '__main__':
    main()
