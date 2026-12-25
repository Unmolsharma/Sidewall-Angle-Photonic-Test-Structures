"""Fig. 4: angle bound against the prior on the wall shape (bow, footing, rounding), 5 deg tilt.
Data: results/wall_shape/data/tilts.json (prior)."""
import matplotlib.pyplot as plt

import style


def main():
    style.setup()
    P = style.load('results/wall_shape/data/tilts.json')['prior']
    fig, ax = plt.subplots(figsize=(style.SINGLE, 2.35))
    for name, c, m, lab in (('ten strips TE+TM', style.C['strip_TE'], 'o', 'ten strips'), ('two-width', style.C['rib50'], '^', 'two-width')):
        x = [float(k) for k in P[name]]
        ax.plot(x, [v['shared'] for v in P[name].values()], '-', marker=m, color=c, label=lab + ', shape only')
        ax.plot(x, [v['local'] for v in P[name].values()], '--', marker=m, color=c, mfc='w', label=lab + ', with local variation')
    ax.axvline(2, color=style.C['grey'], lw=0.8, ls=':')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Prior on each wall shape (nm)')
    ax.set_ylabel(r'Angle bound $\sigma_\theta$ (degrees)')
    ax.set_ylim(0.02, 30)
    ax.legend(loc='upper left', ncol=1, labelspacing=0.2)
    style.save(fig, 'fig4_shape.pdf')


if __name__ == '__main__':
    main()
