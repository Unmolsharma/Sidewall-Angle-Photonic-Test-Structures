"""Fig. 5: angle bound against the number of copies, realistic case, 5 and 2 deg tilt.
Data: results/final_checks/data/copies.json."""
import matplotlib.pyplot as plt

import style

L = (('ten strips TE+TM', 'realistic', style.C['strip_TE'], '-', 'o', None, 'strips, realistic'),
     ('ten strips TE+TM', 'rough local variation', style.C['strip_TM'], '-', 's', None, 'strips, doubled variation'),
     ('ten strips TE+TM', 'readout not averaged', style.C['strip_TE'], '--', 'o', 'w', 'strips, readout not averaged'),
     ('two-width', 'realistic', style.C['rib50'], '-', '^', None, 'two-width, realistic'))


def main():
    style.setup()
    D = style.load('results/final_checks/data/copies.json')
    fig, ax = plt.subplots(1, 2, figsize=(style.SINGLE, 2.4), sharey=True)
    for a, a0, let in zip(ax, ('5', '2'), 'ab'):
        for s, v, c, ls, m, mfc, lab in L:
            e = D[a0][s][v]
            a.plot([int(k) for k in e], list(e.values()), ls=ls, marker=m, color=c, mfc=mfc or c, ms=3.8, label=lab)
        a.axhline(1, color=style.C['grey'], lw=0.8, ls=':')
        a.set_xscale('log')
        a.set_yscale('log')
        a.set_ylim(0.3, 12)
        a.set_xlabel('Copies')
        a.text(0.98, 0.95, rf'({let}) {a0}$\degree$ tilt', transform=a.transAxes, ha='right', va='top', fontweight='bold')
    ax[0].set_ylabel(r'Angle bound $\sigma_\theta$ (degrees)')
    fig.legend(*ax[0].get_legend_handles_labels(), loc='outside upper center', ncol=2, columnspacing=0.8, handlelength=1.8, fontsize=7, labelspacing=0.2)
    style.save(fig, 'fig5_copies.pdf')


if __name__ == '__main__':
    main()
