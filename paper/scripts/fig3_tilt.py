"""Fig. 3: angle bound against nominal tilt for the ten TE+TM strips and the two-width rib set.
Data: results/final_checks/data/tilts.json."""
import matplotlib.pyplot as plt

import style

SETS = (('ten strips TE+TM', style.C['strip_TE'], 'o', 'ten strips, TE and TM'), ('two-width', style.C['rib50'], '^', 'two-width rib set'),
        ('five strips TE', style.C['strip_TM'], 's', 'five strips, TE only'))
A = (0, 2, 3, 5, 8, 10, 15)


def main():
    style.setup()
    B = style.load('results/final_checks/data/tilts.json')['bounds']
    fig, ax = plt.subplots(1, 2, figsize=(style.DOUBLE, 2.35), sharey=True)
    for name, c, m, lab in SETS:
        for k, cases in ((0, (('shape known', '-', None),)), (1, (('realistic, 1 copy', '-', None), ('realistic, 10 copies', '--', 'w')))):
            for q, ls, mfc in cases:
                p = [(a, B[name][str(a)][q]) for a in A if B[name][str(a)][q] < 60]
                if p:
                    ax[k].plot(*zip(*p), ls=ls, marker=m, color=c, mfc=mfc or c, ms=3.8, label=lab if k == 0 else '_')
    x = [0.05 * k for k in range(1, 311)]
    ax[1].plot(x, x, color=style.C['grey'], lw=0.8, ls=':')
    ax[1].text(0.5, 0.33, 'bound = tilt', color=style.C['grey'], fontsize=8)
    for a, let, t in zip(ax, 'ab', ('ideal: straight walls, no variation', 'realistic')):
        a.set_yscale('log')
        a.set_ylim(0.007, 40)
        a.set_xlim(-0.5, 15.5)
        a.set_xlabel('Nominal sidewall tilt from vertical (degrees)')
        a.text(0.02, 0.96, f'({let}) {t}', transform=a.transAxes, va='top', fontweight='bold')
    ax[0].legend(loc='upper right', bbox_to_anchor=(1, 0.92))
    for mfc, ls, lab in ((style.C['black'], '-', '1 copy'), ('w', '--', '10 copies')):
        ax[1].plot([], [], ls=ls, marker='o', color=style.C['black'], mfc=mfc, ms=3.8, label=lab)
    ax[1].legend(loc='lower right')
    ax[0].set_ylabel(r'Angle bound $\sigma_\theta$ (degrees)')
    style.save(fig, 'fig3_tilt.pdf')


if __name__ == '__main__':
    main()
