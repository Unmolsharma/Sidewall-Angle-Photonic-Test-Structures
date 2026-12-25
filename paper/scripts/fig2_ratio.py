"""Fig. 2: angle/width ratio R of the ten strips against width, TE and TM, at several nominal tilts.
R = -(dn_eff/dtheta)/(dn_eff/dw)/(t tan 1 deg). A tilt is hidden if every structure has the same R, whatever its value.
Data: results/final_checks/data/tilts.json (strip_ratio_neff_ng)."""
import matplotlib.pyplot as plt

import style

W = (400, 450, 500, 550, 600)


def main():
    style.setup()
    R = style.load('results/final_checks/data/tilts.json')['strip_ratio_neff_ng']
    fig, axes = plt.subplots(1, 2, figsize=(style.SINGLE, 2.2), sharey=True)
    for ax, pol, let in zip(axes, ('TE', 'TM'), 'ab'):
        for a0, ls, m, mfc in (('0', '-', 'o', 'w'), ('5', '-', 's', None), ('10', '--', '^', None)):
            c = style.C['grey'] if a0 == '0' else style.C['strip_' + pol] if a0 == '5' else style.C['black']
            ax.plot(W, [R[a0][f'strip_{pol}_{w}'][0] for w in W], ls=ls, marker=m, color=c, mfc=mfc or c, ms=3.5, label=rf'{a0}$\degree$')
        ax.set_xlabel('Width (nm)')
        ax.set_xticks((400, 500, 600))
        ax.text(0.95, 0.95, f'({let}) {pol}', transform=ax.transAxes, ha='right', va='top', fontweight='bold')
        ax.legend(loc='lower left', title='tilt', title_fontsize=8, handlelength=1.8, labelspacing=0.2, borderaxespad=0.2)
    axes[0].set_ylabel(r'Angle/width ratio $R$')
    style.save(fig, 'fig2_ratio.pdf')


if __name__ == '__main__':
    main()
