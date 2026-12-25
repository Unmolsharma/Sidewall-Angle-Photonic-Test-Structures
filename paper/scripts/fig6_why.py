"""Fig. 6: prediction error of another device on the same die, angle fitted or fixed at the handbook value (5 deg tilt,
realistic case, ten strips). Data: results/why_it_matters/data/why.json. Lines differ by style, marker and grey level."""
import matplotlib.pyplot as plt

import style


def main():
    style.setup()
    P = style.load('results/why_it_matters/data/why.json')['prediction']
    fig, ax = plt.subplots(1, 2, figsize=(style.SINGLE, 2.45))
    K, G = 'black', '#8a8a8a'
    for a, dev, t in ((ax[0], 'strip', '(a) strip'), (ax[1], 'rib', '(b) rib')):
        for N, col, m in (('1', G, 's'), ('10', K, 'o')):
            e = P[dev][N]
            x = [float(d) for d in e['fixed_error_pm']]
            y = [v / 1000 for v in e['fixed_error_pm'].values()]
            c = 'copy' if N == '1' else 'copies'
            a.plot(x, y, '-', color=col, marker=m, markevery=10, ms=3.4, label=f'fixed, {N} {c}')
            a.axhline(e['fitted_error_pm'] / 1000, ls='--', color=col, label=f'fitted, {N} {c}')
        if dev == 'rib':
            a.plot(x, [v / 1000 for v in e['fixed_error_pm_with_etch_error'].values()], ':', color=K, marker='^', mfc='w', markevery=10, ms=3.8,
                   label='fixed, 10 copies,\netch error')
            a.axhline(e['fitted_error_pm_with_etch_error'] / 1000, ls=(0, (1, 1, 4, 1)), color=K, label='fitted, 10 copies,\netch error')
        a.text(0.04, 0.96, t, transform=a.transAxes, va='top', fontweight='bold')
        a.set_xlim(0, 3)
    ax[0].set_ylim(0, 0.6)
    ax[1].set_ylim(0, 3)
    ax[0].set_ylabel('Prediction error (nm)')
    fig.supxlabel('Error of the handbook angle (degrees)', fontsize=8.5)
    h, l = ax[1].get_legend_handles_labels()
    fig.legend(h, l, loc='outside upper center', ncol=2, columnspacing=1.0, handlelength=2.6, fontsize=7.5)
    style.save(fig, 'fig6_why.pdf')


if __name__ == '__main__':
    main()
