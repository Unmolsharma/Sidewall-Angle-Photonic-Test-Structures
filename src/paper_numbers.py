"""
Source of every number in the paper: results/final_checks/PAPER_NUMBERS.md.   python paper_numbers.py   (from src/)

DATA entries are read from the data files by path, so a stale or mistyped path fails here. INPUT entries are model inputs,
steps or values quoted from the literature, with where they come from. provenance_audit.py --paper traces the LaTeX against
the generated file only.
"""
import json
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, 'results', 'final_checks', 'PAPER_NUMBERS.md')
NT, WS, FC = 'results/nominal_tilt/data/', 'results/wall_shape/data/', 'results/final_checks/data/'
TEN, TWO, TE = 'ten strips TE+TM', 'two-width', 'five strips TE'
_c = {}


def get(f, *path):
    if f not in _c:
        _c[f] = json.load(open(os.path.join(REPO, f), encoding='utf-8'))
    v = _c[f]
    for k in path:
        v = v[k]
    return v


D = []


def d(desc, f, *path, scale=1.0):
    v = get(f, *path)
    D.append((None if v is None else v * scale, desc, f, ' : '.join(map(str, path)) + ('' if scale == 1 else f'  (x {scale:g})')))


def data():
    T = FC + 'tilts.json'
    for s in (TEN, TWO, TE):
        for a in ('0', '2', '3', '5', '8', '10', '15'):
            for k in ('shape known', 'realistic, 1 copy', 'realistic, 10 copies', 'realistic, 30 copies', 'readout not averaged, 10', 'rough local variation, 1',
                      'rough local variation, 10', 'rough local variation, 30'):
                d(f'{s}, tilt {a} deg, {k}: bound (deg)', T, 'bounds', s, a, k)
    for a in ('0', '5'):
        for p in ('TE', 'TM'):
            for w in (400, 600):
                d(f'n_eff ratio R, {p} {w} nm, tilt {a} deg', T, 'strip_ratio_neff_ng', a, f'strip_{p}_{w}', 0)
    B = WS + 'bounds.json'
    for s in (TEN, TWO):
        for k in ('shape known', 'shape prior 1 nm', 'shape prior 2 nm', 'shape prior 5 nm', 'decay 10 nm, prior 2 nm', 'decay 40 nm, prior 2 nm', 'decay 40 nm, prior 5 nm'):
            d(f'{s}, 5 deg, {k}: bound (deg)', B, 'bounds', '5', s, k)
    for a, k in (('5', 'bow'), ('5', 'round20'), ('5', 'foot20'), ('2', 'bow')):
        d(f'angle error from ignoring 1 nm of {k}, ten strips, {a} deg', WS + 'bias.json', a, TEN, f'{k} on strips', 'shared_fit')
    for s in (TEN, TWO):
        for k in ('standard', 'trapezoid h/2', 'trapezoid 2h', 'all r8', 'trapezoid domain x1.5', 'trapezoid remeshed'):
            for q in ('shape known', 'realistic, 1 copy'):
                d(f'numerical check, {s}, {k}, {q} (deg)', WS + 'checks.json', s, k, q)
    d('ten strips, 5 deg, realistic, unlimited copies (deg)', WS + 'copies.json', '5', TEN, 'realistic', 'floor_many_copies')
    for a, s in (('5', TEN), ('5', TWO)):
        for k in ('none', 'without thickness', 'without angle', 'without width', 'double angle'):
            d(f'{s}, {a} deg, realistic, 1 copy, local variation: {k} (deg)', FC + 'drivers.json', a, s, k, '1')
    for v in ('ring error 50 pm', 'realistic', 'rough local variation', 'readout not averaged'):
        for n in ('1', '10', '30'):
            d(f'{TEN}, 5 deg, {v}, {n} copies (deg)', FC + 'extra.json', 'bounds', '5', TEN, v, n)
    R = FC + 'readout.json'
    d('ten strips, 5 deg, ideal, n_eff error 4x (deg)', R, '5', TEN, 'n_eff 4x worse (Xing level)', 'ideal')
    for k in ('n_eff 4x worse (Xing level)', 'n_eff 500x worse (1.4e-3)', 'n_g 4x worse', 'n_g 3x better', 'n_g perfect'):
        d(f'ten strips, 5 deg, realistic, 1 copy, {k} (deg)', R, '5', TEN, k, 'realistic, 1')
    S = FC + 'search.json'
    for n in ('3', '4', '5', '6', '10'):
        for N in ('1', '10'):
            d(f'best realistic strip set of {n}, 5 deg, {N} copies (deg)', S, '5', N, n, 'bound')
    d('ten strips + two ribs, 5 deg, realistic, 1 copy (deg)', S, '5', 'ten strips + two ribs', '1')
    d('no 600 nm strips, 5 deg, realistic, 1 copy (deg)', S, '5', 'no 600 nm strips', '1')
    d('ten strips without 600 nm, 5 deg, ideal (deg)', NT + 'strips.json', 'variants', '5', 'h', 'bounds', 'TE+TM no 600', 'ring')
    d('false strip bound at 0 deg, moved nodes (deg)', NT + 'strips.json', 'variants', '0', 'h', 'bounds', 'TE+TM', 'ring')
    d('ten strips, 5 deg, ideal, remeshed h/2 (deg)', NT + 'strips.json', 'variants', '5', 'remeshed h/2', 'bounds', 'TE+TM', 'ring')
    d('smallest tilt that ten strips tell from vertical, ideal (deg)', NT + 'strips.json', 'small_angle', '2', 'TE+TM', 'detectable_tilt_deg')
    for a, k in (('0', 'strip_only_tilts_pm'), ('0', 'rib_only_tilts_pm'), ('0', 'both_tilt_pm'), ('5', 'both_tilt_pm')):
        d(f'rib resonance error per degree, tilt {a} deg, {k}', NT + 'predict.json', a, 'rib_TE_500_slab90', 'fit width', k)
    d('fitted width change per degree (nm)', NT + 'predict.json', '0', 'rib_TE_500_slab90', 'fit width', 'fitted', 'w')
    for k in ('10', '5'):
        d(f'best eight strips, 5 deg, ring error {k} pm (deg)', NT + 'robust.json', '5', 'strips', 'ring', 'independent_ring_error_pm', k)
    for s in ('strips', 'two'):
        d(f'{s}, 5 deg, shared (deg)', NT + 'robust.json', '5', s, 'ring', 'shared')
        d(f'{s}, 5 deg, unknown calibration offset (deg)', NT + 'robust.json', '5', s, 'ring', 'calibration_offset_unknown')
    for k in ('free', 'free, ring error 10 pm'):
        d(f'broadband, strips TE+TM, 5 deg, {k} (deg)', NT + 'broadband.json', '5', 'strips TE+TM', k)
    for u in ('rib_TE_300_slab50', 'rib_TE_500_slab50'):
        d(f'R at vertical walls, {u}', NT + 'ribs.json', '0', 'h', 'R', u, 0)
    d('one rib 500 nm, 70 nm slab, 0 deg (deg)', NT + 'ribs.json', '0', 'h', 'one_rib', 'rib_TE_500_slab70', 'ring')
    d('one rib 500 nm, 50 nm slab, 5 deg (deg)', NT + 'ribs.json', '5', 'h', 'one_rib', 'rib_TE_500_slab50', 'ring')
    for s in ('50', '70', '90'):
        d(f'two-width, {s} nm slab, 0 deg (deg)', NT + 'ribs.json', '0', 'h', 'two_width', s, 'ring')
    d('Monte Carlo, two-width, vertical walls, femwell data: std (deg)', 'results/review/data/surrogate_check.json', 'b', 'angle_error_std')
    d('ten strips with two oxide indices, no prior, 5 deg (deg)', NT + 'cladding.json', '5', 'strips TE+TM', 'separate, no prior')
    d('solver against femwell compute_modes, max n_eff difference', NT + 'validation.json', 'solver_vs_paper_cache', 'max_abs_neff_difference')
    d('mirror image, TE 500, n_eff difference', NT + 'validation.json', 'mirror_neff_abs_difference', 'strip_TE_500')
    for a0 in (5, 10, 15):
        f, L = (WS + 'bend.json', 100) if a0 == 5 else (FC + 'bend.json', 100)
        r = [q for q in get(f) if q['pol'] == 'TM' and q['W'] == 400 and q['a0'] == a0 and q['L_um'] == L and q['opt'] == {}][0]
        D.append((r['loss_dB_per_cm'], f'bend loss TM 400 nm, 100 um ring, {a0} deg (dB/cm)', f, 'TM, W=400 : loss_dB_per_cm'))
    d('n_eff of TM 600 at 5 deg', NT + 'strips.json', 'modes', '5|strip_TM_600', 'nearest_modes', 0, 0)
    d('n_eff of the next mode at 5 deg', NT + 'strips.json', 'modes', '5|strip_TM_600', 'nearest_modes', 1, 0)
    r = [q for q in get(FC + 'bend.json') if q['W'] == 450 and q['a0'] == 15][0]
    D.append((r['loss_dB_per_cm'], 'bend loss TM 450 nm, 100 um ring, 15 deg (dB/cm)', FC + 'bend.json', 'TM, W=450 : loss_dB_per_cm'))
    for a in ('10', '15'):
        d(f'strips without TM 400, {a} deg, realistic, 1 copy (deg)', FC + 'no_tm400.json', a, 'realistic, 1 copy')
    extra(d)


def extra(d):
    M = FC + 'mc_full.json'
    for k in ('shape and local variation, 1 copy', 'shape and local variation, 10 copies', 'realistic, 1 copy', 'realistic, 10 copies'):
        for q in ('rms_error_deg', 'bound', 'median_abs'):
            d(f'Monte Carlo, polynomial data, {k}, tilt 5 deg: {q}', M, k + ', tilt 5 deg', q)
        for i in (0, 1):
            d(f'Monte Carlo, polynomial data, {k}, tilt 5 deg: 95% interval', M, k + ', tilt 5 deg', 'ci95', i)
    d('realistic, 1 copy: fits outside the training range (% of 2000)', M, 'realistic, 1 copy, tilt 5 deg', 'outside_training_box', scale=0.05)
    M = FC + 'mc.json'
    d('Monte Carlo bound (deg)', M, 'bound')
    for c in get(M, 'cases'):
        for k in ('rms_error_deg', 'rms_over_bound', 'mean', 'median_abs'):
            d(f'Monte Carlo, {c}: {k}', M, 'cases', c, k)
        for i in (0, 1):
            d(f'Monte Carlo, {c}: 95% interval, end {i}', M, 'cases', c, 'ci95', i)
    for i, r in enumerate(get(FC + 'zhang.json')):
        for a, h in r['hide'].items():
            for k in ('width_nm', 'height_nm', 'slab_nm', 'max_dn', 'max_dn_if_not_refitted'):
                d(f"rib of Zhang et al., {r['case']}, angle {a} deg: {k}", FC + 'zhang.json', i, 'hide', a, k)
        for p in r['n_1550']:
            d(f"rib of Zhang et al., {r['case']}: n_eff of {p} at 1550 nm", FC + 'zhang.json', i, 'n_1550', p)
        for k in r['sigma_a_deg']:
            d(f"rib of Zhang et al., {r['case']}: angle error (deg) for an n_eff error of {k}", FC + 'zhang.json', i, 'sigma_a_deg', k)
    for a in ('10', '15'):
        for l in ('standard', 'half step'):
            for k in ('shape known', 'realistic, 1 copy'):
                d(f'half-step check, {a} deg, {l}, {k} (deg)', FC + 'tilt_checks.json', a, l, k)
    Y = 'results/why_it_matters/data/why.json'
    for dev in ('strip', 'rib'):
        for N in ('1', '10'):
            for k in ('error_per_degree_pm', 'crossover_deg'):
                d(f'prediction of a 500 nm {dev}, {N} copies: {k}', Y, 'prediction', dev, N, k)
            for k in ('fitted_error_pm', 'fixed_error_pm_if_handbook_right', 'own_local_variation_pm') + (('etch_depth_error_pm', 'own_wall_shape_pm') if dev == 'rib' else ()):
                d(f'prediction of a 500 nm {dev}, {N} copies: {k} (nm)', Y, 'prediction', dev, N, k, scale=1e-3)
            d(f'prediction of a 500 nm {dev}, {N} copies: angle fixed, handbook 3 deg wrong (nm)', Y, 'prediction', dev, N, 'fixed_error_pm', '3', scale=1e-3)
    d('rib, etch depth (pm per nm)', Y, 'prediction', 'rib', '10', 'etch_depth_pm_per_nm')
    for N in ('1', '10'):
        d(f'handbook prior 2 deg, {N} copies (deg)', Y, 'handbook_prior', '2 deg', N)
        for k in ('ten measurements, five rings', 'four measurements, two rings'):
            d(f'TE and TM from one ring, {k}, {N} copies (deg)', Y, 'same_ring', k, N)
    for N in ('1', '10', '30'):
        d(f'angle of a die relative to the wafer average, {N} copies (deg)', Y, 'wafer_map', N)
    Y = 'results/why_it_matters/data/solver_lesson.json'
    for k in get(Y, 'bounds'):
        d(f'false bound at vertical walls, {k}, indices known (deg)', Y, 'bounds', k, 'indices_known')
        if get(Y, 'bounds', k, 'ideal_case'):
            d(f'false bound at vertical walls, {k}, ideal case (deg)', Y, 'bounds', k, 'ideal_case')
        d(f'largest departure of R from 1, {k} (%)', Y, 'bounds', k, 'max_ratio_error', scale=100)
    for f in ('0.5', '2'):
        d(f'false bound, moved nodes, step x{f} (deg)', Y, 'femwell_steps_ideal_case', f'moved nodes, step x{f}')
    d('EMpy (cell-exact) against femwell, ten strips, largest n_eff difference (%)', Y, 'agreement', 'corrected', 'neff_max_rel_diff_ten_strips', scale=100)
    for k in get(Y, 'agreement', 'corrected', 'median_derivative_diff_all'):
        d(f'EMpy (cell-exact) against femwell, 30 structures, median difference of {k} (%)', Y, 'agreement', 'corrected', 'median_derivative_diff_all', k, scale=100)
    a = 'strip_TM_600'
    d('n_eff ratio R, TM 600 nm, tilt 10 deg', FC + 'tilts.json', 'strip_ratio_neff_ng', '10', a, 0)


INPUT = [
    ('3.8', 'Wang et al. 2026: width error (nm) per degree of sidewall angle', 'full text, Europe PMC PMC13079818'),
    ('0.3 0.1', 'local variation: nm, deg; nm (assumed)', 'src/wall_shape_core.py MOD'), ('0.6 0.2', 'rough case (assumed)', 'src/final_checks_analysis.py ROUGH'),
    ('2.75e-6 1.07e-3 4.26 1.55', 'noise for 1 pm, L = 100 um, n_g = 4.26, at 1.55 um', 'results/montecarlo noise model (noise_sourced.py)'),
    ('1.1e-5 1.0e-3', 'fitting errors of Xing et al. 2018', 'results/final/CITATIONS.md'), ('1.4e-3', 'n_eff error of Zhang et al. 2024', 'full text read by U. Sharma'),
    ('75.6 0.8 14.4 197.4 68.2', 'rib and angle result of Zhang et al. 2024 (14.4 = 90 - 75.6)', 'full text read by U. Sharma'),
    ('1.25', 'domain factor of the larger-domain rib case', 'src/final_checks_zhang.py'), ('0.03', 'upper limit of the change of the re-fitted rib dimensions with mesh and dispersion (largest 0.023 nm)', 'results/final_checks/data/zhang.json'),
    ('1.90', 'TE index of a 68.2 nm silicon slab in oxide at 1.55 um (1.9017)', 'closed-form slab mode, n = 3.48 / 1.44'), ('1e-7', 'upper limit of the n_eff change left in the rib fit (TE)', 'results/final_checks/data/zhang.json'),
    ('0.37 0.26 0.5', 'Xing et al. 2018: total errors, local thickness variation (nm)', 'results/final/CITATIONS.md'), ('0.6', 'Selvaraja et al. 2010: linewidth control (nm)', 'results/final/CITATIONS.md'),
    ('3.48 1.44 0.002 1.4 1.2', 'indices, index step, domain half-size (um)', 'src/femwell_batch.py'), ('1.5', 'domain factor', 'src/nominal_tilt_batch.py'),
    ('3.84', '220 nm x tan(1 deg) (nm)', 'geometry'), ('1.04', '0.4034 / 0.3891, Monte Carlo std over bound at vertical walls', 'results/final/HEADLINE_NUMBERS.md'),
    ('0.02', 'upper limit: TM 450 loses 0.014 dB/cm at 5 deg', 'results/wall_shape/data/bend.json'),
    ('0.01', 'R = 1 at vertical walls within 0.1%: largest departure 0.0010 (rounded)', 'results/nominal_tilt/REPORT.md section 3'), ('0.001', 'same, as a fraction', 'results/nominal_tilt/REPORT.md section 3'),
]


def main():
    data()
    L = ['<!-- generated by src/paper_numbers.py; do not edit -->', '# Source of every number in the paper', '',
         '## Computed values', '', '| Value | What | File | Path |', '|---|---|---|---|']
    L += [f"| {'infinite' if v is None or v != v or abs(v) == float('inf') else f'{v:.6g}'} | {t} | `{f}` | `{p}` |" for v, t, f, p in D]
    L += ['', '## Model inputs and quoted values', '', '| Value | What | Source |', '|---|---|---|'] + [f'| {v} | {t} | {s} |' for v, t, s in INPUT]
    open(OUT, 'w', encoding='utf-8').write('\n'.join(L) + '\n')
    print(len(D), 'computed values,', len(INPUT), 'input rows')


if __name__ == '__main__':
    main()
