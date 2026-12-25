# Code guide

What each script behind a figure, a table or a main number does, and how you can check it. The paper has 6 figures, 4 tables and
a few headline numbers; all come from the scripts below.

## How the pieces fit together

1. **Mode solves** (slow, already done). femwell computes the effective index of each waveguide for the normal shape and for
   slightly changed shapes. The raw answers are stored in `results/*/cache/*.jsonl`, one line per solve.
2. **Bounds** (fast). The analysis scripts turn the solves into slopes ("how much does the index move per nm of width?") and
   then into the smallest possible error of the angle. They write `results/*/data/*.json`.
3. **Fits** (about a minute or more). Simulated chips are measured with noise and fitted, to see if a real fit reaches the bound.
4. **Figures, tables and text** read the `.json` files. An audit compares each decimal number in the text with them.

**Words used here.** *Ten strips*: widths 400, 450, 500, 550 and 600 nm, each in TE and TM. *Two-width set*: five TE strips and TE
ribs of 300 and 500 nm on a 50 nm slab. *Ideal case*: straight walls, no local variation. *Realistic case*: wall shape, material
dispersion, trends with width and local variation are unknown too. *Bound*: the best possible one-sigma error of the angle.

## The general check

Run commands from `src/` with the main Python, unless "femwell" is stated. A script overwrites its own data file with the same
values, so after a rerun ask git what changed:

```bash
git diff --stat -- ../results ../paper/sections
```

No output means that you got exactly the committed values. This was tested on 2026-12-25 in a fresh copy of the repository for each
command below that needs no femwell. Most take a few seconds, `final_checks_mc.py fit` about a minute and
`final_checks_mc_full.py` two to three. Two files changed, and no number in the paper with them:
- `mc.json`: changes of about one part in a million, from rounding in the fits.
- `ribs.json`: only its finer-mesh entries ("mesh r8") change, by at most 0.02%, and a block for 0° appears. The file was written before the
  last finer-mesh solves were added. The paper does not use these entries.

On another computer, tiny differences in other files are normal too. To put the committed files back: `git restore ../results`.

To look up any number in the paper, search for it in `results/final_checks/PAPER_NUMBERS.md`. Each row gives the full value, its
meaning, the file and the place in the file.

## Checks by hand (calculator only)

| Statement in the paper | Calculation |
|---|---|
| A 1° tilt looks like a 3.84 nm width change | 220 nm × tan 1° = 3.84 nm |
| Index error for 1 pm | 4.26 × 1 pm / 1550 nm = 2.75e-6 |
| Group-index error for 1 pm | √2 × 1 pm × 4.26² × 100 µm / (1550 nm)² = 1.07e-3 |
| Handbook prior of 2°, one copy: 1.21° | 1 / √(1/1.53² + 1/2²) = 1.21 |
| Same, ten copies: 0.56° | 1 / √(1/0.58² + 1/2²) = 0.56 |
| Rib, handbook 3° wrong: 2.29 nm | √(1.03² + (3 × 0.680)²) = 2.29 |
| Rib, angle fitted, ten copies: 1.10 nm | √(1.03² + (0.58 × 0.680)²) = 1.10 |
| 2 nm of etch error: 1.33 nm | 2 × 0.667 = 1.33 |
| Fit error 22% above the bound | 1.87 / 1.53 = 1.22 |

(1.03 nm is the rib error with the angle fixed at the right value, ten copies; it is in `why.json`.)

## Figures

Run `python paper/scripts/<name>.py` from the repository root. Each draws one PDF into `paper/figures/`.

### Fig. 1: why a vertical strip cannot see a tilt (`fig1_sections.py`, femwell)
- **In:** nothing from disk except the solver settings. It solves two modes again: a 500 nm strip, and a 500 nm rib on a 90 nm slab.
- **Does:** draws the light intensity, then computes how strongly each height of the wall acts on the index, and the center of that
  weight.
- **Out:** `fig1_sections.pdf`, with R printed in the panels.
- **Check:** the strip weight must be symmetric about mid-height, so R = 1. The rib weight sits low on the wall, so R is below 1 (0.790).

### Fig. 2: angle/width ratio R (`fig2_ratio.py`)
- **In:** `results/final_checks/data/tilts.json`, entry `strip_ratio_neff_ng`.
- **Does:** plots R against strip width at tilts of 0, 5 and 10°. If all strips had the same R, the tilt would be hidden.
- **Check:** all points at 0° lie on 1. At 5°, TM 400 is 1.040 and TM 600 is 0.918 in the file and in the plot.

### Fig. 3: bound against tilt (`fig3_tilt.py`)
- **In:** `results/final_checks/data/tilts.json`, entry `bounds`. **Does:** plots the same numbers as Table I.
- **Check:** compare a few points with Table I, for example the ten strips at 5°: 0.030 (ideal) and 1.53 (realistic, one copy).

### Fig. 4: bound against how well the wall shape is known (`fig4_shape.py`)
- **In:** `results/wall_shape/data/tilts.json`, entry `prior`, from `python wall_shape_analysis.py tilts`.
- **Check:** the left end of the "shape only" curves must meet the ideal values (0.030 and 0.22). The curves may only rise to the right.

### Fig. 5: bound against copies (`fig5_copies.py`)
- **In:** `results/final_checks/data/copies.json`, from `python final_checks_analysis.py copies`.
- **Check:** at 5° the "strips, realistic" curve is 1.53 at 1 copy and 0.58 at 10. It falls more slowly than 1/√N, because copies do not
  average the wall shape.

### Fig. 6: measuring against assuming (`fig6_why.py`)
- **In:** `results/why_it_matters/data/why.json`, entry `prediction`, from `why_it_matters.py` (below).
- **Check:** in each panel a "fixed" curve crosses its "fitted" line where the handbook error equals the bound: 1.5° for one copy, 0.58° for ten.

## Tables

### Table I: bound against tilt (`src/final_checks_analysis.py tilts`, then `src/final_checks_table.py`)
- **In:** the solve caches of `results/nominal_tilt/`, `results/wall_shape/` and `results/final_checks/`.
- **Does:** computes the bound for three sets, seven tilts and several cases. The second script only rounds and writes LaTeX.
- **Out:** `results/final_checks/data/tilts.json` and `paper/sections/tab_main.tex`.
- **Check:** strips are infinite at 0° in every row. The "ten strips" ideal bound times the tilt is nearly constant at small tilts
  (0.063 × 2, 0.045 × 3 and 0.030 × 5 are 0.13 to 0.15).

### Table II: best sets of strips (`src/final_checks_analysis.py search`)
- **In:** the same caches. **Does:** tries every subset of the ten strips in the realistic case and keeps the best of each size.
- **Out:** `results/final_checks/data/search.json`. The table is typed by hand and checked by the audit.
- **Check:** a larger set can never be worse. The last row equals Table I at 5° (1.53 and 0.58).

### Table III: other numerical settings (`src/wall_shape_analysis.py checks`)
- **In:** solves with half and double steps, a finer mesh, a larger domain and separate meshes. **Out:** `results/wall_shape/data/checks.json`.
- **Does:** computes the 5° bounds again from each set of solves.
- **Check:** within a column the numbers should agree to about 2%. A large jump would mean that the solver settings decide the result.

### Table IV: false angle information (`src/solver_lesson.py`)
- **In:** the saved derivatives of EMpy (`results/original`, `results/corrected`) and femwell (`results/femwell`,
  `results/nominal_tilt`). No new solves.
- **Does:** computes the bound of the ten strips at vertical walls without telling the program about the mirror symmetry.
- **Out:** `results/why_it_matters/data/solver_lesson.json` and `SOLVER.md`.
- **Check:** the true answer is "no bound", so each finite value is false and larger is better. With the symmetry imposed the script gives
  infinity. "R error" shows directly how far each solver is from the exact R = 1.

## Main numbers

### 0.03° ideal, 1.5° and 0.58° realistic bounds
These are the 5° column of Table I. The model is in three files:
- `src/nominal_tilt_core.py` reads the solves and forms slopes: (index at +step minus index at −step) / (2 × step).
- `src/noise_sourced.py` holds the noise (Eq. 7); `src/review_analyses.py` and `src/review_feasibility.py` the priors and the bound (Eqs. 5 and 6).
- `src/wall_shape_core.py` adds wall shape, dispersion, trends, local variation and copies (Section II-D).

**Check:** compare the assumed values in Section II-D with `MOD` and `TREND` at the top of `wall_shape_core.py`: 0.3 nm, 0.1 nm, 0.3°, and
1 nm and 0.3° per 100 nm.

### 1.9° and 0.6°: errors of real fits (`src/final_checks_mc.py`, `src/final_checks_mc_full.py`)
- **In:** `results/final_checks/data/mc_design.json` (the random chips) and `cache/mc.jsonl` (their solves).
- **Does:** the first script fits 60 chips whose data come from femwell, and tests a fast polynomial that replaces the solver. The second
  uses the polynomial for 2000 chips with all unknowns.
- **Out:** `mc.json` and `mc_full.json` in `results/final_checks/data/`.
- **Check:** in `mc_full.json`, "realistic, 1 copy, tilt 5 deg" has `rms_error_deg` 1.87 and `bound` 1.53; with 10 copies 0.56 and 0.58. In
  `mc.json`, femwell data (1.51) and polynomial data (1.50) must agree for the same chips. A fit error clearly below the bound would be a warning
  sign; 0.56 against 0.58 is within the 95% interval.

### When measuring beats assuming, wafer map, shared rings (`src/why_it_matters.py`)
- **In:** the saved solves at 5° only.
- **Does:** predicts the resonance of another strip or rib from the ten strips, with the angle fitted or fixed at a wrong value. It
  also adds a handbook prior, compares one die with the wafer average, and lets TE and TM share a ring.
- **Out:** `results/why_it_matters/data/why.json` and `REPORT.md`.
- **Check:** the calculator table above reproduces the prior, the rib and the etch-depth numbers.

### Strips are blind only at vertical walls (`src/nominal_tilt_symmetry.py`)
- **In:** solves at vertical walls and at real tilts. **Out:** `results/nominal_tilt/data/symmetry.json`.
- **Does:** predicts the angle signal at a tilt from the curvature at 0° alone and compares it with the direct solves.
- **Check:** the signal `X` is close to zero at 0° and grows with the tilt. At 1° the prediction and the direct solves agree within about
  30% for eight of the ten strips. TE 500 and TM 500 have a very weak signal, so they do not agree in relative terms. Without a computer: turn the strip upside down; the leaning walls lean the other way, and
  the glass is the same, so the index cannot change.

### Rib numbers and −711 pm (`src/nominal_tilt_sets.py ribs`, `predict`)
- **In:** `results/nominal_tilt/cache/solves.jsonl`.
- **Does:** `ribs` gives the bounds of sets with one or two ribs. `predict` fits strips with a wrong angle and predicts a rib from the result.
- **Out:** `ribs.json` and `predict.json` in `results/nominal_tilt/data/`.
- **Check:** the error of "both walls tilt" must equal the sum of the two separate errors: −1333 + 623 = −710.
- **Note:** this file gives −710.5. The −711 in the paper is the earlier value −710.8 (`src/crosschecks.py`,
  `results/final/data/crosschecks.json`), from solves in which each shape had its own mesh. The difference is 0.05%.

### Smaller numbers

| Numbers | Command | Data file |
|---|---|---|
| 0.5° smallest visible tilt; no 600 nm strips; false 2.9° | `nominal_tilt_strips.py` | `nominal_tilt/data/strips.json` |
| Ring errors, unknown wavelength offset (ideal case) | `nominal_tilt_sets.py robust` | `nominal_tilt/data/robust.json` |
| Different oxide above and below | `nominal_tilt_sets.py cladding` | `nominal_tilt/data/cladding.json` |
| Reading many resonances (0.007°, 0.026°) | `nominal_tilt_broadband.py` | `nominal_tilt/data/broadband.json` |
| Wall-shape priors and decay lengths | `wall_shape_analysis.py bounds` | `wall_shape/data/bounds.json` |
| Error from ignoring the wall shape | `wall_shape_analysis.py bias` | `wall_shape/data/bias.json` |
| Limit for unlimited copies (0.09°) | `wall_shape_analysis.py copies` | `wall_shape/data/copies.json` |
| Which local variation matters most | `final_checks_analysis.py drivers` | `final_checks/data/drivers.json` |
| Better or worse readout | `final_checks_analysis.py readout` | `final_checks/data/readout.json` |
| Length error, rough case | `final_checks_analysis.py extra` | `final_checks/data/extra.json` |
| Without TM 400; step check at 10 and 15° | `final_checks_analysis.py no_tm400 tilt_checks` | `no_tm400.json`, `tilt_checks.json` |
| Bend loss (femwell, new solves) | `wall_shape_bend.py`, `final_checks_bend.py` | `bend.json` in `wall_shape/` and `final_checks/` |
| Rib of Zhang et al. (femwell, new solves) | `final_checks_zhang.py` | `final_checks/data/zhang.json` |

## The mode solves (femwell; many hours; no need to repeat)

| Script | What it solves | Stored in |
|---|---|---|
| `femwell_batch.py` | Vertical walls; also holds the geometry and mesh used by the others | `femwell/cache/` |
| `nominal_tilt_batch.py` | Strips and ribs with tilted walls | `nominal_tilt/cache/` |
| `wall_shape_batch.py` | Bowed, footed and rounded walls | `wall_shape/cache/` |
| `final_checks_batch.py` | Tilts of 10 and 15°, and the random chips of the fits | `final_checks/cache/` |

**Check one solve yourself:** pick a line in a cache file, build the same cross-section in any other mode solver (silicon 3.48, oxide 1.44,
1550 nm, 220 nm high, the width measured at the bottom) and compare n_eff. The best independent test is a strip and its mirror image: they must
give the same index.

## Text, references and audit

| Script | Does | Check |
|---|---|---|
| `src/paper_numbers.py` | Lists the source of each number | Stops with an error if a data entry is missing |
| `src/provenance_audit.py --paper` | Compares each decimal number in the LaTeX with that list | Must report 0 untraced |
| `src/make_literature.py` | Writes `refs.bib` and `LITERATURE.md` | Open a DOI and compare |

**Limits of the audit.** It skips whole numbers. A wrong number can also pass by chance if it is close to another value in the list; about a third of
random numbers would. For the numbers that matter, look at the row in `PAPER_NUMBERS.md` yourself.
