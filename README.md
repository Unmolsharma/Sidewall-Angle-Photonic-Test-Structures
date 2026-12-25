# Sidewall-Angle Photonic Test Structures

Code, data and LaTeX source for the paper *Identifiability of the Waveguide Sidewall Angle in Silicon Photonic Test
Structures* (U. Sharma and D. Hyde, preprint, December 2026).

Silicon photonic test structures such as ring resonators recover waveguide width and thickness optically, but the
sidewall angle is assumed rather than measured. This project treats the choice of test structures as an
experiment-design problem: full-vector finite-element mode solutions (femwell) give the sensitivity of the effective
and group index to the waveguide geometry, and Fisher information, Cramér–Rao bounds and nonlinear fits show how well
a set of structures determines the angle. Oxide-clad strips are blind to the angle only when the walls are vertical:
mirror symmetry makes the mode index an even function of the angle, so the signal grows with the tilt. At real tilts, strip
rings of several widths read in TE and TM determine the angle without a rib etch. At a 5° tilt the ideal straight-wall bound
is 0.03°, and the realistic value (unknown wall shape, dispersion, trends and local variation) is 1.9° for one copy (fitted; bound 1.5°) and 0.6°
for ten (100 rings; four measurements need 40, or 20 if TE and TM share a ring). Near vertical walls two rib widths are needed instead. All results are simulations.

## Folder map

| Folder | Contents |
|---|---|
| `paper/` | The manuscript: `main.tex`, `sections/`, `figures/`, `refs.bib`; `scripts/` regenerates every figure and table from the data. `CODE_GUIDE.md` explains each script in plain language and how to check it; `CHANGES.md` and `FINAL_CHECKLIST.md` track the editing passes; `archive/v5` is the version before the rewrite about tilted walls. |
| `src/` | Simulation and analysis code: femwell solves, finite-difference derivatives, Fisher/CRLB analysis, structure search, Monte Carlo fits, robustness checks, the provenance audit and the clean-reproduction driver. |
| `results/nominal_tilt/`, `results/wall_shape/`, `results/final_checks/` | The studies behind the present paper: tilted walls; wall shape, dispersion and trends; Monte Carlo, ring errors, rougher variation, large tilts, one rib cross-section. Each has a `REPORT.md`. `results/final_checks/PAPER_NUMBERS.md` gives the source of every number in the paper. |
| `results/why_it_matters/` | Prediction of other devices with the angle fitted or fixed, handbook value as a prior, wafer map, TE and TM from one ring (`REPORT.md`); false angle bound from derivative errors (`SOLVER.md`). |
| `results/final/` | The numbers of the earlier, vertical-wall version (v5), each traced to a data file: `HEADLINE_NUMBERS.md`, `CLAIMS.md`, `ASSUMPTIONS.md`, `CITATIONS.md`, `ENVIRONMENT.md`, `REPRODUCTION.md`, and `audit/` (provenance audit of the results and of the LaTeX). |
| `results/montecarlo/` | Structure search with the strip symmetry imposed, Monte Carlo fits, robustness of the 300 nm rib, noise model. |
| `results/review/` | Local variation, replication, systematic offsets, spatial correlation, fits of femwell data. |
| `results/femwell/`, `results/etchdepth_femwell/` | femwell solve caches (`cache/*.jsonl`, the raw solver output) and derivative databases. |
| `results/original/`, `results/corrected/`, `results/anisotropic/`, `results/etch_depth/`, `results/priors_search/` | Earlier stages (finite-difference EMpy runs, the averaging correction, derivative-method comparison, early searches), kept for provenance; the few inputs the final analysis takes from them are listed as frozen inputs in `results/final/REPRODUCTION.md`. |
| `archive/` | Superseded material: the first write-up, early notes and earlier paper versions (`archive/paper/v1`, `v3`, `v4`; v5 is in `paper/archive/v5`). |

Logs under `results/*/logs/` record the paths that were current when each script ran, so older logs still name the
pre-reorganization folders (`results_final/`, `data/`, ...). Full-text PDFs of the cited papers are not included
(copyright).

## Reproducing the paper

Two Python 3.12 environments were used; the exact versions are in `results/final/ENVIRONMENT.md`.

```bash
# main environment: analysis, figures 2-6, tables
python -m pip install numpy==2.2.3 scipy==1.16.2 matplotlib==3.10.7
# separate femwell environment: mode solves and Fig. 1
python -m pip install femwell==0.1.12 scikit-fem==12.0.2 gmsh==4.15.2 shapely meshio
```

From the repository root, with the main environment active:

```bash
# 1. Figures and tables from the committed data (about 3 min). Fig. 1 re-solves two modes, so point
#    FEMWELL_PYTHON at the femwell environment's interpreter (PowerShell: $env:FEMWELL_PYTHON = "...").
FEMWELL_PYTHON=/path/to/femwell-env/python python paper/scripts/make_all.py

# 2. The PDF
cd paper && latexmk -pdf main.tex && cd ..

# 3. Trace every number in the LaTeX to its data file (writes results/final/audit/PAPER_AUDIT.md)
cd src && python paper_numbers.py && cd ..
python src/provenance_audit.py --paper
```

The bounds of the present paper are recomputed from the committed solves with `nominal_tilt_*.py`, `wall_shape_analysis.py` and
`final_checks_analysis.py`, `final_checks_mc.py`, `why_it_matters.py`, `solver_lesson.py` (see the docstrings; a few minutes in all).

Full recomputation of the earlier, vertical-wall results from the raw femwell solve caches (derivatives, Fisher bounds, search, Monte Carlo, robustness,
summaries; about one hour), compared file by file with the committed results in `results/final/REPRODUCTION.md`:

```bash
cd src && FEMWELL_PYTHON=/path/to/femwell-env/python python reproduce_all.py
```

The femwell solves themselves (`src/femwell_batch.py`, `src/etchdepth_femwell_batch.py` and the other `*_batch.py`
scripts, femwell environment) take many hours and are not rerun by `reproduce_all.py`; their caches are committed.
