# arXiv version, 2026-12-25

No existing result changed. New numbers come from `src/why_it_matters.py` and `src/solver_lesson.py` (`results/why_it_matters/`),
which use saved solves only.

**New.** Section "When is measuring better than assuming?" with Fig. 6; "Mapping the angle across a wafer"; TE and TM read from one
ring; appendix paragraph and Table IV on false angle information from derivative errors; four contributions instead of three.

**Changed in meaning.**
- Introduction: what the angle is for. The fitted width hides a wrong angle for strips; ribs show it, if they share the strip's angle.
- The bound is called a Bayesian (hybrid) Cramer-Rao bound, not the limit of an unbiased fit.
- The signal is proportional to the tilt at small tilts only; the 600 nm TM strip levels off (Fig. 2b), "consistent with" mode mixing.
- "Ten copies" is stated as 100 rings, with the 40- and 20-ring options beside it.
- At vertical walls strips fail; two rib widths give a finite bound but several degrees in the realistic case.

**Wording and references.** "Other work extracted", "data used by Zhang et al."; Janz et al. cited as published (Opt. Express 32, 551);
capitals protected in `refs.bib`; added Wang et al. 2026, Simsek et al. 2026 and Shahwar et al. 2024 (sidewall angles above 85 degrees
generally required; design advice); Butt et al. assume vertical walls.

**Shortened.** Related work, Nonlinear fits, Appendices C and D (the rib table became text), Conclusion. Fig. 5 is one column wide.
Dropped: the comparison with the trimming range of Jayatilleka et al. and the sentence that the mismatch affects most circuits.

**Code guide.** `CODE_GUIDE.md` explains each script behind a figure, table or main number and how to check it.

# Rewrite of 2026-12-25: tilted walls

The previous version (v5, "strips are blind to the angle, two rib widths fix it") is in `paper/archive/v5`, with its own
`CHANGES.md` and figure scripts. Its scripts run from their old place at commit `3a39259`.

**Why.** The old main claim holds only at vertical walls. A reader could refute it with one simulation at 5 degrees.
Details: `results/nominal_tilt/REPORT.md`, `results/wall_shape/REPORT.md`, `results/final_checks/REPORT.md`.

## Kept

Title, authors, affiliations, acknowledgment, IEEE format, first two introduction paragraphs (two small corrections), the
related-work subsection apart from the changes below, the perturbation derivation at vertical walls, Fig. 1.

## New claim

| Before (v5) | Now |
|---|---|
| No set of strips can determine the angle | True only at vertical walls. The index is even in the angle, so the signal grows with the tilt |
| One rib is not enough, two rib widths are | The near-vertical case, moved to Appendix A |
| 0.39° ideal, 4.4° for one copy (two-width set) | Ten TE+TM strips at 5°: 0.03° ideal, 1.9° realistic for one copy (fitted; bound 1.5°), 0.6° for ten |
| Fabrication consistency, not readout, is the limit | Local variation, wall shape **and** the group-index precision |
| 711 pm per degree | −711 pm if both walls tilt, −1333 pm if only the strip walls tilt, +623 pm if only the rib walls tilt |
| Unknowns: indices, etch depth, rib angle | Also wall shape, dispersion slopes, trends with width, local variation |

## Related work

- Deleted "None of these works extracts the sidewall angle". Zhang et al. 2024 estimated the angle of one rib optically
  (75.6°, within 0.8° of STEM, no uncertainty given); the paper says so and explains why their 0.8° and our realistic
  error are not comparable.
- Added Tian et al. 2021 (Nature Photonics; arXiv 2104.01158) and Mittal and Balram 2022. Both checked at Crossref and arXiv.
- The NRC application takes the angle as an input. TE/TM coupling at slanted walls is stated as known (Dai 2015).

## Cut from the paper (still in v5 and in `results/`)

MZI readout; stages A to E and their figure; slab sweep figure; best set of eight with ribs; measurement-model variants
(correlated errors, temperature, gas-cell reference); local-variation grid; spatial correlation, gradients and placement;
systematic offsets table; prediction of other devices; Monte Carlo figure and surrogate ablation; EMpy comparison; greedy search.

## Figures

1. Cross-sections and wall weight (unchanged). 2. Angle/width ratio against width, TE and TM. 3. Bound against tilt, ideal and
realistic. 4. Bound against wall-shape uncertainty. 5. Error against number of copies.

## Provenance

`src/paper_numbers.py` writes `results/final_checks/PAPER_NUMBERS.md`, one row per value with its file and path, and
`src/provenance_audit.py --paper` traces the LaTeX against that file only (before: against every result of the project).
