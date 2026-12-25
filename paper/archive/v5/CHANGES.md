# Pre-submission pass (2026-12-25): changes

Baseline: commit `4cf4e55`. No result changed value. Every number in the LaTeX still traces to `results/final/`
(paper audit: 480 numbers, 0 untraced). The count fell from 485 because five ring-only values were removed from
Results (the slab paragraph now leads with the ring-and-MZI values, and the "1.08° for rings alone" duplicate of
Appendix B is gone), and one was added (the "0.1 pm" in the Table II caption). One new derived number: 280 pm in
Discussion VI-A, which is 0.39° × 711 pm/° = 277 pm rounded to two significant figures. It is an integer, so the audit
does not check it.

The old "Unresolved 1" (ring-and-MZI against ring-only headline numbers) is settled: the readout is a ring plus an
optional MZI, the headline numbers are the ring-and-MZI values, and ring-only values remain only in Appendix A and as
brief comparisons.

## Front and back matter (`main.tex`)

| Before | After |
|---|---|
| `Unmol~Sharma and David~[LAST NAME]` | `Unmol~Sharma and David~Hyde` |
| Manuscript received [date]; revised [date]. | Preprint, December 2026. (Corresponding author: Unmol Sharma.) |
| U. Sharma is with Vanderbilt University, Nashville, TN, USA (e-mail: [e-mail]). D. [LAST NAME] is with the SOL Lab, Vanderbilt University, Nashville, TN, USA (e-mail: [e-mail]). | Two footnotes: U. Sharma is with the Department of Electrical and Computer Engineering, Vanderbilt University, Nashville, TN 37235 USA (e-mail: unmol.sharma@vanderbilt.edu). / D. Hyde is with the Department of Computer Science, Vanderbilt University, Nashville, TN 37235 USA (e-mail: david.hyde.1@vanderbilt.edu). |
| Acknowledgment: (placeholder) | The authors thank the members of the SOL Lab at Vanderbilt University for helpful discussions, and the developers of femwell [39], scikit-fem [40], NumPy and SciPy, on which the simulations in this work are built. (femwell and scikit-fem already had verified entries in `refs.bib`; NumPy and SciPy have none, so they are named without a citation.) |
| …are available in the project's GitHub repository. | …are available at \url{https://github.com/Unmolsharma/Sidewall-Angle-Photonic-Test-Structures}. |

All `\todo` notes are gone. Since none is left, the `\iffinal` switch and the todonotes package were removed rather
than set to `\finaltrue`; the todonotes warning is gone with them.

## Abstract (219 words)

| Before | After |
|---|---|
| This is a consequence of symmetry. In an oxide-clad strip, a wall tilt is equivalent, to first order, to a width change, so no set of strip structures can determine the angle. | We show that in an oxide-clad strip, mirror symmetry makes a wall tilt equivalent, to first order, to a width change, so no set of strip structures can determine the angle. |

The abstract uses none of CRLB, FEM, MZI, FSR, TE/TM, so it needs no abbreviation definitions.

## Introduction

| Before | After |
|---|---|
| …cross-sectional electron microscopy or atomic force microscopy at sampled sites | …atomic force microscopy (AFM) at sampled sites |
| …of a low-order and a high-order MZI, mapped them… | …of a low-order and a high-order Mach–Zehnder interferometer (MZI), mapped them… (first use of MZI) |
| …0.26 nm on an MPW die | …0.26 nm on a multi-project-wafer (MPW) die |
| rings and microdisks read in TE and TM | rings and microdisks read in transverse-electric (TE) and transverse-magnetic (TM) polarization |
| …checked against STEM | …checked against scanning transmission electron microscopy (used once, so spelled out) |
| cross-sectional TEM is destructive, AFM and SEM are local | cross-sectional transmission electron microscopy is destructive, AFM and scanning electron microscopy (SEM) are local |
| …angles of EUV scatterometry…; …limits of optical CD metrology… | …angles of extreme-ultraviolet scatterometry…; …limits of optical critical-dimension metrology… (each used once) |
| *Two widths restore identifiability.* Five strip rings and two rib rings bound the angle at 0.39° with shared process parameters and a 1 pm readout, … | *Two widths restore identifiability.* Five strip and two rib structures with ring (and optional MZI) readout bound the angle at 0.39° with shared process parameters and 1 pm resonance precision, … |

## Theory

| Before | After |
|---|---|
| …read out by a ring resonator and, in some of the sets we compare, also by a Mach–Zehnder interferometer (MZI). | …read out by a ring resonator and, optionally, also by an MZI. (MZI now defined in the introduction) |
| …the group index n_g through the free spectral range; | …through the free spectral range (FSR); (FSR appears in the next equation) |
| Eqs. (5), (6) and text: wall height *h* | wall height *H* (*h* is also the derivative step throughout Methods, Results and the captions) |

## Test structures (Section III-C)

| Before | After |
|---|---|
| Adding an MZI to each ring changes the bound of the proposed set by about 1% (Appendix A), so we propose rings only. Several results below were computed with the MZI included, and we label them as such. | The proposed set reads each structure with a ring and, optionally, an MZI. Rings alone give nearly the same bound (Appendix A), and the MZI's small gain assumes that a broad fringe is located as precisely as a narrow resonance, which we cannot support from the literature. Results that include the MZI are labeled "ring and MZI". |

## Results

| Before | After |
|---|---|
| Table II caption: …MC: standard deviation of the fitted angle at 1 pm (ring and MZI), … The ring-only best set of eight has a different composition from the ring-and-MZI one; it is a numerical optimum and not proposed (Section V-C). | …Each structure is read by a ring and, optionally, an MZI; the 0.1 pm and MC columns are for ring and MZI. … MC: standard deviation of the fitted angle at 1 pm, … The best sets of eight differ in composition between the two readouts; they are numerical optima and not proposed (Section V-C). |
| Fig. 1(c): …weight W along the right wall versus height above the pivot, normalized to its maximum, with the centroids… | …weight W along the right wall, normalized to its maximum, versus height above the pivot in units of the wall height H, with the centroids… |
| Fig. 2 caption: R=(y_c−y_pivot)/(h/2) | R=(y_c−y_pivot)/(H/2) |
| The two-width set consists of strip TE rings at the five widths plus ribs of 300 nm and 500 nm on a 50 nm slab. Read by rings alone it gives σθ = 0.393°; adding an MZI to each ring changes the bound by about 1%, to 0.389° (0.389–0.400° over steps), so we propose rings only (Appendix A). | …on a 50 nm slab, each structure read by a ring and, optionally, an MZI. With the MZI it gives σθ = 0.389° (0.389–0.400° over steps); rings alone give nearly the same bound (0.393°), and the MZI's small gain rests on an assumption about fringe location that we cannot support from the literature (Section III, Appendix A). |
| For rings alone it is lowest at 50 nm (0.393°), rises slowly toward thinner slabs, to 0.408° at 40 nm and 0.420° at 30 nm, and rises quickly toward thicker ones, to 0.600° at 90 nm and 4.09° at 150 nm. With an MZI the values are within 1% of these (0.389°, 0.403°, 0.414°, 0.597° and 4.09°). 50 nm is the best of the slabs simulated (30–150 nm). | With ring and MZI it is lowest at 50 nm (0.389°), rises slowly toward thinner slabs, to 0.403° at 40 nm and 0.414° at 30 nm, and rises quickly toward thicker ones, to 0.597° at 90 nm and 4.09° at 150 nm; rings alone give values within 1% of these. The 50 nm slab is the best of those simulated (30–150 nm). (matches Fig. 4, which is ring and MZI; no sentence starts with a number) |
| …raises the two-width bound from 0.39° to 1.07° (1.08° for rings alone). | …from 0.39° to 1.07°. (the ring-only value stays in Appendix B) |
| Monte Carlo fits: To test whether an actual estimator reaches the linearized bound, we fitted simulated noisy data with the full nonlinear model, using polynomial surrogates of the femwell solutions as the forward model (Appendix D). The decisive test… | On surrogate data the nonlinear fits reach the bound (Table II, Appendix D). The decisive test… (the removed sentence repeated Methods IV-D almost word for word) |
| …the root-mean-square bias gain is… | …the root-mean-square (RMS) bias gain is… (RMS is used in Appendix D) |
| …linear or quadratic in (W − W̄)/100 nm… | …(w − w̄)/100 nm… (W is the wall weight; w is the width) |
| κ = t tan 1° | κ = t tan(1°) (same form as elsewhere) |
| 95% bootstrap interval (here and in Appendix D) | `\qty{95}{\percent}` (siunitx, same output) |

Tables III and IV and Fig. 6 (generated by `paper/scripts/`): the local spreads were σ_w, σ_θ, σ_t, and σ_θ is also
the CRLB on the angle (the y axis of the same figure). They are now σ_w^loc, σ_θ^loc, σ_t^loc, and the Table IV caption
defines them. Table VI: correlation as exp(−r/ℓ) over a distance r, cell pitch a (was exp(−d/L) and s, which clashed
with the etch depth d, the ring length L and the slab thickness s).

## Discussion

| Before | After |
|---|---|
| A bound of 0.39° (shared parameters, 1 pm) sounds coarse next to that, but a designer uses the predicted resonance of other devices, not the angle itself. In the ideal case of shared process parameters, the two-width set predicts a strip ring to 0.46 pm and a rib ring to 0.77 pm at a 1 pm readout (Section V-H), because the combination of angle, width and thickness that sets each resonance is far better determined than the angle. | An angle error of 0.39° (the shared-parameter bound at 1 pm) would alone correspond to about 280 pm in a rib resonance. The fitted angle, width and thickness errors are correlated, however, so the combination that sets a resonance is far better determined: in the ideal case of shared process parameters, the two-width set predicts a strip ring to 0.46 pm and a rib ring to 0.77 pm at a 1 pm readout (Section V-H). |
| …would carry the two-width set: strip TE rings at five widths from 400 to 600 nm and rib rings 300 nm and 500 nm wide on a 50 nm slab. The rings would be read… | …strip TE waveguides at five widths from 400 to 600 nm and ribs 300 nm and 500 nm wide on a 50 nm slab, each read by a ring with an optional MZI. The rings would be read… |
| …for example from a multi-project-wafer (MPW) run… | …from an MPW run… (defined in the introduction) |
| …spatial correlation only as exp(−d/L)… | …exp(−r/ℓ)… |

## Appendices

| Before | After |
|---|---|
| A: The MZI gain therefore depends on locating a broad fringe as precisely as a narrow resonance, an assumption we cannot support from the literature, and we base the proposal on rings. Several results were computed with the MZI included, and we label them as such. | The MZI gain thus depends on locating a broad fringe as precisely as a narrow resonance, an assumption we cannot support from the literature. The proposed set therefore reads each structure with a ring and, optionally, an MZI: rings alone give nearly the same bound, and results that include the MZI are labeled as such. |
| C: …lengths L of 0.05 to 5 mm and correlated the offsets as exp(−d/L), with the copies placed in cells of pitch s… (and L, s in the next sentences) | …lengths ℓ of 0.05 to 5 mm and correlated the offsets of two structures a distance r apart as exp(−r/ℓ), with the copies placed in cells of pitch a… |
| C: …array of n√N columns…, with n the number of designs | …M√N columns…, with M the number of designs |

## Unchanged on purpose

- Best-set wording (CRLB 0.139° against 0.207° spread on femwell data, not explained by the 300 nm rib's data error,
  not proposed) is as it was everywhere.
- The Jiao & Pikus "[Working Title]" stays; the checklist line to recheck it stays.
- No result, data file or analysis value changed.

## References (`refs.bib`, regenerated by `src/make_literature.py`)

Fixes are in a new `BIBFIX` table in `src/make_literature.py`, each checked against Crossref, OpenAlex or PyPI:

- `xing2023`: ACS Photonics **10**(4), 928–944, 2023 (was the article id as pages, no volume, 2022 online date).
- `bogaerts2012`: year 2012 (print issue; Crossref gave the 2011 online date).
- `alassaad2007`: pages 326–338 (was 326).
- `klein2025`: "Proc. SPIE, …" and the bogus page "5" dropped (the SPIE volume could not be verified, the DOI is kept).
- `silver2007`, `frey2006`: booktitle "Proc. SPIE, …" instead of "SPIE Proceedings …".
- `femwell`: year 2025 (version 0.1.12 on PyPI); `empy`: author Lorenzo Bolla, year 2026 (version 2.2.3 on PyPI).
- `janz2023`: note that the preprint appeared in Optics Express 32(1), 551 (see checklist item 7).

Every cited entry is used and every `refs.bib` entry is cited (the generator writes only cited keys). No new
reference was added.

## Figures and tables

- Fig. 1(c) axis label (y − y_pivot)/h → (y − y_pivot)/H; Fig. 6 legend title σ^loc (scripts changed, figures
  regenerated from the same data).
- `paper/scripts/style.py` saves figures without a creation date, so rerunning the scripts gives byte-identical PDFs
  (Fig. 1 re-solves two modes, and femwell can differ in the last bits between runs; that is not visible).
- Checked at final size: axis labels readable, units on every axis, panel letters match the captions.

## Repository reorganization (no change to the paper's content; PDF text identical before and after)

- `results_<stage>/` → `results/<stage>/` (anisotropic, corrected, etch_depth, etchdepth_femwell, femwell, final,
  montecarlo, priors_search, review); `results/CORRECTED_VS_ORIGINAL.md` → `results/corrected/`.
- Root `data/` → `results/original/data/`; `figures/{original_averaging_pre_fix, corrected_averaging, femwell}` →
  `results/{original, corrected, femwell}/figures/`.
- `WRITEUP.md`, `WRITEUP.pdf` → `archive/writeup/`; `notes/` → `archive/notes/`; `paper/archive/{v1, v3, v4,
  v4_overleaf.zip}` → `archive/paper/`.
- Deleted from the index: 7 tracked `src/__pycache__/*.pyc` files (build artifacts). Nothing else was deleted.
- Paths updated in all code, docs and generated path labels; logs and raw data keep the paths current when they
  were written. `make_headline_numbers.py` now follows renames when it looks up each source file's commit, and
  `reproduce_all.py` and `record_environment.py` read the femwell interpreter from `FEMWELL_PYTHON`.
- Full clean reproduction rerun on the new layout (`src/reproduce_all.py`, 56 min): 46 files compared, 42 identical,
  2 within 1e-9, 2 differing (the same `strips_info` files as before), 0 missing. The run exposed an older gap: the
  `results/review/data/*.json` inputs of `make_headline_numbers.py` were never copied into the clean tree. They are now
  declared frozen inputs, and the last two steps were completed in the same tree (`results/final/reproduction/steps.log`).

---

# Previous pass (final editing pass, before 2026-12-25): changes

Baseline: your Overleaf export, imported unchanged in commit `b495ecc` ("Import Overleaf edits"). The previous
version is kept in `archive/paper/v4/`, and the export itself in `archive/paper/v4_overleaf.zip`. No result, data
file or analysis code was changed. All values in the text trace to `results/final/` (provenance audit: 485 numbers,
0 untraced).

**Your sentences changed: 20** (abstract 9, introduction 10, theory 1). Four of these are US-spelling-only changes.
Each one is listed below with before/after.

---

## Abstract (`sections/abstract.tex`)

Word count: 224 in your version → 220 (counting each number and unit as a word). The required additions (first-order
qualifier, local-variation levels, 61 copies / 1.5×, systematic-offset clause) made trimming elsewhere necessary.

| # | Before (yours) | After |
|---|---|---|
| A1 | Silicon photonic devices work by interference, so nanometre-scale errors in the waveguide cross-section shift their behavior. | …so nanometer-scale errors… (spelling only) |
| A2 | Foundries monitor waveguide width and thickness non-destructively using optical test structures such as ring resonators, but they always assume the sidewall angle rather than measure it. | Foundries monitor waveguide width and thickness with optical test structures such as ring resonators, but assume the sidewall angle rather than measure it. (word budget; "always" was also stronger than the literature supports) |
| A3 | We show that this is a consequence of symmetry. | This is a consequence of symmetry. (word budget) |
| A4 | In an oxide-clad strip, a wall tilt is equivalent to a width change, resulting in no set of strip structures that can determine the angle. | In an oxide-clad strip, a wall tilt is equivalent, to first order, to a width change, so no set of strip structures can determine the angle. (as requested) |
| A5 | This causes an unmeasured 1° tilt to be absorbed silently into the fitted width, yet shifts the predicted resonance of a rib device on the same chip by about 711 pm. | An unmeasured 1° tilt is absorbed silently into the fitted width, yet shifts the predicted resonance of a rib device on the same chip by about 711 pm. (as requested) |
| A6 | A partially etched rib breaks the symmetry, but a single rib cannot recover the angle, because its separate etch introduces its own depth and angle. Two widths of the same rib can. | …introduces its own depth and angle; two widths of the same rib can. (two sentences joined) |
| A7 | Using finite-element mode solutions, Fisher information and nonlinear fits, we find that strip rings combined with two rib widths bound the sidewall angle at 0.39° for a 1 pm resonance precision when all structures share their process parameters. | Using finite-element mode solutions, Fisher information and nonlinear fits, we find that strip rings plus two rib widths bound the angle to 0.39° at 1 pm resonance precision when all structures share process parameters. (word budget) |
| A8 | Under the assumption of realistic local variation, this is raised to 4.4° for a single copy of the set, but replicating each structure 34 times brings the bound back to within twice its ideal value. | Fabrication consistency is the practical limit: under realistic local variation (0.3 nm, 0.3° and 0.1 nm in width, angle and thickness), one copy gives 4.4°, and 34 or 61 copies per structure return the bound to twice or 1.5 times its ideal value. (adds the fourth finding, the variation levels and the 1.5× case required by the pairing rule) |
| A9 | We state the requirements a test chip must meet. | Offsets between structure types must be known independently. (vague sentence replaced by the systematic-offset clause) |

Keywords: "process monitoring" replaced by "fabrication variation" (8 keywords, the maximum).

## Introduction, first four paragraphs (`sections/introduction.tex`)

| # | Before (yours) | After |
|---|---|---|
| I1 | …waveguides a few hundred nanometres wide… | …nanometers wide… (spelling only) |
| I2 | …a nanometre-scale change… hundreds of picometres… | …nanometer-scale… picometers… (spelling only) |
| I3 | …fractions of a nanometre within a chip and by nanometres between chips… | …nanometer… nanometers… (spelling only) |
| I4 | …one can work backwards to the width and thickness… | …work backward… (US usage) |
| I5 | Dry etching rarely produces vertical walls, and the tilt of a wall changes how the mode is confined, affects polarization coupling in tapers and rotators, and is measured today only by slower physical methods such as… | Dry etching rarely produces vertical walls, and the tilt of a wall changes how the mode is confined and affects polarization coupling in tapers and rotators. It is measured today only by slower physical methods such as… (split: the three-part list mixed the tilt's effects with how it is measured) |
| I6 | We found that this assumption could potentially be costly. | This assumption has a real cost. (as requested) |
| I7 | As modulators and grating couplers are usually rib devices while routing uses strips, this mismatch affects most practical photonic circuits. | Because modulators and grating couplers… (unambiguous causal "because") |
| I8 | We first aim to find the answer through geometric observation. | The answer starts from a geometric observation. (as requested; double space removed) |
| I9 | Thus, no number of strips, widths, polarizations or readouts can tell the two apart. | Thus, to first order, no number of strips… (strip result always stated to first order) |
| I10 | This is a computational study: all results come from… | This is a computational study of test-structure design and identifiability: all results come from… (framing) |

## Theory (`sections/theory.tex`, your noise-model edit)

| # | Before (yours) | After |
|---|---|---|
| T1 | Three assumptions in this model deserve note. | The model rests on three assumptions. (filler phrasing) |

Equation `eq:noise` and Table `tab:noise` are unchanged. Subsection heading "Measurement model and Cramér–Rao
bound" → "Measurement model and CRLB" (CRLB is now defined once, in the related work). The two 0.1 pm entries of
Table I (1.07e-4, 1.11e-4) were not in the audit pool; the values were already in
`results/montecarlo/noise_sourced/data/noise_sourced.json`, so `src/make_headline_numbers.py` now registers them
(commit `1a8d182`) and the audit traces them.

## Related work (`sections/introduction.tex`)

- Each subsection cut to 3–5 sentences. Kept: Xing 0.37/0.26 nm, Selvaraja 0.6/2 nm, the NRC "often not satisfied"
  quote, "none extracts the sidewall angle", spatially correlated and layout-dependent variation, what physical
  metrology can and cannot do, and a closing line that prior Fisher-information design chooses how to measure a given
  structure, not which structures to measure.
- Removed: the 44-site detail and index-range remark for Xing (44 sites stays in Results), the roughness sentence
  (Morichetti, Biberman: no other claim relied on them), the ring-basics sentence (Bogaerts 2012 and Chrostowski 2015
  remain cited in the introduction), the design-flow clause (Bogaerts 2018 remains cited in the introduction).
- No number now appears in both the introduction's motivation and the related work.

## Contribution list

- Bullets now open with the four findings in order (strips blind; one rib insufficient; two widths restore
  identifiability; fabrication consistency is the practical limit).
- 0.393° → 0.39°, stated with its conditions (shared process parameters, 1 pm), and the fourth bullet pairs it with
  4.4° for one copy and 34 / 61 copies for 2× / 1.5×.
- One-rib bullet now states the four required numbers (unidentifiable; 25.2°; 5.0° with depth known to 0.01 nm;
  1.25° with a 1° angle link) at stage C, 1 pm, 70 nm slab. The old claim "a known etch depth does not change this"
  was removed: a depth known to 0.01 nm gives a finite 5.0°.
- "Cramér–Rao bounds" → "CRLBs".

## Discussion (`sections/discussion.tex`)

- Rewritten to cut repetition with Results: removed the second statements of 841 pm / ±32 pm / 8.01 nm, the Xing
  site statistics, 3.38°, 6.87°, 982 pm, the 10 pm reference case and the best-set paragraph (the best set now stays
  one Results paragraph plus one table row).
- New "What it would take": the two-width ring set (five strip TE widths, 300 and 500 nm ribs on a 50 nm slab), 1 pm
  readout against an absolute reference (H13C14N gas cell, NIST SRM 2519a), stable temperature, about 34 copies per
  structure in interleaved or mirrored cells, rib-to-strip offset known to about 1 nm and rib-to-rib offset to a few
  hundredths of a nanometer, and a fabricated validation chip with SEM/AFM ground truth, e.g. from an MPW run.
- "Next steps" folded into "What it would take" and a short "Open questions".
- Limitations reorganized into two paragraphs and now list every required item (see Part 3).

## Conclusion (`sections/conclusion.tex`)

Rewritten, about 150 words: opens with what the results mean for a test-chip designer, states the four findings,
ends with the open experimental question. No sentence repeats the abstract; no new claims.

## Results, Methods, Appendix

- Results: slab wording; calibration sentence adds the rings-only 1.08° and the gas-cell citation; one-rib 5.03° →
  5.0°; prediction values 0.457/0.773/0.458 pm → 0.46/0.77/0.46 pm; "measures the process, not each device"; the
  0.3° local angle spread marked as assumed; the main-text reference to Fig. 8 replaced by a reference to Appendix D
  so figures are cited in numbering order.
- Methods: 0.614° → 0.61°.
- Appendix: Fig. 8 caption states that the one-rib spread is capped by the fit box; the two-width 0.39° carries its
  conditions; US spelling (centers, neighboring, favors, gray).

## Whole paper

- US spelling: nanometre(s), picometres, labelled, centres, neighbouring, favours, grey → US forms.
- Removed the one filler phrase found ("deserve note"); no delve/crucial/pivotal/leverage/utilize/robust/novel/
  landscape/notably/importantly/furthermore/moreover/"worth noting"/"not only"/"potentially" remain.
- Added "Data and Code Availability" before the references, with a `\todo` for the public URL.
- `refs.bib`: 7 uncited entries removed (biberman2012, fallahkhair2008, farjadpour2006, koshiba1992, kottke2008,
  morichetti2010, padmaraju2014). `src/make_literature.py` now writes only cited entries; `LITERATURE.md` keeps all.
- Jiao & Pikus: the IntechOpen page (checked 2026-12-07) still shows the book as "Advanced Optoelectronics and
  Photonic Technologies - Fundamentals, Devices, and Emerging Applications [Working Title]" (chapter published
  26 Aug 2025, editors D. G. Popescu and M. S. Nazir). Kept as is.
- All `\todo` placeholders in `main.tex` kept.

## Figures (styling only, data unchanged)

- Figure widths set to the IEEE column (3.48 in) and text (7.12 in) widths, which removed all overfull boxes (the
  figures were 1–1.5 pt too wide).
- Fonts: axis labels 8.5 pt, ticks, legends and annotations 8 pt (previously 6.5–7.5 pt), panel letters 8.5 pt.
- Fixed overlaps: Fig. 2 legend over the strip label (moved to lower left); Fig. 3 "unidentifiable" over the markers
  (moved above them in a taller band, now "unidentifiable (singular Fisher matrix)"); Fig. 4(b) label over the
  histogram and past the axis edge.
- Checked at final size and in grayscale: Okabe-Ito/cividis palettes; series also differ by marker or line style;
  every axis has a quantity and unit (normalized or count axes say so).

---

## Part 3 carry-over checklist

### Framing and claims

| Item | Status |
|---|---|
| Computational test-structure design and identifiability study everywhere (abstract, intro, discussion, conclusion) | FIXED (intro now says so in those words; abstract "we find" from simulations; discussion "What it would take"; conclusion "simulations indicate") |
| Four findings are the spine, in order | FIXED (abstract and contributions now state all four in order; conclusion OK) |
| Two-width set is the headline; 0.39° always with its conditions and, in abstract/contributions/conclusion, paired with 4.4° and 34/61 copies | FIXED (abstract gained 61 / 1.5× and the levels; conditions added to the two Discussion mentions and the Appendix D mention) |
| Best set of eight: one paragraph + one table row, CRLB 0.14°, femwell fits 0.21°, not the proposal | FIXED (removed its second paragraph from the Discussion). Note: the text attributes the bound's sensitivity to the 300 nm rib derivatives and says the femwell-fit gap is *not* explained by that rib's data error, which is what Appendix D shows; I did not strengthen this into "the gap is due to derivative accuracy" |
| Proposal ring-only (MZI ~1%); two-width bound consistent | OK for the headline (0.39° is both 0.393° rings-only and 0.389° ring+MZI). See "unresolved" for 34/61 and 1.07° |
| Random vs systematic offsets distinguished; rib-to-strip ~1 nm, rib-to-rib hundredths of nm | OK |
| Spatial correlation can raise or lower copy count; lengths assumed | OK |
| Resonance prediction: 0.46/0.77 pm ideal; process mean 56.5 pm with 34 copies vs 735 pm per device; "measures the process, not each device"; 0.3° angle spread assumed | FIXED (phrase and assumed-spread note added; values rounded). The requested "~57 pm" would be a rounding mismatch (value 56.495 pm rounds to 56), so the text keeps 56.5 pm |
| One-rib result: stage C, 1 pm, 70 nm; unidentifiable; 25.2°; 5.0°; 1.25°; never "rescue" | FIXED (contribution bullet; Results 5.03° → 5.0°). No "rescue" anywhere |
| Slab: "50 nm is the best of the slabs simulated (30–150 nm)" | FIXED |
| Calibration: 0.39° → 1.07° unknown offset; absolute reference restores it, gas-cell source cited | FIXED (Results now cites NIST SRM 2519a and gives the rings-only 1.08°) |
| 0.1 pm labeled best case, ~1.25 mK | OK (Theory) |

### Methods and honesty

| Item | Status |
|---|---|
| EMpy lesson split: EMpy derivatives differ (median 4.7–14%) and fail step checks; separately raw femwell scatter fakes strip information (0.61° vs unidentifiable) | FIXED (0.614° → 0.61°); split already correct |
| Validation reported (mesh r12/r8, domain, step pass counts, fixed mesh, femwell–EMpy n_eff, closed-form R); no unsourced 2.44–2.45 strip value | OK |
| Monte Carlo two-width ~1.04×; valley caption notes box cap | FIXED (Fig. 8 caption) |
| Noise values DERIVED, n_eff noise ~4× below Xing, linear scaling | OK (your Table I and text) |
| Oxide-clad assumption stated; air cladding only a limitation | OK |
| Limitations list complete | FIXED (added footing, pivot location, derived noise model, assumed local-variation levels, shared-parameter/co-location assumption) |
| Appendices A–D referenced from main text with a short summary; main text stands alone | OK (A: Structures; B: Results/slab paragraph; C: Results/replication; D: Methods and Results) |

---

## Unresolved / for your decision

1. **34 / 61 copies and 1.07° are ring-and-MZI values.** The rings-only equivalents are 33 / 59 copies (Table IV,
   in parentheses) and 1.08°. You asked for both "34 / 61" and "1.07°" and for ring-only consistency. I kept 34 / 61
   and 1.07° as you wrote them, and the Results text gives 1.08° for rings alone. If you want strict ring-only
   numbers in the abstract, contributions and conclusion, they become 33 / 59.
2. **"~57 pm"** not used (see above); 56.5 pm is kept.
3. **Jiao & Pikus** book title is still a working title on the publisher page.
