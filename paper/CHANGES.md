# Final editing pass: changes

Baseline: your Overleaf export, imported unchanged in commit `b495ecc` ("Import Overleaf edits"). The previous
version is kept in `paper/archive/v4/`, and the export itself in `paper/archive/v4_overleaf.zip`. No result, data
file or analysis code was changed. All values in the text trace to `results_final/` (provenance audit: 485 numbers,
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
`results_montecarlo/noise_sourced/data/noise_sourced.json`, so `src/make_headline_numbers.py` now registers them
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
