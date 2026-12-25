# Do the paper's main claims hold at realistic sidewall angles?

Results only; nothing in `paper/` was changed. Tables with every variant: `TABLES.md`. One row per number with its source: `HEADLINE_NUMBERS.md`.

## 1. Plain-language summary

**The strip result does not hold at realistic wall angles.** "Strips are blind to the sidewall angle" is true only for walls that are nominally vertical.
At every nominal tilt tested from 2 to 8 deg, a set of strip rings alone measures the angle, and does it better than the rib set the paper proposes.

- At 5 deg, ring readout, 1 pm: ten strips (TE and TM) bound the angle to **0.0295 deg**, five TE strips to 0.475 deg, the paper's two-width rib set to 0.219 deg.
- The independent solver's numbers are **confirmed**. Every bound agrees to within 2%, every n_eff ratio to within 0.002.
- It is not numerical noise. At 0 deg the same method returns ratios of 1 and only a 2.9 deg leftover "bound", about 100 times weaker than the 5 deg result. Mesh, domain, step size and
  remeshing move the TE+TM bound only between 0.029 and 0.033 deg, and the extra signal grows in proportion to the tilt, as symmetry requires.
- Nonlinear fits of femwell data reach the bound (0.98-0.99 times it, no failed fits).
- In the exhaustive search at 5 deg the best set of every size from 2 to 8 is strips only. A set with a rib does only as well as the best strip set with one structure fewer.
- The paper's one-rib claim fails too: any set containing the five TE strips already determines the angle, so one rib is neither the problem nor the cure.
- What survives: the two-width set still works (and improves with tilt), fabrication consistency is still the practical limit, and an ignored tilt still causes a resonance error of
  about 0.7 nm per degree in a rib (if both walls tilt).

**For the paper:** the title question is still good, but the main claim has to change. As written, the abstract, the first two contributions and the conclusion state something that a reader can
refute with one simulation at 5 deg.

**Why.** Turning a strip upside down shows that its index depends on the mid-height width and on the *square* of the angle. The slope with respect to the angle is therefore exactly zero
extra at 0 deg and grows in proportion to the tilt. The paper took every derivative at the one angle where the signal vanishes. TM modes carry most of the information, because
tilted walls break the up-down symmetry that keeps TM and TE modes apart.

## 2. Headline numbers at 0, 2, 3, 5 and 8 deg

Stage D, realistic priors, 1 pm, moved-node derivatives at step h, bounds in degrees, **ring only** unless stated. The strip relation is imposed only at 0 deg. "Paper" is the committed value
(remeshed derivatives); 0 deg is this study's moved-node value.

@@HEAD@@

Data: `data/strips.json`, `data/ribs.json`, `data/robust.json`, `data/search.json`, `data/predict.json`, `data/broadband.json`, `data/mc.json`, `data/stages.json`; paper values from
`results/final/HEADLINE_NUMBERS.md` and `results/review/data/feasibility.json`.

"Copies" use local variation of 0.3 nm, 0.3 deg and 0.1 nm in width, angle and thickness. Copies for "twice its own bound" are misleading across columns because the shared bound itself
drops; the rows for a fixed target are the fair comparison.

## 3. Test of the independent solver's numbers (a): confirmed

Data: `data/strips.json`.

@@CLAIM@@

n_eff ratio at 5 deg divided by 3.8401 nm/deg, widths 400 / 450 / 500 / 550 / 600 nm:

@@RATIO@@

Two points on reading the ratios. A common factor carries no angle information: at 5 deg the mid-height width moves 1.0077 times faster per degree than at 0 deg (a pure tangent effect), so a
ratio of 1.0077 for every strip would still be blind. The information is in the *spread* between widths, between TE and TM, and between n_eff and n_g.

### Noise floor at 0 deg

- Moved nodes: n_eff ratios are 0.9999-1.0010 and n_g ratios 0.9999-1.0086. The largest departures (TM 600 nm) shrink at half the step, so they are step-size error, not angle information.
- The leftover would give a false bound of 28.8 deg (TE) and 2.91 deg (TE+TM). Adding or subtracting this leftover from the 5 deg data moves the TE+TM bound only between 0.0293 and 0.0298 deg.
- Remeshing each geometry is much noisier: false bounds of 1.65 deg (TE) and 0.769 deg (TE+TM) at 0 deg. This is the same artefact as the finite strip bound the paper saw and removed. Removing it
  was right at 0 deg. It does not explain the 5 deg result.

### Independent check from the paper's own data

The curvature of n_eff at 0 deg, taken from the existing solves in `results/femwell/cache/`, predicts how fast the extra strip signal should grow with tilt. The prediction has the right sign for
nine of ten strips at 5 deg and mostly the right size (the 500 nm strips, TE and TM, sit near a zero crossing and agree poorly). The measured signal per degree of tilt is nearly constant from 1 to 8 deg. Data: `data/symmetry.json`, table T10.

## 4. Checks on the strip result (b)

Data: `data/strips.json`. Bounds in degrees at 5 deg, ring only.

@@CHECKS@@

- **600 nm strips.** They matter but are not essential: without them TE+TM gives 0.0609 deg instead of 0.0295.
- **TM / TE1 mixing.** The 600 nm TM mode (n_eff 1.818) is well separated from the next mode (1.640), and its TE fraction barely moves (0.041 at 0 deg, 0.044 at 5 deg). There is no mode crossing
  at 1550 nm; what helps is weak tilt-induced coupling. It does make the 600 nm TM strip the most sensitive one.
- **Priors.** The TE+TM result does not rest on them: 0.0302 deg with no priors at all (`data/stages.json`). TE only does (1.12 deg without priors).

### Extra check: different oxide indices above and below

Not requested, but the new claim depends on it: unequal buried-oxide and cladding indices also break the mirror symmetry and might imitate a tilt. Giving them separate unknowns
(nominally equal) leaves the TE+TM strip bound at 0.0297 deg even with no prior. TE strips and the two-width rib set do suffer. Data: `data/cladding.json`.

@@CLAD@@

## 5. Ribs (c, d)

Data: `data/ribs.json`, which also holds the full derivatives.

- R at 5 deg: 0.814 (300 nm) and 0.872 (500 nm) on the 50 nm slab; 0.738 and 0.789 on the 90 nm slab. Changes from 0 deg are 0.02 or less.
- One-rib bound: 0.475 deg at 5 deg, for either rib and either slab. That is just the TE-strip value; the rib adds nothing.
- Two-width bound at 5 deg: 0.219 deg (50 nm slab) and 0.316 deg (90 nm slab). Half step, double step, remeshing, finer mesh and larger domain keep the 50 nm value between 0.218 and 0.221.
- Wrongly keeping the strip relation at 5 deg would give 0.303 deg instead of 0.219, so part of the improvement comes from the strips.
- Every bound falls as the tilt grows. At 1 deg (strips only) TE+TM already gives 0.121 deg and TE 2.41 deg.

## 6. Set search at 5 deg (e)

Data: `data/search.json`. Pool: ten strips and ribs of 300, 400, 500 and 600 nm on one slab (50 or 90 nm). Ring only.

@@SEARCH@@

From size 3 up, the best set with a rib equals the best strips-only set with one structure fewer: the rib adds nothing. Three TM strips (400, 550 and 600 nm) already beat the two-width rib set by a factor of four.

## 7. Robustness (f, h)

Data: `data/robust.json`, `data/mc.json`. "Strips" is the best strips-only set of eight from section 6.

@@ROBUST@@

- **Fabrication consistency is still the limit.** With realistic local variation, one copy of the strip set gives 1.13 deg at 5 deg: better than 2.48 deg for the two-width set, but 37 times worse than its
  ideal bound. At 2 deg it is 2.57 against 3.79 deg.
- **Systematic width offsets.** The strip set tolerates smooth width-dependent offsets and a free TM-to-TE offset. It needs no rib-to-strip offset at all. A free offset per structure still ruins it (0.948 deg).
- **Two-width set.** The free rib-to-strip offset that made the angle unidentifiable at 0 deg now costs a factor of about two (0.473 deg), because the strips carry angle information themselves.
- **Calibration offset.** An unknown common offset costs the strip set nothing and roughly doubles the two-width bound.
- **Unknown circumference.** Errors of 10 pm per ring raise the strip set to 0.118 deg and the two-width set to 0.372 deg. The strip set keeps its lead at 50 pm, but by a factor of two only.
  At 0 deg the strip set has no bound (infinite) for any ring error.

Monte Carlo at 5 deg, ring only, 20 truths with 100 noise draws each:

@@MC@@

## 8. Broadband readout (g)

Data: `data/broadband.json`. All resonances in 1500-1600 nm (14 to 18 per ring) located to 1 pm, with offset, slope and curvature of both material indices unknown.

@@BB@@

- Two-width set at 0 deg: 0.0257 deg, matching the independent solver (about 0.03 deg).
- One rib at 0 deg: 3.92 deg (50 nm slab) and 4.45 deg (90 nm slab), **not** the reported 6 deg. The 50 nm value is stable at half step (3.91) and on the finer mesh (3.92), so the gap probably comes from
  different slab, dispersion or prior choices, which we do not know. The conclusion is the same: one rib is of little use near vertical walls.
- At 5 deg, TE+TM strips reach 0.0068 deg, against 0.0211 deg for the two-width set. TE strips alone reach 0.266 deg, and one rib again adds nothing.
- Broadband readout does not rescue strips at 0 deg: the bound stays infinite with the strip relation imposed.
- These gains assume every ring's circumference is known. With an independent 10 pm error per ring the two-width set at 5 deg goes back up to 0.0955 deg and the TE+TM strips to 0.0258 deg.

## 9. The 711 pm figure (i)

Data: `data/predict.json`. The paper's number assumes that **the strip and rib walls both tilt** by 1 deg. Rib ring of 500 nm on a 90 nm slab, predicted minus true, width-only fit of five TE strip rings, in pm per degree:

@@PRED@@

The paper elsewhere treats the two angles as independent because the etches are separate. If only the strips tilt, the error is almost twice as large (-1333 pm); if only the rib tilts, it is +623 pm. The text should
say which case it means. At a tilted nominal wall the strip fit is also no longer "silent": the misfit is chi-squared 832 at 5 deg for a width-only fit of five TE rings, against zero at 0 deg.

## 10. Slab sweep at 5 deg (j)

Data: `data/slabs.json`. Two-width bound, ring only:

@@SLAB@@

The 50 nm optimum does not survive: at 5 deg the bound falls steadily toward thin slabs, to 0.198 deg at 30 nm. With all ten strips included, the slab makes no difference.

## 11. Verdict on the paper's text (suggestions only, not applied)

**Abstract**

| Quoted claim | Verdict | Suggested wording |
|---|---|---|
| "in an oxide-clad strip, mirror symmetry makes a wall tilt equivalent, to first order, to a width change, so no set of strip structures can determine the angle" | **Fails** above about 1 deg | "in an oxide-clad strip with vertical walls, mirror symmetry makes a small wall tilt equivalent to a width change. The degeneracy is special to vertical walls: at a nominal tilt of 5 deg, TE and TM strip rings alone bound the angle to 0.030 deg." |
| "An unmeasured 1 deg tilt is absorbed silently into the fitted width, yet shifts the predicted resonance of a rib device on the same chip by about 711 pm" | **Limit** | "If strip and rib walls both tilt by 1 deg and the fit holds the angle fixed, the predicted rib resonance is wrong by about 0.7 nm." Drop "silently" or restrict it to vertical nominal walls. |
| "a single rib cannot recover the angle ... two widths of the same rib can" | **First half fails** at a tilt | "Near vertical walls a single rib does not help, but two rib widths do." |
| "strip rings plus two rib widths bound the angle to 0.39 deg" | **Limit** to vertical walls | "0.39 deg about vertical walls and 0.22 deg about 5 deg." |
| "one copy gives 4.4 deg, and 34 or 61 copies per structure return the bound to twice or 1.5 times its ideal value" | **Limit** to vertical walls | "one copy gives 4.5 deg about vertical walls; about 5 deg it gives 2.5 deg for the rib set and 1.1 deg for the strip set." |
| "Offsets between structure types must be known independently" | **Limit** | Needed only for the rib set near vertical walls. |

**Contributions**

| Quoted claim | Verdict | Suggested wording |
|---|---|---|
| "Strips are blind. To first order, oxide-clad strips cannot separate the sidewall angle from the width" | **Fails** | "Strips are blind only at vertical walls. Symmetry makes n_eff even in the angle, so the angle signal grows in proportion to the nominal tilt." |
| "Mode solutions confirm this" | **Limit** | They confirm it at 0 deg only. |
| "One rib is insufficient. A rib from a separate etch leaves the angle unidentifiable" | **Fails** at a tilt | "About vertical walls, one rib from a separate etch is insufficient." The 25.2 deg value also applies there only; at 5 deg the set gives 0.475 deg. |
| "Two widths restore identifiability ... 0.39 deg" | **Limit** | Holds at every angle tested, but strips with TM do better from 2 deg up. |
| "Fabrication consistency is the practical limit" | **Holds** | Update the numbers. "offsets of the ribs relative to the strips ... must be known independently" applies to vertical walls. |

**Conclusion**

| Quoted claim | Verdict | Suggested wording |
|---|---|---|
| "strip monitors alone cannot deliver the sidewall angle, that rib rings of two widths can" | **Fails** | "strip monitors in TE and TM can deliver the sidewall angle when the walls have a real tilt, and need no rib etch; TE strips alone are much weaker." |
| "To first order, oxide-clad strips are blind to the angle, because mirror symmetry turns a tilt into a width change" | **Fails** as a general statement | Add "about vertical walls". |
| "A single rib from a separate etch is insufficient ... A second rib width restores identifiability" | **Limit** to vertical walls | As above. |
| "Whether a real process keeps its rib-to-strip and rib-to-rib offsets small enough is the open experimental question" | **Limit** | "Whether neighbouring strips of different width share width, thickness and angle closely enough is the open experimental question." |

The same limits apply to the theory section ("no set of strips determines theta"), the summary table (infinite strips-only row), the methods section that imposes the strip relation, Figs. 1 to 3, the slab optimum,
and the design advice in the discussion. The derivation itself is correct where it is made, at vertical walls; "exact" must not be carried over to a tilted wall.

## 12. What the new main claim should be

> The sidewall angle of an oxide-clad strip is hidden from optical test structures only when the walls are vertical. Mirror symmetry makes the mode index an even function of the angle, so at the tilts real etches
> produce (2 to 8 deg), strip rings read in both TE and TM determine the angle without any rib: 0.064 deg at 2 deg and 0.030 deg at 5 deg for 1 pm resonances and shared process parameters. Local
> fabrication variation, not readout, sets the practical limit: about 2.6 deg and 1.1 deg for one copy.

Limits that belong next to it:

- **Close to vertical it fails.** Strips measure the square of the angle, so TE+TM strips cannot tell a tilt below about 0.5 deg from zero at one sigma (TE only: about 2.2 deg). The two-width rib set is still the
  structure to use there. These thresholds are derived from the linear bounds (`data/strips.json`, `small_angle`), not from fits.
- **The sign is invisible.** A strip leaning in and its upside-down twin leaning out have the same index (checked with direct solves at +5 and -5 deg: n_eff agrees to 5.2e-6 or better, `data/validation.json`).
  Prior knowledge that etched walls narrow upward settles this.
- **TM rings are needed.** TE strips alone are a factor of 16 worse at 5 deg.

## 13. Uncertain, failed or unfinished

- **Profile shape.** Walls are straight and corners sharp. Rounded corners, curved walls and footing also break the up-down symmetry and could imitate a tilt. This was not tested, and matters more for the new
  claim than for the old one. It should be checked before the claim is rewritten.
- The noise model gives TM rings the same 1 pm precision as TE rings. TM bend loss in a 100 um ring was not considered.
- The broadband one-rib bound at 0 deg differs from the independent solver's (section 8), and the cause is not known.
- The search pool had ribs on 50 and 90 nm slabs only, and the 400 and 600 nm ribs were solved at step h only. Below 5 deg and at 8 deg the search covered strips only.
- Half and double steps, remeshing, finer mesh and larger domain were run at 5 deg (partly at 0 deg), not at 1, 2, 3 and 8 deg.
- The paper's 0.1 pm case, layout gradients, spatial correlation and the 0.46 / 0.77 pm resonance predictions were not recomputed.
- Seven broadband cross-check solves ran out of memory, and two batches were stopped once because system memory was low. All were re-run successfully; no solve is missing and no main result was affected. All
  @@NSOLVE@@ solves are in `cache/solves.jsonl`.

Choices made where the request was open:

- Bounds are ring only unless stated, to match the independent solver; ring+MZI values are in `TABLES.md`.
- The eigenvalue problem uses femwell's own matrices with a faster factorization. It reproduces the paper's cached n_eff to 3e-13.
- Broadband dispersion: offset with the realistic prior, slope and curvature free.
- New numbers went into a new record (`HEADLINE_NUMBERS.md` and `audit/AUDIT.md` here), because existing files were not to be overwritten. `results/final/HEADLINE_NUMBERS.md` is unchanged.

## 14. Runtime

About 1.9 hours of wall time (02:06 to 04:00 on 2026-12-25), including analysis and this report; 7.3 worker-hours of mode solves with 1 to 6 workers. Data: `data/runtime.json`.

## 15. Reproduce

From `src/`, femwell environment: `nominal_tilt_batch.py <group>` (groups in the file; cached solves are skipped). Then, main environment: `nominal_tilt_strips.py`, `nominal_tilt_symmetry.py`,
`nominal_tilt_sets.py`, `nominal_tilt_broadband.py`, `nominal_tilt_mc.py design|fit`, `nominal_tilt_tables.py tables|report|headline|audit`. The text of this report is `report_template.md`; `report` fills in the tables.
