# Before submission: what only you can do

1. **Read the whole paper once.** The claim, the structure and most of the text are new. `CHANGES.md` lists what moved and what was cut.
2. **David's sign-off** on the new claim, and on his affiliation line and e-mail.
3. **Zhang et al. 2024.** The statements about it (racetrack lengths, 75.6°, 0.8° from STEM, no uncertainty, sidewall angles of 75 to
   85° in their fabrication data, index error of about 1.4e-3) rest on your reading of the full text. Check each once more against
   the article. It does not state the polarization; our Appendix D assumes TE and says so.
4. **Assumed inputs.** The local variation (0.3 nm, 0.1 nm, 0.3°), the 2 nm wall-shape priors and the trends are assumptions. If you
   have measured values, rerun `src/final_checks_analysis.py` with them.
5. **Funding line,** if any (first footnote or acknowledgment).
6. **Venue.** IEEEtran journal format. Replace "Preprint, December 2026." as the venue asks, and check its page limit and its rule on
   appendices.
7. **Janz et al.** is cited as arXiv v1, where the quoted values were read; the published version is Optics Express 32(1), 551.
8. **Merge.** The rewrite is on the branch `tilt-rewrite`, not merged to `main`.
