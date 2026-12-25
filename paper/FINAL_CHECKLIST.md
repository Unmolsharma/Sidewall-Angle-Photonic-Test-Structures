# Before posting to arXiv: what only you can do

1. **Read the whole paper once.** The claim, the structure and most of the text are new. `CHANGES.md` lists what moved and what was cut.
2. **David's sign-off** on the new claim, and on his affiliation line and e-mail.
3. **Zhang et al. 2024.** The statements about it (racetrack lengths, 75.6°, 0.8° from STEM, no uncertainty, sidewall angles of 75 to
   85° in their fabrication data, index error of about 1.4e-3) rest on your reading of the full text. Check each once more against
   the article. It does not state the polarization; our Appendix D assumes TE and says so.
4. **Assumed inputs.** The local variation (0.3 nm, 0.1 nm, 0.3°), the 2 nm wall-shape priors and the trends are assumptions. If you
   have measured values, rerun `src/final_checks_analysis.py` with them.
5. **Funding line,** if any (first footnote or acknowledgment).
6. **Upload.** Use `paper_arxiv.zip` (main.tex, main.bbl, sections, figures; it compiles from an empty folder). Suggested category:
   physics.optics, cross-list physics.app-ph. Look at the PDF that arXiv builds before you submit.
7. **Metadata.** Title and authors as in the paper. Paste the abstract as plain text (replace the unit macros: "5 degrees", "1.9 degrees").
   Comments field: "10 pages, 6 figures".
8. **License.** Choose one on arXiv that still allows the journal you may submit to later.
9. **Endorsement.** A first submission in a category may need an endorser. Check this early.
10. **Repository.** The paper links to the GitHub repository. The code for this version is on `tilt-rewrite`; merge it or tag it before
    posting, so that readers find it.
11. **Shahwar et al. 2024** (npj Nanophotonics 1, 35) could not be opened and is not cited. If you read it and it says that angles above
    85 degrees are generally required, it can support the sentence on good processes in the design advice.
