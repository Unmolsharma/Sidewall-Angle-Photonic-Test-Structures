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
10. **Repository.** The code for this version is on `main`, tag `arxiv-v1`. If you change the paper before posting, move on to a new tag. The repository opens
    without a login (checked 2026-12-25).
11. **Shahwar et al. 2024** is now cited in the design advice. The sentence it supports is in its section on geometry-induced birefringence:
    a sidewall angle above 85° "is generally required for less demanding fabrication requirements". Check that you agree with our use of it.
12. **−711 pm** (introduction and discussion) is the earlier value −710.8; the newer solves give −710.5, which rounds to −710. Harmless, but
    decide if you want to change it.
13. **Check the numbers.** `CODE_GUIDE.md` explains each script and gives a check for it, some with a calculator only.
