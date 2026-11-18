PARC — JACS Au manuscript, Supporting Information and evidence
Fast Reaction Energetics and Pathway Ranking at Coupled-Cluster Accuracy
Last updated 15 November 2026

CONTENTS
main.tex, main.pdf          Main text (ACS achemso class, journal=jaaucr). References are in main.tex; there is no .bib file.
si.tex, si_*.tex, si.pdf    Supporting Information. si.tex is the entry point; the si_*.tex files hold figures, tables, training details and the experimental comparison (Section S12).
figures/                    Figures 1-5, SI figures and the TOC graphic as PDF.
figure_source_data/         Per-panel source data (CSV) for Figures 1-4 and the SI figures.
  main_figure_scripts/      Plotting scripts for Figures 1-4 and SI Figures S1-S7. They are copies of the working scripts and expect the scripts next to data/, source_data/ and inputs/ directories; paths in common.py must be adapted before rerunning.
  experimental/             Figure 5: experimental-rate comparison, selectivity application and GPU timings, with inputs, scripts, results and its own README.
evidence/                   Numerical audits, verification scripts and dated review notes.
build.sh                    Builds main.pdf and si.pdf with Tectonic or latexmk.

COMPILATION
Run ./build.sh in this directory. On Overleaf, set main.tex (or si.tex) as the main document.

DATA BASIS
Repository: https://github.com/AI4QC/PARC, branch Paper-new
Results: experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13/
The F12a results originate from commit cc4debbff6cc155843acd514f2ee66886c6a26cb (branch paper-cleanup) and are included unchanged on Paper-new.

Independent checks read 756,839 stored prediction rows, verified 331 overall MAE/RMSE/bias records, recomputed 22 ranking comparisons, and confirmed unique 11,916-reaction out-of-fold coverage for PARC and Uni-Mol2. Confidence intervals come from the archived bootstrap outputs; the bootstrap was not rerun. To repeat the audit, obtain results/predictions.csv.gz from the experiment directory and run:
  python evidence/recompute_checks.py /path/to/predictions.csv.gz
Dependencies: Python, pandas, numpy.

CURRENT STATE OF THE MANUSCRIPT
- Title changed on 14 November 2026 from "Ranking Competing Gas-Phase Reaction Pathways against Coupled-Cluster References".
- The experimental comparison uses four DFT functionals: B3LYP, BVP86, wB97X-D and wB97X-D3. M06-2X is not reported.
- The Diels-Alder selectivity in the main text uses a common solvent correction for both pathways (endo fraction 81.1% for PARC, 51.1% for B3LYP, experiment 79%). The fixed-geometry SMD estimate is in SI Section S12.3 only.
- Figure 2 has six panels (a-f). The former Scope and Limitations section was removed; its content is summarized in the Conclusions.
- Figures 1-5 and the SI figures were regenerated with panel labels at the top-left corner of each panel.

DATED NOTES
REVISION_NOTES.txt, UPDATE_20261114.md, UPDATE_FIG5_20261114.md and the files in evidence/ record earlier revisions. Where they disagree with this file (title, five DFT functionals, SMD selectivity in the main text, "figures unchanged"), this file is current. evidence/RESPONSE_AND_REVISION.md is a collaborator's revision plan written against an earlier draft; it was adopted in part.

AUTHOR CHECKS BEFORE SUBMISSION
1. Confirm author order, affiliations, corresponding emails, contributions, funding/acknowledgments, and competing-interest statement.
2. The common DFT subset was numerically audited; coordinate-by-coordinate and orbital-stability validation of all DFT inputs was not repeated.
3. Review small axis and legend text at final reproduction size, and check the TOC artwork and bibliographic metadata in the submission preview.
4. Deposit the repository to obtain a DOI and update the Data Availability statement and model access statement.
