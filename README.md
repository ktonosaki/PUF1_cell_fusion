# PUF1 figure source data and analysis code

Quantitative panels in the integrated manuscript dated 26 December 2026. See `SOURCE_DATA_INDEX.csv` for the panel-by-panel file mapping and analysis units. The source CSVs are analysis-ready data; original laboratory workbooks and microscopy files are not included.

Each figure folder contains its own `README.md`, `data/` (input CSVs, comparison plans and line maps), `results/` (summary tables, tests and line means), `scripts/` (one analysis and plotting entry point per panel) and `plots/` (standalone vector PDF). The root `scripts/` contains only shared statistical and plotting helpers; figure-specific plot design is in each figure folder.

## Directory structure

```text
fig1/ … figS6/
  README.md
  data/
  scripts/
  plots/
  results/
scripts/           shared analysis and plotting utilities
SOURCE_DATA_INDEX.csv
run_all.py         optional batch execution
verify.py
requirements.txt
```

## Reproduction

```sh
python -m pip install -r requirements.txt
python run_all.py
python verify.py
```

The tested environment uses the pinned versions in requirements.txt (including Matplotlib for vector plots). Outputs are regenerated under `reproduced/`; the archived tables and PDFs are not overwritten. To reproduce one panel directly, run e.g. `python fig6/scripts/fig6h.py`. To reproduce one figure or multiple panels, run e.g. `python run_all.py fig6` or `python run_all.py fig5b fig6h`. All scripts locate inputs relative to the repository root; outputs are written to `reproduced/` without modifying the distributed results. Every script is linked in `SOURCE_DATA_INDEX.csv`.

## Statistical analysis and plot conventions

- All unpaired tests are two-sided Welch t-tests. P-values are corrected by Holm within each pre-specified comparison family, as listed in the data comparison plans, except single contrasts. Letters indicate detected pairwise differences, stars denote adjusted P < .05, .01 or .001; n.s. is not significant.
- Fig. 4e and Fig. 6b, c, e and h: means of per-pistil or per-silique percentages within each independent line; three independent lines per construct. Fig. 6 bars and error bars are the mean and sample SD of the three line means, which are also shown as dots. The exact two-sided line-label permutation test has 20 allocations and is a sensitivity test (minimum P=.10, not a confirmation of Welch significance). Fig. 4e shows individual pistils, but the test uses line means.
- Fig. 5b: six paired pistils; two-sided paired t-test of the percentages calculated separately among Aniline Blue-positive and -negative mNG-positive ovules (4/54 vs 72/78 pooled). The paired exact sensitivity test is also recorded. The two percentages within a pistil are matched; six pistils are not necessarily six plants.
- Supplementary Fig. 4b: one mean seed area per tube, corresponding to one plant; eight comparisons against WT. Supplementary Fig. 5e: 22 displayed pistil-level contrasts and two construct-level independent-line contrasts, adjusted together (24); the absent line 5 of pPUF1:mNG-PUF1 is omitted, with other original IDs retained. Supplementary Figs. 2a and 6b are descriptive only.
- Dot plots other than Fig. 6b,c,e,h show the median and interquartile range. Single planned contrasts retain unadjusted P-values; P-values are not adjusted across distinct endpoints.
- All percentage inputs use a 0–100 scale. In some datasets counts are reconstructed from percentages and denominators, identified as such in the data/results. Pooled counts are descriptive. The P-value tables separately identify `p_raw`, `p_adjusted`, test units, test statistic, degrees of freedom, unadjusted confidence interval and the exact sensitivity result where calculated.

## Panel numbering

The paired callose comparison previously archived as Supplementary Fig. 8b is now main Fig. 5b. Old main 5b/c/e are now 6b/c/e. The old quantitative 6g is now 6h; microscopy 6g is not a quantitative source-data panel. The missing-line correction belongs to Supplementary Fig. 5e, not old main Fig. 5e.

Fig. 6h and Supplementary Fig. 2a use the updated 22 December 2026 collaborator workbook. Other inputs and primary statistical tests are unchanged.

This is the quantitative analysis package, not the complete manuscript Source Data for image panels, whole-genome resequencing or movies.

## Source verification

All 16 quantitative panel inputs were checked against the revised 22 December workbook. For Supplementary Fig. 4b, the 9,244 individual seed areas (mm², as specified in the manuscript) are provided in `figS4/source/figS4b_seed_areas.csv`. Their 27 per-tube means and counts reproduce the analysis-ready CSV exactly within floating-point precision. `verify.py` checks this relationship; the statistical unit remains the plant/tube, not the individual seed.

In the Fig. 4c source workbook, the CFP channel corresponds to central-cell mTFP1 as named in the manuscript; undetermined observations are included in the denominator. Historical comparison-plan status fields retain provenance labels; these do not change tests or plotted P-values. The revised manuscript confirms that each seed-size tube represents one plant and that areas are in mm². The 16 standalone quantitative graphs use the labels, genotype/construct names, superscripts, panel letters, line IDs, bracket labels and statistical annotation of the final assembled manuscript. The panel geometry and colours follow that assembly; font rendering may differ slightly. Composite microscopy images, scale bars and other non-quantitative panels are not generated by these scripts.
