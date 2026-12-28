# Supplementary Fig. 4

Source data, statistical analyses and vector plots for the quantitative panels.

## Panels

| Panel | Measurement | Statistical analysis |
| --- | --- | --- |
| Supplementary Fig. 4b | Mean seed area | Welch: 8 vs WT; Holm |

## Reproduction

From the repository root:

```sh
python figS4/scripts/figS4b.py
```

For all panels in this figure:

`python run_all.py figS4`

The scripts write the recreated plots and statistics under `reproduced/figS4/`. Original data are not modified.

## Files

- **Supplementary Fig. 4b**: [`figS4b.csv`](data/figS4b.csv), [`figS4b.py`](scripts/figS4b.py), [`figS4b.pdf`](plots/figS4b.pdf), [`figS4b_pvalues.csv`](results/figS4b_pvalues.csv), [`figS4b_summary.csv`](results/figS4b_summary.csv), [`figS4b_seed_areas.csv`](source/figS4b_seed_areas.csv)
