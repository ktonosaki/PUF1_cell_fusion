# Fig. 1

Source data, statistical analyses and vector plots for the quantitative panels.

## Panels

| Panel | Measurement | Statistical analysis |
| --- | --- | --- |
| Fig. 1c | SE fusion defect | Welch: all 10 pairs; Holm |
| Fig. 1d | SE fusion defect | Welch: 10 vs WT; Holm |

## Reproduction

From the repository root:

```sh
python fig1/scripts/fig1c.py
python fig1/scripts/fig1d.py
```

For all panels in this figure:

`python run_all.py fig1`

The scripts write the recreated plots and statistics under `reproduced/fig1/`. Original data are not modified.

## Files

- **Fig. 1c**: [`fig1c.csv`](data/fig1c.csv), [`fig1c.py`](scripts/fig1c.py), [`fig1c.pdf`](plots/fig1c.pdf), [`fig1c_pvalues.csv`](results/fig1c_pvalues.csv), [`fig1c_summary.csv`](results/fig1c_summary.csv)
- **Fig. 1d**: [`fig1d.csv`](data/fig1d.csv), [`fig1d.py`](scripts/fig1d.py), [`fig1d.pdf`](plots/fig1d.pdf), [`fig1d_pvalues.csv`](results/fig1d_pvalues.csv), [`fig1d_summary.csv`](results/fig1d_summary.csv)
