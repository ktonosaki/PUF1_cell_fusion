# Fig. 2

Source data, statistical analyses and vector plots for the quantitative panels.

## Panels

| Panel | Measurement | Statistical analysis |
| --- | --- | --- |
| Fig. 2b | Normally developing seeds | Welch |
| Fig. 2c | SE fusion defect | Welch: all 6 pairs; Holm |
| Fig. 2d | 0, 1, 2 pollen tubes | Welch: 11 planned; Holm |

## Reproduction

From the repository root:

```sh
python fig2/scripts/fig2b.py
python fig2/scripts/fig2c.py
python fig2/scripts/fig2d.py
```

For all panels in this figure:

`python run_all.py fig2`

The scripts write the recreated plots and statistics under `reproduced/fig2/`. Original data are not modified.

## Files

- **Fig. 2b**: [`fig2b.csv`](data/fig2b.csv), [`fig2b.py`](scripts/fig2b.py), [`fig2b.pdf`](plots/fig2b.pdf), [`fig2b_pvalues.csv`](results/fig2b_pvalues.csv), [`fig2b_summary.csv`](results/fig2b_summary.csv)
- **Fig. 2c**: [`fig2c.csv`](data/fig2c.csv), [`fig2c.py`](scripts/fig2c.py), [`fig2c.pdf`](plots/fig2c.pdf), [`fig2c_pvalues.csv`](results/fig2c_pvalues.csv), [`fig2c_summary.csv`](results/fig2c_summary.csv)
- **Fig. 2d**: [`fig2d.csv`](data/fig2d.csv), [`fig2d.py`](scripts/fig2d.py), [`fig2d.pdf`](plots/fig2d.pdf), [`fig2d_pvalues.csv`](results/fig2d_pvalues.csv), [`fig2d_summary.csv`](results/fig2d_summary.csv)
