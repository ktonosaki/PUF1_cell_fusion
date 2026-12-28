# Fig. 6

Source data, statistical analyses and vector plots for the quantitative panels.

## Panels

| Panel | Measurement | Statistical analysis |
| --- | --- | --- |
| Fig. 6b | Pollen tube arrival | Welch |
| Fig. 6c | Polytubey | Welch |
| Fig. 6e | Aborted seeds | Welch |
| Fig. 6h | Pollen tube-derived plastid detection | Welch |

## Reproduction

From the repository root:

```sh
python fig6/scripts/fig6b.py
python fig6/scripts/fig6c.py
python fig6/scripts/fig6e.py
python fig6/scripts/fig6h.py
```

For all panels in this figure:

`python run_all.py fig6`

The scripts write the recreated plots and statistics under `reproduced/fig6/`. Original data are not modified.

## Files

- **Fig. 6b**: [`fig6b.csv`](data/fig6b.csv), [`fig6b.py`](scripts/fig6b.py), [`fig6b.pdf`](plots/fig6b.pdf), [`fig6b_pvalues.csv`](results/fig6b_pvalues.csv), [`fig6b_summary.csv`](results/fig6b_summary.csv), [`fig6b_line_means.csv`](results/fig6b_line_means.csv)
- **Fig. 6c**: [`fig6c.csv`](data/fig6c.csv), [`fig6c.py`](scripts/fig6c.py), [`fig6c.pdf`](plots/fig6c.pdf), [`fig6c_pvalues.csv`](results/fig6c_pvalues.csv), [`fig6c_summary.csv`](results/fig6c_summary.csv), [`fig6c_line_means.csv`](results/fig6c_line_means.csv)
- **Fig. 6e**: [`fig6e.csv`](data/fig6e.csv), [`fig6e.py`](scripts/fig6e.py), [`fig6e.pdf`](plots/fig6e.pdf), [`fig6e_pvalues.csv`](results/fig6e_pvalues.csv), [`fig6e_summary.csv`](results/fig6e_summary.csv), [`fig6e_line_means.csv`](results/fig6e_line_means.csv)
- **Fig. 6h**: [`fig6h.csv`](data/fig6h.csv), [`fig6h.py`](scripts/fig6h.py), [`fig6h.pdf`](plots/fig6h.pdf), [`fig6h_pvalues.csv`](results/fig6h_pvalues.csv), [`fig6h_summary.csv`](results/fig6h_summary.csv), [`fig6h_line_means.csv`](results/fig6h_line_means.csv)
