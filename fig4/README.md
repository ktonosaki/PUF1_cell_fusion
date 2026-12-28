# Fig. 4

Source data, statistical analyses and vector plots for the quantitative panels.

## Panels

| Panel | Measurement | Statistical analysis |
| --- | --- | --- |
| Fig. 4c | mTFP1 in central cell | Welch: 8 vs mutant; Holm |
| Fig. 4e | mNG in synergid cells | Welch |

## Reproduction

From the repository root:

```sh
python fig4/scripts/fig4c.py
python fig4/scripts/fig4e.py
```

For all panels in this figure:

`python run_all.py fig4`

The scripts write the recreated plots and statistics under `reproduced/fig4/`. Original data are not modified.

## Files

- **Fig. 4c**: [`fig4c.csv`](data/fig4c.csv), [`fig4c.py`](scripts/fig4c.py), [`fig4c.pdf`](plots/fig4c.pdf), [`fig4c_pvalues.csv`](results/fig4c_pvalues.csv), [`fig4c_summary.csv`](results/fig4c_summary.csv)
- **Fig. 4e**: [`fig4e.csv`](data/fig4e.csv), [`fig4e.py`](scripts/fig4e.py), [`fig4e.pdf`](plots/fig4e.pdf), [`fig4e_pvalues.csv`](results/fig4e_pvalues.csv), [`fig4e_summary.csv`](results/fig4e_summary.csv), [`fig4e_line_means.csv`](results/fig4e_line_means.csv)
