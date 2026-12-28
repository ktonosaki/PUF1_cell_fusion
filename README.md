# PUF1 cell fusion figure archive

This repository contains source data and analysis scripts for the study of PUF1-mediated non-gametic cell fusion in Arabidopsis.

## Structure

```
fig1/ … figS6/
  README.md
  data/
  scripts/
  plots/
  results/
scripts/
requirements.txt
run_all.py
verify.py
SOURCE_DATA_INDEX.csv
```

Each figure has its own directory for data, scripts, plots and results. Common functions are stored in `scripts/`.

## Reproduction

```sh
python -m pip install -r requirements.txt
python run_all.py
```

Individual panels can be reproduced with their respective scripts, e.g. `python fig6/scripts/fig6h.py`.
