"""Compare reproduced tables and rendered pages with the archived outputs."""
import argparse
from pathlib import Path
import fitz
import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

ROOT = Path(__file__).resolve().parent


def verify(reproduced):
    raw = pd.read_csv(ROOT/'figS4/source/figS4b_seed_areas.csv')
    seed_means = raw.groupby(['group','tube']).area_mm2.agg(seed_count='size',area='mean').reset_index()
    tube = pd.read_csv(ROOT/'figS4/data/figS4b.csv')
    assert len(raw) == 9244 and len(seed_means) == 27
    assert_frame_equal(tube.sort_values(['group','tube']).reset_index(drop=True),seed_means.sort_values(['group','tube']).reset_index(drop=True),check_exact=False,atol=1e-12,rtol=1e-10)
    total = 0
    tables = sorted(ROOT.glob('fig*/results/*.csv'))
    plots = sorted(ROOT.glob('fig*/plots/*.pdf'))
    assert len(tables) == 42 and len(plots) == 16
    for path in tables:
        other = reproduced/path.relative_to(ROOT)
        a,b = pd.read_csv(path),pd.read_csv(other)
        assert_frame_equal(a,b,check_exact=False,check_dtype=False,atol=1e-10,rtol=1e-8)
        if path.name.endswith('_pvalues.csv'):
            total += len(a)
    assert total == 84
    for path in plots:
        with fitz.open(path) as a, fitz.open(reproduced/path.relative_to(ROOT)) as b:
            assert len(a)==len(b)==1
            assert a.embfile_count()==b.embfile_count()==0
            assert np.allclose(list(a[0].rect),list(b[0].rect),atol=.01)
            assert a[0].get_text()==b[0].get_text(),path.name
            assert a[0].get_pixmap().samples==b[0].get_pixmap().samples,path.name
    print(f'Passed: {len(tables)} result tables, {total} comparisons, {len(plots)} PDFs')


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=ROOT/'reproduced')
    verify(p.parse_args().out)
