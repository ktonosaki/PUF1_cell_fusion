#!/usr/bin/env python3
"""Rebuild the archived statistics and plots without modifying any originals."""
import argparse
import importlib.util
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'scripts'))
from analysis import analyze
def load_renderer(panel, folder):
    script = folder / 'scripts' / f'{panel}.py'
    spec = importlib.util.spec_from_file_location(f'_puf1_{panel}', script)
    if spec is None or spec.loader is None:
        raise ImportError(f'Unable to load {script}')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.render

def summarize_bar(panel, tables):
    lines=tables['line_means']
    group,metric=('construct','mean_pistil_percent') if panel=='fig6h' else ('analysis_group','mean_percent')
    out=lines.groupby(group,sort=False)[metric].agg(n_lines='size',mean_percent='mean',sd_percent='std').reset_index().rename(columns={group:'construct'})
    out.insert(0,'panel',panel)
    assert out.n_lines.eq(3).all()
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('panels',nargs='*',help='Optional figure or panel IDs, e.g. fig6 fig2d figS5e')
    parser.add_argument('--out',type=Path,default=ROOT/'reproduced')
    args = parser.parse_args(argv)
    files = {f.stem:f for f in ROOT.glob('fig*/data/*.csv')
             if not f.name.endswith(('_comparisons.csv','_line_map.csv'))}
    requested = []
    for item in args.panels or sorted(files):
        if item in files:
            requested.append(item)
        else:
            members = sorted(k for k, f in files.items() if f.parents[1].name == item)
            if not members:
                parser.error(f'Unknown figure or panel: {item}')
            requested.extend(members)
    for panel in dict.fromkeys(requested):
        if panel not in files:
            parser.error(f'Unknown panel: {panel}')
        data = files[panel]
        folder = data.parents[1]
        out = args.out.resolve()/folder.name
        if out.resolve() == folder.resolve():
            parser.error('Output must be separate from the archived figure folders')
        tables = analyze(panel,folder)
        if panel in ('fig6b','fig6c','fig6e','fig6h'):
            tables['bar_summary'] = summarize_bar(panel,tables)
        for kind in ['results','plots']:
            (out/kind).mkdir(parents=True,exist_ok=True)
        for label,t in tables.items():
            t.to_csv(out/'results'/f'{panel}_{label}.csv',index=False)
        load_renderer(panel,folder)(panel,data,tables,out/'plots'/f'{panel}.pdf')
        print(panel)


if __name__=='__main__':
    main()
