#!/usr/bin/env python3
"""Statistical analysis and figure generation for fig2c.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (add_axis, cross, dotset, figure, mark, np, pd, plt)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=410,450;f=figure(w,h,letter);a=add_axis(f,w,h,(108,55,394,270),ylabel='SE fusion defect (%)')
    labels=[cross('WT','WT'),cross('WT','mut'),cross('mut','WT'),cross('mut','mut')]
    dotset(a,d,gs,np.arange(4),labels,55,8.5)
    for x,r,y in zip(range(4),tables['summary'].itertuples(),[32,58,60,83]):mark(a,x,y,r.figure_letter)
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['fig2c', *sys.argv[1:]])
