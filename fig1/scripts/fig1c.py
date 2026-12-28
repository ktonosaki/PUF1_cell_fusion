#!/usr/bin/env python3
"""Statistical analysis and figure generation for fig1c.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (SEF, add_axis, comp, dotset, figure, mark, np, pd, plt)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=310,390;f=figure(w,h,letter); a=add_axis(f,w,h,(73,42,293,222),ylabel='SE fusion defect (%)')
    pos=np.arange(5);dotset(a,d,gs,pos,['WT',SEF,comp(1),comp(2),comp(3)],90)
    for x,r,y in zip(pos,tables['summary'].itertuples(),[28,84,28,28,28]):mark(a,x,y,r.figure_letter)
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['fig1c', *sys.argv[1:]])
