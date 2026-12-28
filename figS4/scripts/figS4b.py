#!/usr/bin/env python3
"""Statistical analysis and figure generation for figS4b.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (MUT, add_axis, comp, cri, dotset, figure, n_s, np, pd, plt)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=1104,715;f=figure(w,h,letter)
    a=add_axis(f,w,h,(224,62,1080,493),ylim=(0,.2),ticks=[0,.05,.1,.15,.2],ylabel='Mean seed area\nper tube (mm²)')
    # Original group colours are determined by file order; display WT first.
    d=d.rename(columns={'area':'percent'});gg=['WT','sef17 (puf1C237Y)']+[k for k in gs if k not in ('WT','sef17 (puf1C237Y)')]
    labs=['WT',MUT,comp(2),comp(3)]+[cri(i) for i in range(5,10)]
    pos=np.arange(9);dotset(a,d,gg,pos,labs,55,9.0)
    n_s(a,pos,.178)
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['figS4b', *sys.argv[1:]])
