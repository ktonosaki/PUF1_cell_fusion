#!/usr/bin/env python3
"""Statistical analysis and figure generation for fig2d.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (C, add_axis, cross, dots, figure, n_s, np, pd, plt, setup, val)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=1000,475;f=figure(w,h,letter);pos=np.arange(4); labs=[cross('WT','WT'),cross('WT','mut'),cross('mut','WT'),cross('mut','mut')]
    for j,(metric,title) in enumerate(zip(['PT 0 (%)','PT 1 (%)','PT 2 (%)'],['0 PTs','1 PT','2 PTs'])):
     L=105+j*293;a=add_axis(f,w,h,(L,66,L+222,282),ylim=(0,110),ticks=[0,25,50,75,100],ylabel='Ovules (%)' if j==0 else None,yticks=j==0)
     a.set_title(title,pad=15,fontsize=9)
     for i,k in enumerate(gs):dots(a,i,val(d,k,metric),C[i])
     setup(a,pos,labs,55,8.5);n_s(a,pos,34 if j!=1 else 108)
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['fig2d', *sys.argv[1:]])
