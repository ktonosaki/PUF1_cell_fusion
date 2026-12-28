#!/usr/bin/env python3
"""Statistical analysis and figure generation for fig5b.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (C, add_axis, bracket, dotset, figure, pd, plt)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=245,390;f=figure(w,h,letter);a=add_axis(f,w,h,(72,75,230,335),ylabel='SY-CC fusion (%)')
    groups=['Aniline Blue-negative','Aniline Blue-positive'];dotset(a,d,groups,[0,1],['AB-','AB+'],cm={groups[0]:C[1],groups[1]:C[0]})
    bracket(a,0,1,114,r'$P$ = 3.97 × 10$^{-5}$')
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['fig5b', *sys.argv[1:]])
