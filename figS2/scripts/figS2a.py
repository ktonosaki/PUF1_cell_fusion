#!/usr/bin/env python3
"""Statistical analysis and figure generation for figS2a.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (C, SEF, add_axis, dots, figure, pd, plt, setup, val)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    # Two rows of separate genotype blocks, with independent line numbers.
    w,h=1275,530;f=figure(w,h,letter)
    blocks=[('Controls',['WT','sef17']),*[(g,[k for k in gs if k.startswith(g+' ')]) for g in ['At5g50136','At5g50440','At5g51900','At5g52140','At5g53640','At5g54000','At5g57540']]]
    rows=[blocks[:5],blocks[5:]]
    for i,rr in enumerate(rows):
     l=68;t=58+i*260
     for j,(title,kk) in enumerate(rr):
      width=len(kk)*(43.0 if title=='Controls' else 31.5); r=l+width
      a=add_axis(f,w,h,(l,t,r,t+163),ylabel='SE fusion defect (%)' if j==0 else None,yticks=j==0)
      if j>0:a.spines['left'].set_visible(False)
      a.set_title(title,fontstyle='normal' if title=='Controls' else 'italic',pad=7,fontsize=8.6)
      ps=list(range(len(kk)))
      for p,k in zip(ps,kk):dots(a,p,val(d,k),C[0 if k=='WT' else 1] if title=='Controls' else C[(j+1 if i==0 else j+2)%6])
      lab=['WT',SEF] if title=='Controls' else [str(k.split('compl')[-1]) for k in kk]
      setup(a,ps,lab,fontsize=7.8)
      l=r+11
    f.text(.40,.015,'Independent line number',ha='center',va='bottom',fontsize=8.7)
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['figS2a', *sys.argv[1:]])
