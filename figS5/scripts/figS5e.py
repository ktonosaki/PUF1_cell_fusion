#!/usr/bin/env python3
"""Statistical analysis and figure generation for figS5e.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (C, INK, MUT, add_axis, construct, dots, figure, mark, np, pd, plt, setup, val)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=1300,311;f=figure(w,h,letter)
    groups=[gs[:2],gs[2:7],gs[7:13],gs[13:18],gs[18:23]]
    labs=[['WT',MUT],*[ [k.split('line')[-1] for k in kk] for kk in groups[1:]]]
    titles=['',MUT+' '+construct('pPUF1',tag_first=False),MUT+' '+construct('pPUF1'),MUT+' '+construct('pAGL62'),MUT+' '+construct('pAGL62',mut=True)]
    pos=[];l=80;t=52;pitch=46.0
    marks={r.group1 if r.group2=='sef17' else r.group2:r.figure_label for r in q[q.scope.eq('selected_panel')].itertuples()}
    # WT vs mutant is explicitly marked above the mutant, as in final composite.
    marks['sef17']=marks.pop('WT')
    for j,kk in enumerate(groups):
     width=len(kk)*(66.0 if j==0 else pitch);r=l+width
     a=add_axis(f,w,h,(l,t,r,t+222),ylabel='SE fusion defect (%)' if j==0 else None,yticks=j==0)
     if j>0:a.spines['left'].set_visible(False)
     xx=np.arange(len(kk))
     for x,k in zip(xx,kk):
      dots(a,x,val(d,k),C[0 if k=='WT' else 1] if j==0 else C[j+1])
      if k in marks:mark(a,x,106,'n.s.' if marks[k]=='ns' else marks[k])
     setup(a,xx,labs[j],fontsize=7.8)
     if j>0:
      a.plot([-.44,xx[-1]+.44],[-.16,-.16],transform=a.get_xaxis_transform(),lw=.6,c=INK,clip_on=False)
      a.text(xx.mean(),-.19,titles[j],transform=a.get_xaxis_transform(),ha='center',va='top',fontsize=6.8,clip_on=False)
     l=r+12
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['figS5e', *sys.argv[1:]])
