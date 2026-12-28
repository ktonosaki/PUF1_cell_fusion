#!/usr/bin/env python3
"""Statistical analysis and figure generation for fig6b.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (C, INK, add_axis, bracket, construct, figure, np, pd, plt, pstr, setup)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=355,280;f=figure(w,h,letter)
    yl,lim,ticks={
      'fig6b':('Pollen tube arrival (%)',(0,105),[0,25,50,75,100]),
      'fig6c':('Polytubey (%)',(0,105),[0,25,50,75,100]),
      'fig6e':('Aborted seeds (%)',(0,55),[0,10,20,30,40,50]),
      'fig6h':('Pollen tube-derived\nplastid detection (%)',(0,1.4),[0,.25,.5,.75,1,1.25])}[panel]
    a=add_axis(f,w,h,(82,48,335,218),ylim=lim,ticks=ticks,ylabel=yl)
    lines=tables['line_means'];key,metric=('construct','mean_pistil_percent') if panel=='fig6h' else ('analysis_group','mean_percent')
    groups=[v[metric].to_numpy() for _,v in lines.groupby(key,sort=False)]
    assert len(groups)==2 and all(len(v)==3 for v in groups)
    pos=np.array([0,1.15]);setup(a,pos,[construct('pDD65',wrap=True),construct('pDD65',mut=True,wrap=True)])
    for j,(x,v) in enumerate(zip(pos,groups)):
     m=v.mean();sd=v.std(ddof=1)
     a.bar(x,m,width=.50,facecolor='#e6e6e6',edgecolor=INK,linewidth=.8,zorder=2)
     a.errorbar(x,m,yerr=sd,fmt='none',c=INK,lw=.8,capsize=2,zorder=4)
     a.scatter(x+np.array([-.15,0,.15]),v,s=15,c=C[3*j:3*j+3],edgecolor=INK,lw=.35,zorder=5,clip_on=False)
    bracket(a,*pos,lim[1]*1.04,pstr(q.iloc[0].p_adjusted))
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['fig6b', *sys.argv[1:]])
