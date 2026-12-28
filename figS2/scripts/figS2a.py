#!/usr/bin/env python3
"""Source data analysis and figure generation for figS2a."""
import argparse
from pathlib import Path
import os
import tempfile
import numpy as np
import pandas as pd

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="puf1-mpl-"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib import rcParams

FOLDER = Path(__file__).resolve().parents[1]

def analyze(d):
    metric = 'percent'
    groups = ['group']
    summary = d.groupby(groups,sort=False)[metric].agg(
        n='size', mean='mean', sd='std', median='median',
        q1=lambda a:a.quantile(.25), q3=lambda a:a.quantile(.75)).reset_index()
    outputs = {'summary':summary}
    return outputs

rcParams.update({
 'font.family': 'DejaVu Sans','font.size':8.5,'axes.labelsize':8.5,
 'xtick.labelsize':8.5,'ytick.labelsize':8.5,'axes.linewidth':0.8,
 'xtick.major.width':0.8,'ytick.major.width':0.8,'xtick.major.size':2.5,'ytick.major.size':2.5,
 'mathtext.fontset':'dejavusans','pdf.fonttype':42,'ps.fonttype':42,
 'axes.unicode_minus':False,'figure.facecolor':'white','savefig.facecolor':'white',
 'text.color':'#202020','axes.labelcolor':'#202020','xtick.color':'#202020','ytick.color':'#202020',
})

C=['#8C8C8C','#DB8A32','#9BAC39','#27B9BB','#B47BD2','#E67F86']

INK='#202020'

SEF=r'$\it{sef17}$'

def fmt(v):return f'{v:g}'

def val(d,k,m=None):
 q=d[d.group.eq(k)]
 return q[q.outcome.eq(m)].percent.to_numpy() if m is not None else q.percent.to_numpy()

def figure(w,h,letter):
 # Coordinates use reference-relative units, scale ratio fixed across all panels.
 f=plt.figure(figsize=(w/150,h/150))
 f.text(3/w,1-3/h,letter,fontsize=11.2,fontweight='bold',va='top',ha='left')
 return f

def add_axis(f,w,h,box,ylim=(0,100),ticks=None,ylabel=None,yticks=True):
 l,t,r,b=box
 a=f.add_axes([l/w,(h-b)/h,(r-l)/w,(b-t)/h])
 a.spines[['top','right']].set_visible(False)
 a.set_ylim(*ylim)
 if ticks is None:ticks=np.linspace(ylim[0],ylim[1],5)
 a.set_yticks(ticks)
 a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:fmt(x)))
 if not yticks:a.tick_params(axis='y',left=False,labelleft=False)
 else:a.tick_params(axis='y',direction='out',pad=2.0)
 a.tick_params(axis='x',direction='out',pad=2.0)
 if ylabel:a.set_ylabel(ylabel,labelpad=3)
 return a

def dots(a,x,v,clr):
 v=np.asarray(v,float)
 assert len(v)
 # Match the equal-spaced horizontal jitter and median/IQR design of original panels.
 j=np.linspace(-0.23,0.23,len(v)) if len(v)>1 else np.array([0.])
 a.scatter(x+j,v,s=13,c=clr,alpha=.82,edgecolors='none',zorder=5,clip_on=False)
 lo,med,hi=np.quantile(v,[.25,.5,.75])
 a.plot([x,x],[lo,hi],color=INK,lw=.82,zorder=6)
 for z in (lo,hi):a.plot([x-.13,x+.13],[z,z],color=INK,lw=.82,zorder=6)
 a.plot([x-.19,x+.19],[med,med],color=INK,lw=1.0,zorder=6)

def setup(a,pos,labs,rotation=0,fontsize=8.5):
 a.set_xlim(min(pos)-.5,max(pos)+.5)
 a.set_xticks(pos,labs,rotation=rotation,ha='right' if rotation else 'center',rotation_mode='anchor',fontsize=fontsize)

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

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=FOLDER/'reproduced',
                        help='Output folder (separate from the archived plots and results)')
    out = parser.parse_args().out.resolve()
    if out == FOLDER:
        parser.error('Choose a separate output directory')
    data_file = FOLDER/'data'/'figS2a.csv'
    d = pd.read_csv(data_file,float_precision='round_trip')
    tables = analyze(d)

    for kind in ('results','plots'):
        (out/kind).mkdir(parents=True,exist_ok=True)
    for label, table in tables.items():
        table.to_csv(out/'results'/f'figS2a_{label}.csv',index=False)
    render('figS2a',data_file,tables,out/'plots'/'figS2a.pdf')

if __name__ == '__main__':
    main()
