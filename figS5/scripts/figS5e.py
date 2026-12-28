#!/usr/bin/env python3
"""Source data analysis and figure generation for figS5e."""
import argparse
from pathlib import Path
import os
import tempfile
import numpy as np
import pandas as pd
from scipy import stats
from itertools import combinations, product

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="puf1-mpl-"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib import rcParams

FOLDER = Path(__file__).resolve().parents[1]

def permutation(a, b, paired):
    """Enumerate all assignments of independent units or within-pair sign flips."""
    obs = abs(a.mean() - b.mean())
    if paired:
        diffs = np.abs(np.asarray(list(product((1, -1), repeat=len(a)))) @ (a-b) / len(a))
    else:
        z = np.r_[a,b]
        sums = z[np.asarray(list(combinations(range(len(z)),len(a))))].sum(axis=1)
        diffs = np.abs(sums/len(a) - (z.sum()-sums)/len(b))
    return np.mean(diffs >= obs - 1e-10)

def holm(p):
    p = np.asarray(p)
    order = np.argsort(p)
    adjusted = np.empty(len(p))
    adjusted[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return adjusted

def symbol(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else 'ns'

def analyze(d):
    metric = 'percent'
    groups = ['group']
    summary = d.groupby(groups,sort=False)[metric].agg(
        n='size', mean='mean', sd='std', median='median',
        q1=lambda a:a.quantile(.25), q3=lambda a:a.quantile(.75)).reset_index()
    outputs = {'summary':summary}
    mapping = FOLDER/'data'/'figS5e_line_map.csv'
    m = pd.read_csv(mapping)
    means = d.groupby('group',sort=False)[metric].agg(n_observations='size',mean_percent='mean').reset_index().rename(columns={'group':'line'})
    lines = m.merge(means, on='line', how='left',validate='many_to_one')
    if lines.mean_percent.isna().any():
        raise ValueError('Unmapped line observations')
    outputs['line_means'] = lines
    tests = pd.read_csv(FOLDER/'data'/'figS5e_comparisons.csv')
    rows = []
    for t in tests.itertuples(index=False):
        if t.unit == 'independent_line_mean':
            contrast = t.panel.split(' (',1)[1][:-1]
            sub = lines[lines.contrast.eq(contrast)]
            col, val = 'analysis_group','mean_percent'
        else:
            sub,col,val = d,'group',metric
        v,w = (sub[sub[col].eq(group)] for group in (t.group1,t.group2))
        a,b = v[val].to_numpy(),w[val].to_numpy()
        result = stats.ttest_ind(a,b,equal_var=False)
        ci = result.confidence_interval()
        rows.append(dict(panel=t.panel, outcome=t.outcome, group1=t.group1, group2=t.group2,
            figure_label='', p_raw=result.pvalue, p_adjusted=result.pvalue, n1=len(a), n2=len(b), unit=t.unit,
            mean_difference=a.mean()-b.mean(), ci95_low=ci.low, ci95_high=ci.high,
            difference_unit='percentage_points',
            test='Welch t-test (two-sided)',
            statistic=result.statistic, statistic_type='t', df=result.df,
            adjustment=t.adjustment, family_size=len(tests), status=t.status, scope=t.scope,
            p_exact_sensitivity=permutation(a,b,False) if t.permutation_sensitivity else np.nan))
    p = pd.DataFrame(rows)
    if not np.isfinite(p[['statistic','p_raw','df']]).all().all():
        raise ValueError('A contrast is undefined')
    assert p.adjustment.eq('Holm').all()
    p['p_adjusted'] = holm(p.p_raw)
    for r in p.itertuples():
        if r.scope != 'selected_panel':
            continue
        tag = symbol(r.p_adjusted)
        p.loc[r.Index,'figure_label'] = tag
    outputs['pvalues'] = p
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

MUT=r'$\it{puf1}^{C237Y}$'

def it(x):return r'$\it{'+x.replace(' ','\\ ')+r'}$'

def construct(prom,mut=False,wrap=False,tag_first=True):
 # italicized promoter/target with the mutation rendered as superscript.
 sep='\n' if wrap else ''
 return it(prom)+':'+sep+('mNG-'+(MUT if mut else it('PUF1')) if tag_first else it('PUF1')+'-mNG')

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

def mark(a,x,y,txt):
 a.text(x,y,txt,ha='center',va='bottom',fontsize=8.2,clip_on=False)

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

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=FOLDER/'reproduced',
                        help='Output folder (separate from the archived plots and results)')
    out = parser.parse_args().out.resolve()
    if out == FOLDER:
        parser.error('Choose a separate output directory')
    data_file = FOLDER/'data'/'figS5e.csv'
    d = pd.read_csv(data_file,float_precision='round_trip')
    tables = analyze(d)

    for kind in ('results','plots'):
        (out/kind).mkdir(parents=True,exist_ok=True)
    for label, table in tables.items():
        table.to_csv(out/'results'/f'figS5e_{label}.csv',index=False)
    render('figS5e',data_file,tables,out/'plots'/'figS5e.pdf')

if __name__ == '__main__':
    main()
