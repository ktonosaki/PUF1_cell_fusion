#!/usr/bin/env python3
"""Source data analysis and figure generation for fig6b."""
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

def analyze(d):
    metric = 'percent'
    groups = ['group']
    summary = d.groupby(groups,sort=False)[metric].agg(
        n='size', mean='mean', sd='std', median='median',
        q1=lambda a:a.quantile(.25), q3=lambda a:a.quantile(.75)).reset_index()
    outputs = {'summary':summary}
    mapping = FOLDER/'data'/'fig6b_line_map.csv'
    m = pd.read_csv(mapping)
    means = d.groupby('group',sort=False)[metric].agg(n_observations='size',mean_percent='mean').reset_index().rename(columns={'group':'line'})
    lines = m.merge(means, on='line', how='left',validate='many_to_one')
    if lines.mean_percent.isna().any():
        raise ValueError('Unmapped line observations')
    outputs['line_means'] = lines
    tests = pd.read_csv(FOLDER/'data'/'fig6b_comparisons.csv')
    rows = []
    for t in tests.itertuples(index=False):
        sub,col,val = lines,'analysis_group','mean_percent'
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
    assert len(p)==1 and p.adjustment.eq('none').all()
    for r in p.itertuples():
        if r.scope != 'selected_panel':
            continue
        tag = f'P = {r.p_adjusted:.3g}'
        p.loc[r.Index,'figure_label'] = tag
    outputs['pvalues'] = p
    bar=lines.groupby('analysis_group',sort=False).mean_percent.agg(n_lines='size',mean_percent='mean',sd_percent='std').reset_index().rename(columns={'analysis_group':'construct'})
    bar.insert(0,'panel','fig6b')
    assert bar.n_lines.eq(3).all()
    outputs['bar_summary'] = bar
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

def setup(a,pos,labs,rotation=0,fontsize=8.5):
 a.set_xlim(min(pos)-.5,max(pos)+.5)
 a.set_xticks(pos,labs,rotation=rotation,ha='right' if rotation else 'center',rotation_mode='anchor',fontsize=fontsize)

def bracket(a,x1,x2,y,txt,dy=None):
 dy=(a.get_ylim()[1]-a.get_ylim()[0])*.04 if dy is None else dy
 a.plot([x1,x1,x2,x2],[y-dy,y,y,y-dy],lw=.7,c=INK,clip_on=False)
 a.text((x1+x2)/2,y+dy*.65,txt,ha='center',va='bottom',fontsize=8.4,clip_on=False)

def pstr(p):return '$P$ = '+format(p,'.3g')

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=355,280;f=figure(w,h,letter)
    yl,lim,ticks=('Pollen tube arrival (%)', (0, 105), [0, 25, 50, 75, 100])
    a=add_axis(f,w,h,(82,48,335,218),ylim=lim,ticks=ticks,ylabel=yl)
    lines=tables['line_means'];key,metric=('analysis_group', 'mean_percent')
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

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=FOLDER/'reproduced',
                        help='Output folder (separate from the archived plots and results)')
    out = parser.parse_args().out.resolve()
    if out == FOLDER:
        parser.error('Choose a separate output directory')
    data_file = FOLDER/'data'/'fig6b.csv'
    d = pd.read_csv(data_file,float_precision='round_trip')
    tables = analyze(d)

    for kind in ('results','plots'):
        (out/kind).mkdir(parents=True,exist_ok=True)
    for label, table in tables.items():
        table.to_csv(out/'results'/f'fig6b_{label}.csv',index=False)
    render('fig6b',data_file,tables,out/'plots'/'fig6b.pdf')

if __name__ == '__main__':
    main()
