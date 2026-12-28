#!/usr/bin/env python3
"""Source data analysis and figure generation for fig6h."""
import argparse
from pathlib import Path
import os
import tempfile
import numpy as np
import pandas as pd
from scipy import stats
from itertools import combinations
from scipy.special import xlogy, xlog1py, gammaln

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="puf1-mpl-"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib import rcParams

FOLDER = Path(__file__).resolve().parents[1]

def analyze(d):
    """Line-level Welch inference and supplementary count-based sensitivity checks."""
    assert len(d)==86
    assert not d[['construct','line','pistil']].duplicated().any()
    assert (d.positive+d.negative==d.denominator).all()
    assert np.allclose(d.percent,100*d.positive/d.denominator)
    lines=d.groupby(['construct','line'],sort=False).agg(n_pistils=('pistil','size'),positive=('positive','sum'),negative=('negative','sum'),denominator=('denominator','sum'),mean_pistil_percent=('percent','mean')).reset_index()
    lines['pooled_percent']=100*lines.positive/lines.denominator
    assert len(lines)==6 and lines.groupby('construct').size().eq(3).all()
    summary=lines.groupby('construct',sort=False).agg(n_lines=('line','size'),n_pistils=('n_pistils','sum'),positive=('positive','sum'),negative=('negative','sum'),denominator=('denominator','sum'),mean=('mean_pistil_percent','mean'),sd=('mean_pistil_percent','std'),median=('mean_pistil_percent','median'),q1=('mean_pistil_percent',lambda x:x.quantile(.25)),q3=('mean_pistil_percent',lambda x:x.quantile(.75))).reset_index()
    summary['pooled_percent']=100*summary.positive/summary.denominator
    rows=[]; perms=[]
    for metric in ['mean_pistil_percent','pooled_percent']:
        a,b=[g[metric].to_numpy() for _,g in lines.groupby('construct',sort=False)]
        z=np.r_[a,b]; obs=a.mean()-b.mean()
        for ix in combinations(range(6),3):
            iy=tuple(i for i in range(6) if i not in ix)
            diff=z[list(ix)].mean()-z[list(iy)].mean()
            perms.append(dict(metric=metric,group1_indices=';'.join(str(i+1) for i in ix),group2_indices=';'.join(str(i+1) for i in iy),difference_pp=diff,as_or_more_extreme=abs(diff)>=abs(obs)-1e-12))
        p_exact=np.mean([r['as_or_more_extreme'] for r in perms if r['metric']==metric])
        t=stats.ttest_ind(a,b,equal_var=False)
        ci=t.confidence_interval()
        rows.append(dict(panel='fig6h',metric=metric,group1=summary.construct.iloc[0],group2=summary.construct.iloc[1],n1=3,n2=3,unit='independent_line',mean_difference_pp=obs,statistic=abs(obs),statistic_type='absolute difference in means',test='exact two-sided permutation (all 20 assignments)',p_raw=p_exact,p_adjusted=p_exact,adjustment='none',welch_t=t.statistic,welch_df=t.df,welch_p=t.pvalue,welch_ci95_low=ci.low,welch_ci95_high=ci.high,scope='exact independent-line sensitivity' if metric=='mean_pistil_percent' else 'pooled-line sensitivity',figure_label=''))
    # The grouped binomial GLM contains an intercept and a binary construct
    # predictor only. Its fitted probabilities equal the pooled group proportions.
    # This likelihood does NOT include a line/plant random effect.
    k=summary.positive.to_numpy(dtype=float)
    n=summary.denominator.to_numpy(dtype=float)
    probs=k/n
    nullprob=k.sum()/n.sum()
    y=d.positive.to_numpy(dtype=float); N=d.denominator.to_numpy(dtype=float)
    fitted=d.construct.map(dict(zip(summary.construct,probs))).to_numpy()
    const=(gammaln(N+1)-gammaln(y+1)-gammaln(N-y+1)).sum()
    ll_full=const+np.sum(xlogy(k,probs)+xlog1py(n-k,-probs))
    ll_null=const+np.sum(xlogy(k,nullprob)+xlog1py(n-k,-nullprob))
    lr=2*(ll_full-ll_null)
    p=stats.chi2.sf(lr,1)
    log_or=np.log(k[0]/(n[0]-k[0]))-np.log(k[1]/(n[1]-k[1]))
    se=np.sqrt(np.sum(1/k+1/(n-k)))
    lo,hi=np.exp(log_or+np.array([-1,1])*stats.norm.ppf(.975)*se)
    glm_sensitivity=dict(panel='fig6h',outcome='Pollen tube-derived plastid detection (%)',group1=summary.construct.iloc[0],group2=summary.construct.iloc[1],
        n_pistils1=int(summary.n_pistils.iloc[0]),n_pistils2=int(summary.n_pistils.iloc[1]),n_lines1=3,n_lines2=3,
        positive1=int(k[0]),positive2=int(k[1]),denominator1=int(n[0]),denominator2=int(n[1]),
        unit='grouped binomial counts per pistil; no line correlation modeled',test='binomial GLM logit likelihood ratio test',
        statistic=lr,statistic_type='likelihood ratio chi-square',df=1,log_likelihood_full=ll_full,log_likelihood_null=ll_null,
        log_odds_ratio_group1_vs_group2=log_or,odds_ratio=np.exp(log_or),wald_ci95_low=lo,wald_ci95_high=hi,
        pooled_difference_pp=100*(probs[0]-probs[1]),pearson_dispersion=np.sum((y-N*fitted)**2/(N*fitted*(1-fitted)))/(len(y)-2),
        p_raw=p,p_adjusted=p,adjustment='none',scope='binomial GLM sensitivity (does not account for within-line dependence)',figure_label='')
    a,b=[g.mean_pistil_percent.to_numpy() for _,g in lines.groupby('construct',sort=False)]
    t=stats.ttest_ind(a,b,equal_var=False); ci=t.confidence_interval()
    welch=dict(panel='Fig. 6h',outcome='Pollen tube-derived plastid detection (%)',group1=summary.construct.iloc[0],group2=summary.construct.iloc[1],
        figure_label=f'P = {t.pvalue:.3g}',p_raw=t.pvalue,p_adjusted=t.pvalue,n1=3,n2=3,unit='independent_line_mean',
        mean_difference=a.mean()-b.mean(),ci95_low=ci.low,ci95_high=ci.high,difference_unit='percentage_points',
        test='Welch t-test (two-sided)',statistic=t.statistic,statistic_type='t',df=t.df,adjustment='none',
        family_size=1,status='selected_panel',scope='selected_panel',p_exact_sensitivity=rows[0]['p_raw'])
    return dict(summary=summary,line_means=lines,pvalues=pd.DataFrame([welch]),sensitivity=pd.DataFrame(rows+[glm_sensitivity]),permutations=pd.DataFrame(perms))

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
    yl,lim,ticks=('Pollen tube-derived\nplastid detection (%)', (0, 1.4), [0, 0.25, 0.5, 0.75, 1, 1.25])
    a=add_axis(f,w,h,(82,48,335,218),ylim=lim,ticks=ticks,ylabel=yl)
    lines=tables['line_means'];key,metric=('construct', 'mean_pistil_percent')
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
    data_file = FOLDER/'data'/'fig6h.csv'
    d = pd.read_csv(data_file,float_precision='round_trip')
    tables = analyze(d)

    bar=tables['line_means'].groupby('construct',sort=False).mean_pistil_percent.agg(n_lines='size',mean_percent='mean',sd_percent='std').reset_index()
    bar.insert(0,'panel','fig6h')
    assert bar.n_lines.eq(3).all()
    tables['bar_summary'] = bar

    for kind in ('results','plots'):
        (out/kind).mkdir(parents=True,exist_ok=True)
    for label, table in tables.items():
        table.to_csv(out/'results'/f'fig6h_{label}.csv',index=False)
    render('fig6h',data_file,tables,out/'plots'/'fig6h.pdf')

if __name__ == '__main__':
    main()
