"""Fig. 6h: independent-line Welch test displayed; exact and pooled-line sensitivity."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import xlogy, xlog1py, gammaln

def analysis(d):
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
    primary=dict(panel='fig6h',outcome='Pollen tube-derived plastid detection (%)',group1=summary.construct.iloc[0],group2=summary.construct.iloc[1],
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
    return dict(summary=summary,line_means=lines,pvalues=pd.DataFrame([welch]),sensitivity=pd.DataFrame(rows+[primary]),permutations=pd.DataFrame(perms))
