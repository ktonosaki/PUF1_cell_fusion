"""Per-panel descriptive and inferential statistics for the archived CTL17 CSVs."""
from itertools import combinations, product
import numpy as np
import pandas as pd
from scipy import stats

LETTERS = {
    'fig1c': dict(zip(['WT','sef17','At5g52140 compl1','At5g52140 compl2','At5g52140 compl3'], 'abaaa')),
    'fig2c': dict(zip(['WT × WT','WT × sef17','sef17 × WT','sef17 × sef17'], 'cbba')),
}


def holm(p):
    p = np.asarray(p)
    order = np.argsort(p)
    adjusted = np.empty(len(p))
    adjusted[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return adjusted


def symbol(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else 'ns'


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


def analyze(panel, folder):
    source = folder/'data'
    d = pd.read_csv(source/f'{panel}.csv', float_precision='round_trip')
    if panel == 'fig6h':
        from fig6h_analysis import analysis
        return analysis(d)
    metric = 'area' if panel == 'figS4b' else 'percent'
    groups = ['group','outcome'] if panel == 'fig2d' else ['group']
    summary = d.groupby(groups,sort=False)[metric].agg(
        n='size', mean='mean', sd='std', median='median',
        q1=lambda a:a.quantile(.25), q3=lambda a:a.quantile(.75)).reset_index()
    if panel in ('figS6b','fig5b'):
        counts = ['positive_count_reconstructed' if panel=='figS6b' else 'positive','denominator']
        summary = summary.merge(d.groupby('group',sort=False)[counts].sum().reset_index(), on='group')
    if panel in LETTERS:
        summary['figure_letter'] = summary.group.map(LETTERS[panel])
    outputs = {'summary':summary}
    mapping = source/f'{panel}_line_map.csv'
    lines = None
    if mapping.is_file():
        m = pd.read_csv(mapping)
        means = d.groupby('group',sort=False)[metric].agg(n_observations='size',mean_percent='mean').reset_index().rename(columns={'group':'line'})
        lines = m.merge(means, on='line', how='left',validate='many_to_one')
        if lines.mean_percent.isna().any():
            raise ValueError(f'{panel}: unmapped line observations')
        outputs['line_means'] = lines
    plan = source/f'{panel}_comparisons.csv'
    if not plan.is_file():
        return outputs
    rows = []
    tests = pd.read_csv(plan)
    for t in tests.itertuples(index=False):
        paired = t.unit == 'paired_pistil'
        if t.unit == 'independent_line_mean':
            sub = lines
            if panel == 'figS5e':
                contrast = t.panel.split(' (',1)[1][:-1]
                sub = sub[sub.contrast.eq(contrast)]
            col, val = 'analysis_group','mean_percent'
        else:
            sub = d[d.outcome.eq(t.outcome)] if panel == 'fig2d' else d
            col,val = 'group',metric
        v,w = (sub[sub[col].eq(group)] for group in (t.group1,t.group2))
        if paired:
            v,w = v.set_index('pistil_id').sort_index(),w.set_index('pistil_id').sort_index()
            if not v.index.is_unique or not w.index.is_unique or not v.index.equals(w.index):
                raise ValueError('Fig. 5b requires unique matched pistils')
        a,b = v[val].to_numpy(),w[val].to_numpy()
        result = stats.ttest_rel(a,b) if paired else stats.ttest_ind(a,b,equal_var=False)
        ci = result.confidence_interval()
        rows.append(dict(panel=t.panel, outcome=t.outcome, group1=t.group1, group2=t.group2,
            figure_label='', p_raw=result.pvalue, p_adjusted=result.pvalue, n1=len(a), n2=len(b), unit=t.unit,
            mean_difference=a.mean()-b.mean(), ci95_low=ci.low, ci95_high=ci.high,
            difference_unit='source_area_units' if metric=='area' else 'percentage_points',
            test='paired t-test (two-sided)' if paired else 'Welch t-test (two-sided)',
            statistic=result.statistic, statistic_type='t', df=result.df,
            adjustment=t.adjustment, family_size=len(tests), status=t.status, scope=t.scope,
            p_exact_sensitivity=permutation(a,b,paired) if t.permutation_sensitivity else np.nan))
    p = pd.DataFrame(rows)
    if not np.isfinite(p[['statistic','p_raw','df']]).all().all():
        raise ValueError(f'{panel}: a contrast is undefined')
    if p.adjustment.eq('Holm').all():
        p['p_adjusted'] = holm(p.p_raw)
    elif len(p) != 1 or not p.adjustment.eq('none').all():
        raise ValueError(f'{panel}: unexpected adjustment family')
    for r in p.itertuples():
        if r.scope != 'selected_panel':
            continue
        if panel in LETTERS:
            L = LETTERS[panel]
            assert (L[r.group1] != L[r.group2]) == (r.p_adjusted < .05)
            tag = f'{L[r.group1]} / {L[r.group2]}'
        elif panel in ('fig2d','figS4b'):
            assert r.p_adjusted >= .05  # The archived panel uses a shared n.s. annotation.
            tag = 'ns (panel-level annotation)'
        elif len(p) == 1:
            tag = f'P = {r.p_adjusted:.3g}'
        else:
            tag = symbol(r.p_adjusted)
        p.loc[r.Index,'figure_label'] = tag
    outputs['pvalues'] = p
    return outputs
