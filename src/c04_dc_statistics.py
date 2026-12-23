"""Patient-paired DC composition tests; no cell-level pseudoreplication."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

from b01_audit import scRNAseq_ROOT
from c03_dc_composition import FIGURE_STYLE

REPORT_DIR = scRNAseq_ROOT / 'reports' / 'dc_full_cohort'
TABLE_DIR = REPORT_DIR / 'tables'
FIGURE_DIR = scRNAseq_ROOT / "plots" / "dc_full_cohort"
STAGES = ['DX', 'REM', 'REL']
PAIRS = [('DX','REM'), ('REM','REL'), ('DX','REL')]
MIN_PAIRS = 5  # exploratory guard, not a power calculation


def paired_tests(data, metric, min_pairs=MIN_PAIRS):
    """One value per patient/stage; omit ambiguous repeated patient-stages."""
    data = data.loc[data.stage.isin(STAGES), ['patient_id','stage',metric]].copy()
    data = data.loc[~data.duplicated(['patient_id','stage'], keep=False)]
    wide = data.pivot(index='patient_id', columns='stage', values=metric).reindex(columns=STAGES)
    results = []
    for a,b in PAIRS:
        pair = wide[[a,b]].dropna()
        d = (pair[b] - pair[a]).to_numpy()
        p = np.nan
        if len(d) >= min_pairs:
            p = 1.0 if np.all(d == 0) else wilcoxon(d, alternative='two-sided', zero_method='wilcox', method='auto').pvalue
        results.append(dict(metric=metric, first=a, second=b, n_pairs=len(d),
                            n_up=int((d>0).sum()), n_down=int((d<0).sum()), n_equal=int((d==0).sum()),
                            median_change=np.median(d) if len(d) else np.nan,
                            p_value=p))
    return pd.DataFrame(results)


def adjust_fdr(results, family='family'):
    results = results.copy()
    results['q_value'] = np.nan
    for _, group in results.groupby(family):
        idx = group.index[group.p_value.notna()]
        if len(idx):
            results.loc[idx, 'q_value'] = multipletests(results.loc[idx,'p_value'], method='fdr_bh')[1]
    return results


@plt.rc_context(FIGURE_STYLE)
def plot_effects(results, figure_dir):
    data = results.loc[(results.biopsy_origin=='Marrow') & (results.family!='myeloid_threshold')].copy()
    labels = {'dc_pct_normal':'Normal DC / normal', 'dc_pct_total':'Normal DC / all',
              'all_dc_pct_total':'All DC labels / all', 'cDC_pct_normal':'Normal cDC / normal',
              'pDC_pct_normal':'Normal pDC / normal'}
    fig, axes = plt.subplots(1,3,figsize=(13,4.8),sharey=True,layout='constrained')
    for ax,(a,b) in zip(axes,PAIRS):
        g = data.loc[(data['first']==a)&(data['second']==b)].set_index('metric').reindex(labels)
        y = np.arange(len(g))
        ax.axvline(0,color='0.7',lw=1)
        ax.scatter(g.median_change,y,c=['#16867D' if v>=0 else '#B65D50' for v in g.median_change])
        for i, row in enumerate(g.itertuples()):
            if np.isfinite(row.median_change):
                q = f'q={row.q_value:.3g}' if np.isfinite(row.q_value) else 'not tested'
                ax.annotate(f'n={row.n_pairs}; {q}',(row.median_change,i),xytext=(0,7),textcoords='offset points',ha='center')
        ax.set_yticks(y,list(labels.values())); ax.set_ylim(len(y)-.5,-.7)
        ax.set_title(f'{a} → {b}'); ax.set_xlabel('Median paired change (pp)'); ax.grid(axis='x',alpha=.2)
        ax.margins(x=.5)
    fig.suptitle('Bone marrow: patient-paired DC composition changes')
    fig.savefig(figure_dir/'dc_05_paired_statistics.png',dpi=300); plt.close(fig)


def run_analysis(table_dir=TABLE_DIR, figure_dir=FIGURE_DIR):
    table_dir, figure_dir = Path(table_dir),Path(figure_dir)
    figure_dir.mkdir(parents=True,exist_ok=True)
    samples = pd.read_csv(table_dir/'dc_sample_summary.csv')
    output=[]
    for origin,data in samples.groupby('biopsy_origin'):
        for metric in ['dc_pct_normal','dc_pct_total','all_dc_pct_total','cDC_pct_normal','pDC_pct_normal']:
            family = 'primary' if metric=='dc_pct_normal' else 'secondary'
            output.append(paired_tests(data,metric).assign(biopsy_origin=origin, family=family, min_myeloid=np.nan))
        for threshold in [1,10,20,50]:
            eligible=data.loc[data.n_normal_myeloid>=threshold]
            output.append(paired_tests(eligible,'dc_pct_normal_myeloid').assign(biopsy_origin=origin,family='myeloid_threshold',min_myeloid=threshold))
    result=pd.concat(output,ignore_index=True)
    # FDR across all tested comparisons within each tissue and endpoint family.
    result['fdr_family']=result.biopsy_origin+' / '+result.family
    result=adjust_fdr(result,'fdr_family')
    result.to_csv(table_dir/'dc_paired_statistics.csv',index=False)
    plot_effects(result,figure_dir)
    print(result.loc[(result.biopsy_origin=='Marrow') & (result.family=='primary')].to_string(index=False))
    return result


if __name__=='__main__':
    run_analysis()
