"""Exploratory association of paired changes in DC frequency and blast burden."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from c04_dc_statistics import PAIRS, STAGES, adjust_fdr

from b01_audit import scRNAseq_ROOT
from c03_dc_composition import FIGURE_STYLE

TABLE_DIR=scRNAseq_ROOT/'reports'/'dc_full_cohort'/'tables'
FIGURE_DIR = scRNAseq_ROOT / "plots" / "dc_full_cohort"
BLASTS=['clinical_blast_reported_numeric','malignant_pct_total']
METRICS=['dc_pct_normal','dc_pct_total','all_dc_pct_total']


def run_analysis(table_dir=TABLE_DIR, figure_dir=FIGURE_DIR):
    table_dir,figure_dir=Path(table_dir),Path(figure_dir); figure_dir.mkdir(parents=True,exist_ok=True)
    samples=pd.read_csv(table_dir/'dc_sample_summary.csv')
    samples=samples.loc[samples.stage.isin(STAGES)].copy()
    samples[BLASTS[0]]=samples[BLASTS[0]].where(samples[BLASTS[0]].between(0,100))
    rows=[]; changes=[]
    for origin,g in samples.groupby('biopsy_origin'):
        g=g.loc[~g.duplicated(['patient_id','stage'],keep=False)]
        for blast in BLASTS:
            for metric in METRICS:
                x=g.pivot(index='patient_id',columns='stage',values=blast).reindex(columns=STAGES)
                y=g.pivot(index='patient_id',columns='stage',values=metric).reindex(columns=STAGES)
                for a,b in PAIRS:
                    d=pd.DataFrame({'delta_blast':x[b]-x[a],'delta_dc':y[b]-y[a]}).dropna()
                    rho,p=np.nan,np.nan
                    if len(d)>=5 and d.delta_blast.nunique()>1 and d.delta_dc.nunique()>1:
                        rho,p=spearmanr(d.delta_blast,d.delta_dc)
                    meta=dict(biopsy_origin=origin,blast_metric=blast,dc_metric=metric,first=a,second=b)
                    rows.append(dict(**meta,n_pairs=len(d),rho=rho,p_value=p,family=origin))
                    changes.append(d.reset_index().assign(**meta))
    result=adjust_fdr(pd.DataFrame(rows)); changes=pd.concat(changes,ignore_index=True)
    result.to_csv(table_dir/'dc_blast_association.csv',index=False); changes.to_csv(table_dir/'dc_blast_paired_changes.csv',index=False)
    plot_association(result, changes, figure_dir)
    print(result.loc[(result.biopsy_origin=='Marrow')&(result.dc_metric=='dc_pct_normal')].to_string(index=False))
    return result,changes


@plt.rc_context(FIGURE_STYLE)
def plot_association(result, changes, figure_dir):
    fig,axes=plt.subplots(2,3,figsize=(12.6,8),layout='constrained')
    for i,blast in enumerate(BLASTS):
        for j,(a,b) in enumerate(PAIRS):
            ax=axes[i,j]
            d=changes.loc[(changes.biopsy_origin=='Marrow')&(changes.blast_metric==blast)&(changes.dc_metric=='dc_pct_normal')&(changes['first']==a)&(changes['second']==b)]
            r=result.loc[(result.biopsy_origin=='Marrow')&(result.blast_metric==blast)&(result.dc_metric=='dc_pct_normal')&(result['first']==a)&(result['second']==b)]
            ax.scatter(d.delta_blast,d.delta_dc,s=28,color='#526D82',alpha=.8); ax.axhline(0,color='.8'); ax.axvline(0,color='.8')
            text=f'n={len(d)}'
            if len(r) and pd.notna(r.iloc[0].rho): text+=f'; rho={r.iloc[0].rho:.2f}'
            ax.set_title(f'{a} → {b} ({text})')
            ax.set_xlabel(('Clinical blast' if i == 0 else 'Annotated malignant') + '\nchange (pp)')
            ax.set_ylabel('Normal DC / normal\nchange (pp)')
    fig.suptitle('Bone marrow: paired changes in leukemic burden and DC composition')
    fig.savefig(figure_dir/'marrow_07_blast_association.png',dpi=300); plt.close(fig)


if __name__=='__main__':
    run_analysis()
