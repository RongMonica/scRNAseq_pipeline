"""Compare relative recovery of published nonmalignant immune populations."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from c04_dc_statistics import paired_tests, adjust_fdr, STAGES

from b01_audit import scRNAseq_ROOT
from c03_dc_composition import FIGURE_STYLE

TABLE_DIR=scRNAseq_ROOT/'reports'/'dc_full_cohort'/'tables'
FIGURE_DIR = scRNAseq_ROOT / "plots" / "dc_full_cohort"
POPULATIONS={
    'DC':['cDC','pDC'], 'Monocytes':['Monocytes','CD16.Monocytes'],
    'T cells':['CD4.Memory','CD4.Naive','CD8.Effector','CD8.Memory','CD8.Naive'],
    'B cells':['B.Cell','Pre.B.Cell','Plasma'], 'NK':['NK'],
}
COLORS=['#526D82','#16867D','#B65D50']


@plt.rc_context(FIGURE_STYLE)
def plot_results(data, figure_dir):
    for origin, group in data.groupby('biopsy_origin'):
        fig,axes=plt.subplots(2,3,figsize=(11,7.4),layout='constrained')
        for ax,pop in zip(axes.flat,[*POPULATIONS,'Other normal']):
            for i,(stage,color) in enumerate(zip(STAGES,COLORS)):
                y=group.loc[(group.stage==stage)&(group.population==pop),'pct_normal'].dropna().to_numpy()
                if len(y):
                    ax.scatter(i+np.random.default_rng(42+i).uniform(-.12,.12,len(y)),y,s=19,c=color,alpha=.7)
                    ax.hlines(np.median(y),i-.2,i+.2,color='black',lw=2)
            ax.set_xticks(range(3),STAGES); ax.set_title(pop); ax.set_ylabel('% of nonmalignant cells'); ax.set_ylim(bottom=0); ax.grid(axis='y',alpha=.2)
        fig.suptitle(f'{origin}: nonmalignant immune composition (points = samples)')
        fig.savefig(figure_dir/f'{origin.lower()}_06_immune_composition.png',dpi=300); plt.close(fig)


def run_analysis(table_dir=TABLE_DIR, figure_dir=FIGURE_DIR):
    table_dir,figure_dir=Path(table_dir),Path(figure_dir); figure_dir.mkdir(parents=True,exist_ok=True)
    samples=pd.read_csv(table_dir/'dc_sample_summary.csv')
    counts=pd.read_csv(table_dir/'sample_annotation_counts.csv')
    normal=counts.loc[counts.Malignant=='Normal'].pivot_table(index='library_id',columns='Classified_Celltype',values='n_cells',aggfunc='sum',fill_value=0)
    normal=normal.reindex(samples.library_id,fill_value=0)
    wide=samples.set_index('library_id')[['patient_id','biopsy_origin','stage','n_normal']].copy()
    for pop,labels in POPULATIONS.items():
        wide[pop]=normal.reindex(columns=labels,fill_value=0).sum(axis=1)
    wide['Other normal']=wide.n_normal-wide[list(POPULATIONS)].sum(axis=1)
    if (wide['Other normal']<0).any() or not normal.sum(axis=1).eq(wide.n_normal).all():
        raise ValueError('Normal counts do not reconcile')
    data=wide.reset_index().melt(id_vars=['library_id','patient_id','biopsy_origin','stage','n_normal'],value_vars=[*POPULATIONS,'Other normal'],var_name='population',value_name='n_cells')
    data['pct_normal']=100*data.n_cells/data.n_normal.where(data.n_normal>0)
    data=data.loc[data.stage.isin(STAGES)].copy()
    results=[]
    for (origin,pop),g in data.groupby(['biopsy_origin','population']):
        results.append(paired_tests(g,'pct_normal').assign(biopsy_origin=origin,population=pop,family=origin))
    result=adjust_fdr(pd.concat(results,ignore_index=True))
    data.to_csv(table_dir/'immune_composition.csv',index=False)
    result.to_csv(table_dir/'immune_paired_statistics.csv',index=False)
    plot_results(data,figure_dir)
    print(result.loc[result.biopsy_origin=='Marrow',['population','first','second','n_pairs','median_change','q_value']].to_string(index=False))
    return data,result


if __name__=='__main__':
    run_analysis()
