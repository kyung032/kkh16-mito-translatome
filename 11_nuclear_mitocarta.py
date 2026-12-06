"""Compare within-contrast median assay-by-condition effects; no gene-independence tests."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
META = '06_nbglm_master_qc/06_meta_ready_deltaTE.tsv'
LABELS = ['Serum deprivation, 1 h','RocA, 0.3 µM','Tunicamycin, 1 h','Thapsigargin, 2 h',
          'Tunicamycin, 2 h','IL-1β, 3 h','LPS, 3 h','Hippuristanol, 50 nM',
          'Amino acid starvation, 2 h','Rapamycin, 3 h','Rapamycin, 3 h','PP242, 3 h']
BATCHES = ['batch_' + s for s in '02 05 06 07 08 10 11 14 15 17 18 19'.split()]

def load_inputs(master, reference, universe):
    data = pd.read_csv(master, sep='\t')
    keys = ['batch', 'contrast_id', 'gene_id']
    if data.duplicated(keys).any() or not np.isfinite(data[['beta_deltaTE','se_deltaTE']]).all().all():
        raise ValueError('Duplicate gene estimates or missing effects/SE')
    if set(data.batch) != set(BATCHES) or len(data[['batch','contrast_id']].drop_duplicates()) != 12:
        raise ValueError('Expected the 12 curated batch/contrast pairs')
    if not np.allclose(data.beta_deltaTE, data.beta_ribo-data.beta_rna, atol=1e-8,rtol=0):
        raise ValueError('RNA/RPF interaction identity failed')
    ref = pd.read_csv(reference,sep='\t')
    if len(ref) != 1136 or ref.Symbol.nunique() != 1136:
        raise ValueError('Expected the 1,136 human MitoCarta3.0 entries')
    annotation = pd.read_csv(universe,sep='\t',usecols=['gene_id','gene_name','gene_type','chrom'])
    if annotation.gene_id.duplicated().any() or not set(data.gene_id).issubset(annotation.gene_id):
        raise ValueError('Master IDs must match the GENCODE universe one-to-one')
    coding = annotation[annotation.gene_type.eq('protein_coding')].copy()
    nuclear = coding[coding.chrom.isin(['chr'+str(i) for i in range(1,23)]+['chrX','chrY'])]
    observed = set(data.gene_id) & set(nuclear.gene_id)
    by_symbol = nuclear.groupby('gene_name').gene_id.agg(set).to_dict()
    annotations = []
    for row in ref.itertuples(index=False):
        listed = set(row.EnsemblGeneID_mapping_version_20200130.split('|'))
        old = listed & observed
        exact = by_symbol.get(row.Symbol,set()) & observed
        candidates = exact | old
        if row.Symbol.startswith('MT-'):
            status, chosen = 'mtDNA', set()
        elif len(exact)==1:
            status, chosen = 'symbol', exact
        elif len(candidates)==1:
            status, chosen = 'stable_id', candidates
        else:
            status, chosen = ('ambiguous' if candidates else 'unobserved'), set()
        annotations.append((row.Symbol, '|'.join(sorted(listed)), '|'.join(sorted(chosen)),
                            '|'.join(sorted(candidates-chosen)), status))
    audit = pd.DataFrame(annotations,columns=['symbol','reference_ids','selected_id','excluded_alternate_ids','status'])
    chosen = audit.loc[audit.selected_id.ne(''),'selected_id']
    excluded = set('|'.join(audit.excluded_alternate_ids).split('|')) - {''}
    if chosen.duplicated().any() or set(chosen)&excluded or audit.status.eq('mtDNA').sum()!=13:
        raise ValueError('Ambiguous inventory assignment')
    joined = data[data.gene_id.isin(observed-excluded)].copy()
    joined['mito'] = joined.gene_id.isin(chosen)
    return joined, audit

def meddiff(g):
    med = g.groupby('mito').beta_deltaTE.median()
    return med.at[True]-med.at[False]

def expression_sensitivity(g):
    # Match the comparator distribution to the MitoCarta proportions across abundance deciles.
    strata = pd.qcut(g.baseMean,10,duplicates='drop')
    counts = pd.crosstab(strata,g.mito).reindex(columns=[False,True],fill_value=0)
    if ((counts[True]>0)&(counts[False]==0)).any():
        raise ValueError('Expression stratum has no comparison genes')
    controls=g[~g.mito].copy()
    weights=strata.loc[controls.index].map((counts[True]/counts[False]).to_dict()).astype(float)
    order=controls.beta_deltaTE.argsort()
    v=controls.beta_deltaTE.iloc[order].to_numpy()
    w=weights.iloc[order].to_numpy().cumsum()
    return g.loc[g.mito,'beta_deltaTE'].median()-v[np.searchsorted(w,w[-1]/2)]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=ROOT)
    p.add_argument('--master',type=Path)
    p.add_argument('--universe',type=Path,help='GENCODE protein-coding universe')
    p.add_argument('--base-table',type=Path,help='Optional full Step 05 model table, including baseMean')
    a=p.parse_args()
    g,audit=load_inputs(a.master or a.root.parent/'05_tables'/META, a.root/'02_ref/11_Human_MitoCarta3_reference.tsv',
                        a.universe or a.root.parent/'02_ref/rebuild/gene_universe_analysis_included.tsv')
    if not a.base_table:
        default_base=a.root.parent/'05_tables/05_nbglm_deltaTE_master.tsv'
        if default_base.is_file():
            a.base_table=default_base
    if a.base_table:
        keys=['batch','contrast_id','gene_id']
        base=pd.read_csv(a.base_table,sep='\t',usecols=keys+['baseMean','log2FC_deltaTE'])
        g=g.merge(base,on=keys,how='left',validate='one_to_one')
        if not np.isfinite(g.baseMean).all() or not g.baseMean.ge(0).all() or not np.allclose(g.beta_deltaTE,g.log2FC_deltaTE,atol=1e-8,rtol=0):
            raise ValueError('Full abundance table does not match the effect universe')
    counts=g.groupby('gene_id').batch.nunique()
    shared=set(counts[counts==12].index)
    records=[]
    for (batch,contrast),group in g.groupby(['batch','contrast_id'],sort=True):
        common=group[group.gene_id.isin(shared)]
        mito=group[group.mito]
        rest=group[~group.mito]
        row=dict(batch=batch,contrast_id=contrast,study=contrast.split('_')[0],
                 n_mito=len(mito),n_other=len(rest),median_mito=mito.beta_deltaTE.median(),
                 median_other=rest.beta_deltaTE.median(),difference=meddiff(group),
                 common_n_mito=int(common.mito.sum()),common_n_other=int((~common.mito).sum()),
                 common_difference=meddiff(common))
        if a.base_table:
            row['baseMean_matched_difference']=expression_sensitivity(group)
        records.append(row)
    result=pd.DataFrame(records)
    folder=a.root/'07_matrices'
    figdir=a.root/'10_figprep/11_nuclear_mitocarta'
    folder.mkdir(exist_ok=True,parents=True)
    figdir.mkdir(exist_ok=True,parents=True)
    result.to_csv(folder/'11a_nuclear_medians.tsv',sep='\t',index=False)
    audit.to_csv(folder/'11a_mitocarta_id_audit.tsv',sep='\t',index=False)
    fig,ax=plt.subplots(figsize=(7.8,5.1))
    y=np.arange(len(result))
    ax.axvline(0,color='#79838A',lw=.9)
    ax.scatter(result.difference,y-.12,color='#007D80',s=36,label='All evaluable genes')
    ax.scatter(result.common_difference,y+.12,facecolors='none',edgecolors='#804D73',s=34,label='Genes evaluable in every contrast')
    if a.base_table:
        ax.scatter(result.baseMean_matched_difference,y,marker='x',s=25,color='#243A52',label='Abundance-matched background')
    ax.set_yticks(y,[f'{name}   {study}' for name,study in zip(LABELS,result.study)],fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel('Difference in median RNA-adjusted footprint change (log₂)')
    ax.spines[['right','top','left']].set_visible(False)
    ax.tick_params(axis='y',length=0)
    ax.legend(loc='upper center',bbox_to_anchor=(.45,-.13),ncols=2,frameon=False,fontsize=8)
    fig.subplots_adjust(left=.37,right=.97,top=.98,bottom=.20)
    for ext in ['pdf','png']:
        fig.savefig(figdir/f'11a_nuclear_medians.{ext}',dpi=200,bbox_inches='tight')
    print(result.to_string(index=False))
    print(audit.status.value_counts().to_string())

if __name__=='__main__':
    main()

