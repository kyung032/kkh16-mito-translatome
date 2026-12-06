"""Step 11D. Rebuild the nuclear contrasts and Figure 1H from Step 05 and the 11C result ZIP."""
import argparse
import importlib
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

prev = importlib.import_module('11_nuclear_mitocarta')
ROOT = Path(__file__).resolve().parents[1]
BATCHES = prev.BATCHES
PRIMARY = [b for b in BATCHES if b not in ('batch_02','batch_05')]
LABELS = dict(zip(BATCHES,prev.LABELS))
KEY = ['batch','contrast_id','gene_id']
COEFS = ['baseMean','log2FC_deltaTE','lfcSE_deltaTE','log2FC_rna','log2FC_ribo']
COLS = ['gene_id',*COEFS,'pvalue_deltaTE','padj_deltaTE']
MAP = {'log2FC_deltaTE':'beta_deltaTE','lfcSE_deltaTE':'se_deltaTE','log2FC_rna':'beta_rna','log2FC_ribo':'beta_ribo'}


def check(ok,why):
    if not ok: raise ValueError(why)


def tab(z,name):
    with z.open(name) as f:
        return pd.read_csv(f,sep='\t')


def manuscript_table(table):
    def effect(v):
        return '—' if pd.isna(v) else f'{v:+.3f}'.replace('-', '−')
    def count(v):
        return '—' if pd.isna(v) else str(int(v))
    records = []
    for r in table.itertuples():
        mark = {'design only':' †','sensitivity only':' ‡','primary':''}[r.role]
        records.append([r.study, r.contrast + mark, count(r.n_mito), count(r.n_other),
                        effect(r.difference), effect(r.common_difference), effect(r.baseMean_matched_difference)])
    return pd.DataFrame(records, columns=['Study','Contrast','Mito n','Other n','All','Common','Matched'])


def make_plot(table,folder):
    fig,ax=plt.subplots(figsize=(7.7,4.8))
    primary=table[table.role.eq('primary')]
    y=np.arange(len(primary))
    for pos in y:
        if pos%2==0: ax.axhspan(pos-.48,pos+.48,color='#f1f4f4',lw=0,zorder=0)
    ax.axvline(0,lw=.9,color='#5e6669',zorder=1)
    ax.scatter(primary.difference,y-.17,s=33,color='#005d66',label='All evaluable genes',zorder=3)
    ax.scatter(primary.common_difference,y,s=31,facecolor='white',edgecolor='#74406d',linewidth=1.1,label='Common genes',zorder=3)
    ax.scatter(primary.baseMean_matched_difference,y+.17,s=29,color='#283641',marker='x',linewidth=1.1,label='Abundance-matched background',zorder=3)
    ax.set_yticks(y,[f'{LABELS[b]}   {s}' for b,s in zip(primary.batch,primary.study)],fontsize=9)
    ax.set_ylim(len(y)-.48,-.55)
    ax.xaxis.set_major_locator(MultipleLocator(.1))
    ax.set_xlabel('Difference in median RNA-adjusted footprint change (log₂)',fontsize=10)
    ax.spines[['top','right','left']].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=6)
    ax.tick_params(axis='x',labelsize=9)
    fig.legend(*ax.get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False,fontsize=8.8,columnspacing=1.2,handletextpad=.3)
    fig.subplots_adjust(left=.39,right=.98,top=.985,bottom=.20)
    for ext in ('png','pdf'):
        fig.savefig(folder/f'Figure_1H_nuclear_MitoCarta.{ext}',dpi=275,metadata={'Creator':'KKH16'} if ext=='pdf' else {})
    plt.close(fig)


def run(root,result_zip,base,meta,universe,reference,output=None,roles=None,step='11d'):
    if roles is None:
        roles = {b: ('primary' if b in PRIMARY else
                     'design only' if b == 'batch_02' else 'sensitivity only') for b in BATCHES}
    check(set(roles) == set(BATCHES), 'one role per contrast')
    check(set(roles.values()) <= {'primary', 'design only', 'sensitivity only'}, 'invalid contrast role')
    primary = {b for b, role in roles.items() if role == 'primary'}
    check(bool(primary), 'no primary contrasts')
    mat=(output/'matrices' if output else root/'07_matrices/11d_nuclear_mitocarta')
    fig=(output/'figure' if output else root/'10_figprep/11_nuclear_mitocarta')
    mat.mkdir(parents=True,exist_ok=True); fig.mkdir(parents=True,exist_ok=True)
    old=pd.read_csv(base,sep='\t',usecols=KEY+COLS[1:]).sort_values(KEY).reset_index(drop=True)
    legacy=pd.read_csv(meta,sep='\t').sort_values(KEY).reset_index(drop=True)
    check(old[KEY].equals(legacy[KEY]) and not old.duplicated(KEY).any(),'Step 05/06 gene IDs')
    for name,new in MAP.items():
        check(np.allclose(old[name],legacy[new],atol=1e-8,rtol=0),'Step 05/06 coefficient '+name)
    nuclear,ids=prev.load_inputs(meta,reference,universe)
    inventory=nuclear[['gene_id','mito']].drop_duplicates()
    check(not inventory.gene_id.duplicated().any(),'ambiguous nuclear assignment')
    with ZipFile(result_zip) as z:
        check(z.testzip() is None,'Result ZIP CRC')
        audit=tab(z,'audit/11b_contrast_audit.tsv').set_index('batch',verify_integrity=True)
        runs=tab(z,'audit/11b_run_to_model.tsv')
        fits=tab(z,'11c_refit_summary.tsv').set_index('batch',verify_integrity=True)
        check(set(audit.index)==set(BATCHES) and set(fits.index)=={'batch_05','batch_06','batch_08'},'reviewed batch set')
        check(primary <= set(audit.index[audit.min_experiments_per_cell>=2]),'primary library counts')
        check(len(runs)==144 and runs.run_accession.nunique()==140 and not runs.duplicated(['batch','run_accession']).any(),'run mapping')
        c18=set(runs.loc[(runs.batch=='batch_18')&(runs.condition=='control'),'run_accession'])
        c19=set(runs.loc[(runs.batch=='batch_19')&(runs.condition=='control'),'run_accession'])
        check(c18==c19 and len(c18)==4,'shared controls')
        dropped=runs.loc[runs.include_in_reviewed_contrast.eq(0),['batch','run_accession']]
        check(set(dropped.itertuples(index=False,name=None))=={('batch_05','SRR2075936'),('batch_05','SRR2075937')},'RocA controls')
        pieces=[]; qc=[]
        for b in BATCHES:
            ab=audit.loc[b]; original=old.loc[old.batch==b].copy()
            check(set(original.contrast_id)=={ab.contrast},'contrast identity '+b)
            if b=='batch_02': continue
            if b in fits.index:
                f=fits.loc[b]
                check(f.fit=='COMPLETED' and f.original_master_replay=='MATCH' and f.contrast==ab.contrast,b+' status')
                replay=tab(z,b+'/original_master_comparison.tsv')
                check(set(replay.field)==set(COLS[1:]) and len(replay)==7 and replay.status.eq('MATCH').all() and replay.n_common.eq(len(original)).all() and replay.gene_sets_identical.eq(1).all() and replay[['discordant_NA','outside_tolerance']].eq(0).all().all(),b+' replay')
                sample=tab(z,b+'/library_sample_table.tsv')
                rr=runs[(runs.batch==b)&(runs.include_in_reviewed_contrast==1)]
                rr=rr[['library','assay','condition']].drop_duplicates().copy()
                rr['assay']=rr.assay.map({'RNA-seq':'rna','Ribo-seq':'ribo'})
                check(set(rr.itertuples(index=False,name=None))==set(sample[['sample_id','assay_dir','condition']].itertuples(index=False,name=None)) and sample.sample_id.is_unique and len(sample)==f.n_libraries==ab.reviewed_experiments,b+' library design')
                sizes=tab(z,b+'/group_sizes.tsv')
                fitted={(r.assay2.lower(),r.condition2):r.n for r in sizes.itertuples()}
                check(fitted==sample.groupby(['assay_dir','condition']).size().to_dict(),b+' group sizes')
                coefs=tab(z,b+'/model_info.tsv')
                check(set(coefs.loc[coefs.coefficient_type.eq('interaction_deltaTE'),'coefficient_name'])=={'assay2Ribo.condition2stress'},b+' interaction')
                d=tab(z,b+'/deltaTE_results.tsv')[COLS].copy()
                check(len(d)==f.n_nonzero_genes and set(d.gene_id)<=set(original.gene_id),b+' corrected gene set')
                d['batch']=b;d['contrast_id']=ab.contrast
            else:
                d=original
            check(d.gene_id.is_unique and np.isfinite(d[COEFS]).all().all() and (d.baseMean>=0).all(),b+' finite effects')
            err=abs(d.log2FC_deltaTE-(d.log2FC_ribo-d.log2FC_rna)).max()
            check(err<1e-8,b+' interaction identity')
            qc.append(dict(batch=b,model_genes=len(d),model_unique_genes=d.gene_id.nunique(),p_missing=d.pvalue_deltaTE.isna().sum(),fdr_missing=d.padj_deltaTE.isna().sum(),max_interaction_error=err,previous_replay_max_abs=replay.max_absolute_difference.max() if b in fits.index else np.nan))
            pieces.append(d)
    data=pd.concat(pieces,ignore_index=True).rename(columns=MAP)
    g=data.merge(inventory,on='gene_id',how='inner',validate='many_to_one')
    main=g[g.batch.isin(primary)]
    shared=set(main.groupby('gene_id').batch.nunique().loc[lambda n:n==len(primary)].index)
    rec=[]
    for b in BATCHES:
        ab=audit.loc[b]
        r={'batch':b,'study':ab.contrast.split('_')[0],'contrast_id':ab.contrast,'contrast':LABELS[b],'role':roles[b]}
        for k in ['RNA_control','RNA_stress','RPF_control','RPF_stress']:r[k]=int(ab[k])
        if b!='batch_02':
            grp=g[g.batch==b]
            gs=grp.groupby('mito').beta_deltaTE
            r.update(n_mito=gs.size()[True],n_other=gs.size()[False],median_mito=gs.median()[True],median_other=gs.median()[False],difference=prev.meddiff(grp),baseMean_matched_difference=prev.expression_sensitivity(grp))
            if b in primary:
                cm=grp[grp.gene_id.isin(shared)]
                r.update(common_n_mito=cm.mito.sum(),common_n_other=(~cm.mito).sum(),common_difference=prev.meddiff(cm))
                wp=grp[grp.pvalue_deltaTE.notna()]
                r.update(n_with_wald_p=len(wp),difference_with_wald_p=prev.meddiff(wp))
        rec.append(r)
    table=pd.DataFrame(rec)
    table.to_csv(mat/f'{step}_nuclear_medians.tsv',sep='\t',index=False,na_rep='NA')
    pd.DataFrame(qc).to_csv(mat/f'{step}_model_qc.tsv',sep='\t',index=False,na_rep='NA')
    manuscript_table(table).to_csv(mat/'Table_1_nuclear_MitoCarta.tsv',sep='\t',index=False)
    make_plot(table,fig)
    print(table[['batch','role','n_mito','n_other','difference','common_difference','baseMean_matched_difference','difference_with_wald_p']].to_string(index=False))
    print('primary model rows / unique genes / nuclear MitoCarta',len(data[data.batch.isin(primary)]), data.loc[data.batch.isin(primary),'gene_id'].nunique(),main.loc[main.mito,'gene_id'].nunique())
    print('Common MitoCarta / other nuclear genes',int(table.common_n_mito.dropna().iloc[0]),int(table.common_n_other.dropna().iloc[0]))
    return table


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=ROOT)
    p.add_argument('--refit',required=True,type=Path)
    p.add_argument('--base',type=Path); p.add_argument('--meta',type=Path)
    p.add_argument('--universe',type=Path);p.add_argument('--reference',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args(); root=a.root.resolve()
    run(root,a.refit,a.base or root.parent/'05_tables/05_nbglm_deltaTE_master.tsv',
        a.meta or root.parent/'05_tables'/prev.META,a.universe or root.parent/'02_ref/rebuild/gene_universe_analysis_included.tsv',
        a.reference or root/'02_ref/11_Human_MitoCarta3_reference.tsv',a.output)

