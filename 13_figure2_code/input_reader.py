#!/usr/bin/env python3
"""Reviewed Step 09C/09D input reader and unchanged Step 10A cross-check."""
import argparse, io, sys, zipfile, hashlib, platform, json
from datetime import datetime
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BATCHES={'batch_06':'ER stress','batch_11':'Inflammatory stress','batch_15':'Nutrient stress'}
COLORS={'batch_06':'#d89d00','batch_11':'#dd741a','batch_15':'#4c963c'}
NEEDED={'counts':'07_matrices/09d_final_natmeta_psite_accepted_by_readclass.long.tsv.gz',
 'qc':'11_qc/09d_final_natmeta_psite_assignment_qc.tsv',
 'offsets':'07_matrices/09c_final_natmeta_off3_accepted_offsets.tsv',
 'annot':'05_feature_counts/04c_mt_mRNA_mt_rRNA_counts_wide.tsv'}
KEY=['batch','query_length','ref_span','cigar_class','off3']

def require(ok, msg):
    if not ok: raise ValueError(msg)

def embedded(name):
    local = Path(__file__).resolve().parent / name
    if local.is_file():
        return local.read_bytes()
    archive = getattr(globals().get('__loader__'), 'archive', None)
    if archive is None:
        archive = sys.argv[0]
    with zipfile.ZipFile(archive) as z:
        return z.read(name)

def tsv(path,**kw):return pd.read_csv(path,sep='\t',**kw)
def save(df,path):df.to_csv(path,sep='\t',index=False,na_rep='NA')

def genes_from_annotation(path):
    a=tsv(path,usecols=['feature_id','feature_class','start','end','strand'])
    a=a[a.feature_class.eq('mtCDS')].copy().rename(columns={'feature_id':'gene'})
    require(len(a)==13 and a.gene.nunique()==13,'Annotation must have exactly 13 unique mtCDS.')
    for c in ['start','end']:a[c]=pd.to_numeric(a[c],errors='raise').astype(int)
    a['start']=a.start+1  # input BED-like feature start: 0-based, end exclusive
    a=a.sort_values('start').reset_index(drop=True)
    require((a.start>=1).all() and (a.start<=a.end).all() and (a.end<=16569).all(),'Invalid chrM annotation bounds.')
    require(a.loc[a.strand.eq('-'),'gene'].tolist()==['MT-ND6'],'Expected MT-ND6 as sole reverse-strand mtCDS.')
    nd=a[a.gene.eq('MT-ND4L')].iloc[0]
    require((nd.start,nd.end)==(10470,10766),'Unexpected ND4L coordinates; inspect annotation version.')
    return a

def make_sites(genes):
    frames=[]
    for g in genes.itertuples(index=False):
        p=np.arange(g.start,g.end+1,dtype=int)
        d=p-g.start+1 if g.strand=='+' else g.end-p+1
        frames.append(pd.DataFrame({'gene':g.gene,'position1':p,'align_strand':g.strand,'cds_nt':d,'length':len(p)}))
    s=pd.concat(frames,ignore_index=True)
    # Same overlap convention as Step 10: any base shared by two annotated mtCDSs is excluded.
    s['overlap']=s.position1.duplicated(keep=False)
    return s

def load_inputs(root,mapping):
    paths={k:root/v for k,v in NEEDED.items()}
    missing=[str(p) for p in paths.values() if not p.is_file()]
    require(not missing,'Missing required inputs:\n'+'\n'.join(missing))
    genes=genes_from_annotation(paths['annot'])
    qc=tsv(paths['qc'])
    require({'sample_id','batch','condition','assigned_p_site_reads'}.issubset(qc.columns),'09D QC columns missing')
    qc=qc[qc.batch.isin(BATCHES)].copy()
    require(not qc.duplicated(['batch','sample_id']).any(),'Duplicate batch/sample in 09D QC')
    q=qc.merge(mapping,on=['batch','sample_id'],how='outer',indicator=True,validate='one_to_one',suffixes=('_qc','_map'))
    require(q._merge.eq('both').all(),'Run IDs differ from reviewed 24-run library map; inspect before proceeding.\n'+q[q._merge.ne('both')].to_string(index=False))
    require(q.condition_qc.eq(q.condition_map).all(),'Condition mismatch between 09D QC and reviewed library map')
    q=q.drop(columns=['_merge','condition_map']).rename(columns={'condition_qc':'condition'})
    off=tsv(paths['offsets']).rename(columns={'off3_mode':'off3'})
    require(set(KEY+['Final acceptance tier']).issubset(off.columns),'09C offset columns missing')
    off=off[off.batch.isin(BATCHES)][KEY+['Final acceptance tier']].copy()
    require(not off.duplicated(KEY).any(),'Duplicate 09C class keys')
    allowed={'Core accepted','Expanded accepted'}
    require(set(off['Final acceptance tier'].unique()).issubset(allowed),'Unexpected 09C tier value')
    cols=['batch','sample_id','condition','chr','position0','position1','align_strand','p_site_count','query_length','ref_span','cigar_class','off3']
    try: reader=pd.read_csv(paths['counts'],sep='\t',usecols=cols,chunksize=500000)
    except ValueError as e:raise ValueError('09D table schema differs from Step 10: '+str(e))
    sums=[]
    for chunk in reader:
        chunk=chunk[chunk.batch.isin(BATCHES)].copy()
        if chunk.empty:continue
        chunk=chunk.merge(off,on=KEY,how='left',validate='many_to_one')
        require(chunk['Final acceptance tier'].notna().all(),'A 09D class does not match an accepted 09C offset')
        require(chunk.chr.eq('chrM').all() and chunk.align_strand.isin(['+','-']).all(),'Invalid chr or strand')
        require(chunk.position1.eq(chunk.position0+1).all() and chunk.position1.between(1,16569).all(),'Invalid 0/1-based coordinate')
        require((chunk.p_site_count>0).all(),'Nonpositive P-site count in 09D')
        chunk=chunk.merge(mapping,on=['batch','sample_id'],how='left',validate='many_to_one',suffixes=('','_map'))
        require(chunk.library_id.notna().all() and chunk.condition.eq(chunk.condition_map).all(),'09D run mapping/condition mismatch')
        chunk['core_count']=chunk.p_site_count.where(chunk['Final acceptance tier'].eq('Core accepted'),0)
        cols2=['batch','sample_id','library_id','condition','align_strand','position1']
        sums.append(chunk.groupby(cols2,as_index=False)[['p_site_count','core_count']].sum())
    require(bool(sums),'No 09D P-site rows in selected batches')
    x=pd.concat(sums,ignore_index=True).groupby(['batch','sample_id','library_id','condition','align_strand','position1'],as_index=False)[['p_site_count','core_count']].sum()
    actual=x.groupby(['batch','sample_id']).p_site_count.sum().rename('observed').reset_index()
    verify=q.merge(actual,on=['batch','sample_id'],how='left',validate='one_to_one')
    require(verify.observed.notna().all() and verify.observed.eq(verify.assigned_p_site_reads).all(),'09D total does not match assignment QC; inspect input versions')
    for batch in BATCHES:
        require(set(q.loc[q.batch.eq(batch),'condition'])=={'control','stress'},f'{batch}: missing condition')
    libs=x.groupby(['batch','library_id','condition','align_strand','position1'],as_index=False)[['p_site_count','core_count']].sum()
    return genes,q,libs,off,verify,paths

def make_profiles(genes,q,libs):
    sites=make_sites(genes)
    m=q[['batch','sample_id','library_id','condition']].drop_duplicates()
    require(m.groupby(['batch','library_id']).condition.nunique().eq(1).all(),'Library crosses conditions')
    libraries=m[['batch','library_id','condition']].drop_duplicates().sort_values(['batch','condition','library_id'])
    grid=libraries.merge(sites,how='cross')
    grid=grid.merge(libs,on=['batch','library_id','condition','align_strand','position1'],how='left',validate='many_to_one')
    for c in ['p_site_count','core_count']:grid[c]=grid[c].fillna(0).astype(int)
    return grid,sites,libraries

def counts_and_shapes(grid,tier,mask_peak):
    src='p_site_count' if tier=='accepted' else 'core_count'
    g=grid.loc[~grid.overlap].copy()
    if mask_peak:g=g[~(g.batch.eq('batch_15') & g.gene.eq('MT-ND4L') & g.position1.eq(10486))].copy()
    g['count']=g[src].astype(float)
    keys=['batch','library_id','condition','gene']
    g['total']=g.groupby(keys)['count'].transform('sum')
    return g

def common_filter(g,cutoff,trim=0):
    z=g.copy()
    if trim:z=z[(z.cds_nt>trim)&(z.cds_nt<=z.length-trim)].copy()
    keys=['batch','library_id','condition','gene']
    counts=z.groupby(keys,as_index=False).agg(reads=('count','sum'))
    expected=g[['batch','library_id','condition']].drop_duplicates().groupby('batch').size()
    stats=counts.groupby(['batch','gene']).agg(n=('library_id','size'),min_reads=('reads','min'))
    stats['expected']=stats.index.get_level_values('batch').map(expected)
    stats['pass']=stats.n.eq(stats.expected)&stats.min_reads.ge(cutoff)
    counts=counts.merge(stats[['pass']].reset_index(),on=['batch','gene'],validate='many_to_one')
    return z,counts,stats.reset_index()

def bin_data(g,cutoff,n_bins):
    _,counts,stats=common_filter(g,cutoff)
    z=g.merge(counts[['batch','library_id','condition','gene','pass']],on=['batch','library_id','condition','gene'],validate='many_to_one')
    z=z[z['pass']].copy()
    if z.empty:return pd.DataFrame(),counts,stats
    z['bin']=((z.cds_nt-1)*n_bins//z.length).astype(int)+1
    keys=['batch','library_id','condition','gene','bin']
    b=z.groupby(keys,as_index=False).agg(count=('count','sum'),eligible_nt=('cds_nt','size'),total=('total','first'),length=('length','first'))
    b['relative_density']=b['count']/b.total*b.length/b.eligible_nt
    b['start_pct']=(b['bin']-1)*100/n_bins;b['end_pct']=b['bin']*100/n_bins
    return b,counts,stats

def polarity_data(g,cutoff,trim):
    z,counts,stats=common_filter(g,cutoff,trim)
    z=z.merge(counts[['batch','library_id','condition','gene','pass','reads']],on=['batch','library_id','condition','gene'],validate='many_to_one')
    z=z[z['pass']].copy()
    if z.empty:return pd.DataFrame(),counts,stats
    # Weights retain full annotated CDS endpoints, including when 15 nt ends are trimmed.
    z['weighted']=z['count']*(2*(z.cds_nt-1)/(z.length-1)-1)
    k=['batch','library_id','condition','gene']
    p=z.groupby(k,as_index=False).agg(weighted=('weighted','sum'),reads=('count','sum'))
    p['polarity']=p.weighted/p.reads
    return p,counts,stats

def start_data(g,cutoff):
    _,counts,stats=common_filter(g,cutoff)
    z=g.merge(counts[['batch','library_id','condition','gene','pass']],on=['batch','library_id','condition','gene'],validate='many_to_one')
    z=z[z['pass'] & z.cds_nt.le(60)].copy()
    if z.empty:return pd.DataFrame(),counts,stats
    z['relative_density']=z['count']/z.total*z.length
    return z[['batch','library_id','condition','gene','cds_nt','relative_density']],counts,stats

def segments(g):
    k=['batch','library_id','condition','gene'];out=[]
    for width in (15,21,30):
        q=g.copy()
        q['region']=np.where(q.cds_nt<=width,'start',np.where(q.cds_nt>q.length-width,'end','body'))
        a=q.groupby(k+['region'],as_index=False).agg(region_p_sites=('count','sum'),gene_p_sites=('total','first'),eligible_region_nt=('count','size'))
        base=q[k+['total']].drop_duplicates().rename(columns={'total':'gene_p_sites'})
        regions=pd.DataFrame({'region':['start','body','end']})
        base=base.merge(regions,how='cross')
        a=base.merge(a.drop(columns='gene_p_sites'),on=k+['region'],how='left',validate='one_to_one')
        a[['region_p_sites','eligible_region_nt']]=a[['region_p_sites','eligible_region_nt']].fillna(0)
        a['window_nt']=width
        a['percent_gene']=np.where(a.gene_p_sites>0,100*a.region_p_sites/a.gene_p_sites,np.nan)
        out.append(a)
    return pd.concat(out,ignore_index=True)

def validate10(g,mapping,reference):
    calc=segments(g)
    ref=reference.copy()
    ref=ref[ref.tier.eq('accepted_8')].merge(mapping[mapping.batch.eq('batch_15')][['sample_id','library_id']],on='sample_id',validate='many_to_one')
    keys=['library_id','condition','gene','window_nt','region']
    a=calc[calc.batch.eq('batch_15')][keys+['gene_p_sites','region_p_sites','eligible_region_nt']]
    b=ref[keys+['gene_p_sites','region_p_sites','eligible_region_nt']]
    x=a.merge(b,on=keys,how='outer',suffixes=('_13','_10'),indicator=True,validate='one_to_one')
    for c in ['gene_p_sites','region_p_sites','eligible_region_nt']:x[c+'_match']=x[c+'_13'].eq(x[c+'_10'])
    x['pass']=x._merge.eq('both') & x[[c+'_match' for c in ['gene_p_sites','region_p_sites','eligible_region_nt']]].all(axis=1)
    return x.drop(columns=['_merge'])
