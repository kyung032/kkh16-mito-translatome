"""Deterministic invariants and real nutrient ND4L/CO2 checks."""
import io
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import analysis as A
import input_reader as R

ANNOTATION=[('MT-ND1',3307,4262,'+'),('MT-ND2',4470,5511,'+'),
 ('MT-CO1',5904,7445,'+'),('MT-CO2',7586,8269,'+'),('MT-ATP8',8366,8572,'+'),
 ('MT-ATP6',8527,9207,'+'),('MT-CO3',9207,9990,'+'),('MT-ND3',10059,10404,'+'),
 ('MT-ND4L',10470,10766,'+'),('MT-ND4',10760,12137,'+'),
 ('MT-ND5',12337,14148,'+'),('MT-ND6',14149,14673,'-'),('MT-CYB',14747,15887,'+')]

def mapping():
    return pd.read_csv(io.BytesIO(R.embedded('library_map.tsv')),sep='\t')

def real_grid():
    d=pd.read_csv(io.BytesIO(R.embedded('real_nutrient_profiles.tsv.gz')),sep='\t',compression='gzip')
    k=['sample_id','condition','gene','position1','cds_nt','align_strand','overlap']
    a=d.loc[d.tier.eq('accepted_8'),k+['p_sites']].rename(columns={'p_sites':'p_site_count'})
    c=d.loc[d.tier.eq('core_4'),k+['p_sites']].rename(columns={'p_sites':'core_count'})
    a=a.merge(c,on=k,validate='one_to_one')
    m=mapping()
    a=a.merge(m,on=['sample_id','condition'],validate='many_to_one')
    a['length']=a.groupby('gene').cds_nt.transform('max')
    return a

def synthetic_fixture(root):
    """Make clearly synthetic raw inputs for integration tests; never used as real data."""
    root=Path(root)
    for folder in ['07_matrices','11_qc','05_feature_counts','03_scripts']:
        (root/folder).mkdir(parents=True,exist_ok=True)
    m=mapping();classes=[];rows=[];qc=[]
    for batch in A.BATCHES:
        for length,tier in [(30,'Core accepted'),(31,'Expanded accepted')]:
            classes.append({'batch':batch,'query_length':length,'ref_span':length,
                            'cigar_class':'exactM_only','off3_mode':12,'Final acceptance tier':tier})
    for run in m.itertuples(index=False):
        total=0
        for gi,(gene,start,end,strand) in enumerate(ANNOTATION):
            length=end-start+1
            locations=sorted(set([1,8,17,30,60,length//3,length//2,length-59,length-20,length]))
            for nt in locations:
                pos=start+nt-1 if strand=='+' else end-nt+1
                for readlen,factor in [(30,3),(31,1)]:
                    count=(gi%4+2)*factor
                    if gene=='MT-ATP8':count=1
                    if run.condition=='stress':
                        if gi%2==0 and nt<=30:count*=2
                        if gi%2 and nt>length-60:count*=3
                    total+=count
                    rows.append({'batch':run.batch,'sample_id':run.sample_id,'condition':run.condition,
                        'chr':'chrM','position0':pos-1,'position1':pos,'align_strand':strand,
                        'p_site_count':count,'query_length':readlen,'ref_span':readlen,
                        'cigar_class':'exactM_only','off3':12})
        # A non-CDS count tests that total-QC validation is not restricted to CDSs.
        total+=5
        rows.append({'batch':run.batch,'sample_id':run.sample_id,'condition':run.condition,
                     'chr':'chrM','position0':999,'position1':1000,'align_strand':'+',
                     'p_site_count':5,'query_length':30,'ref_span':30,'cigar_class':'exactM_only','off3':12})
        qc.append({'sample_id':run.sample_id,'batch':run.batch,'condition':run.condition,
                   'assigned_p_site_reads':total})
    pd.DataFrame(rows).to_csv(root/R.NEEDED['counts'],sep='\t',index=False)
    pd.DataFrame(classes).to_csv(root/R.NEEDED['offsets'],sep='\t',index=False)
    pd.DataFrame(qc).to_csv(root/R.NEEDED['qc'],sep='\t',index=False)
    annot=pd.DataFrame([{'feature_id':g,'feature_class':'mtCDS','start':s-1,'end':e,'strand':st}
                        for g,s,e,st in ANNOTATION])
    annot.to_csv(root/R.NEEDED['annot'],sep='\t',index=False)
    return m

def check_math(grid):
    q=A.profiles(grid,'accepted',False)
    for cut in [20,65]:
        f,_,_=A.filter_genes(q,cut)
        for n in [10,20]:
            modern=A.bins(q,f,n);old,_,_=R.bin_data(q,cut,n)
            v=modern.merge(old,on=A.K+['bin'],suffixes=('_a','_b'),validate='one_to_one')
            A.ensure(len(v)==len(old),'Missing old bins in normalization check')
            A.ensure(np.allclose(v.relative_density_a,v.relative_density_b),'Legacy density differs')
        for trim in [0,15]:
            p,d,_,_=A.polarity(q,cut,trim);old,_,_=R.polarity_data(q,cut,trim)
            v=p.merge(old,on=A.K,suffixes=('_a','_b'),validate='one_to_one')
            A.ensure(len(v)==len(old) and np.allclose(v.polarity_a,v.polarity_b),'Legacy polarity differs')
            if len(d):A.ensure(np.allclose(d.delta_centroid_pct,50*d.delta),'Centroid/polarity identity failed')
        for mode in ['paired','complete','available']:
            a,l,mean,gc=A.aligned(q,f,60,mode)
            if len(a):
                s=a.loc[a.anchor.eq('start')]
                e=a.loc[a.anchor.eq('end')]
                A.ensure(s.offset_nt.eq(s.cds_nt-1).all(),'Incorrect start offset')
                A.ensure(e.offset_nt.eq(e.cds_nt-e.length).all(),'Incorrect end offset')
            if mode=='paired' and len(gc):
                x=gc.loc[gc.selected].groupby(['batch','gene']).anchor.nunique()
                A.ensure(x.eq(2).all(),'Paired anchor gene membership differs')
    # A deliberately removed entire bin must be NA; eligible zero-count bins stay zero.
    sample=q.iloc[[0]].copy()
    toy=pd.concat([sample]*100,ignore_index=True)
    toy['gene']='TOY';toy['cds_nt']=np.arange(1,101);toy['position1']=np.arange(1,101)
    toy['length']=100;toy['p_site_count']=0;toy['core_count']=0;toy['overlap']=False
    toy.loc[toy.cds_nt.eq(17),'p_site_count']=100
    toy=toy.loc[toy.cds_nt.gt(5)]
    qq=A.profiles(toy,'accepted',False);ff,_,_=A.filter_genes(qq,1);bb=A.bins(qq,ff,20)
    A.ensure(pd.isna(bb.loc[bb['bin'].eq(1),'relative_density'].iloc[0]),'Ineligible bin filled with zero')
    A.ensure(bb.loc[bb['bin'].eq(2),'relative_density'].iloc[0]==0,'Eligible zero bin was lost')
    pp,_,_,_=A.polarity(qq,1,0)
    A.ensure(np.allclose(pp.polarity,2*16/99-1),'Single-coordinate polarity formula failed')

def run_tests():
    count=0
    with tempfile.TemporaryDirectory(prefix='kkh16_step13_selftest_') as temp:
        root=Path(temp);m=synthetic_fixture(root)
        genes,qc,libs,off,verify,paths=R.load_inputs(root,m)
        A.ensure(len(verify)==24 and verify.observed.eq(verify.assigned_p_site_reads).all(), '24-run preflight failed')
        grid,sites,libraries=R.make_profiles(genes,qc,libs)
        A.ensure(len(libraries)==20,'Technical runs not aggregated to 20 independent libraries')
        nd6=sites.loc[sites.gene.eq('MT-ND6')]
        A.ensure(nd6.loc[nd6.cds_nt.eq(1),'position1'].iloc[0]==14673,'Reverse-strand 5-prime end failed')
        A.ensure(nd6.loc[nd6.cds_nt.eq(525),'position1'].iloc[0]==14149,'Reverse-strand 3-prime end failed')
        check_math(grid);count+=1
        bad=pd.read_csv(paths['qc'],sep='\t');bad.loc[0,'assigned_p_site_reads']+=1
        bad.to_csv(paths['qc'],sep='\t',index=False)
        try:R.load_inputs(root,m)
        except ValueError as e:A.ensure('QC' in str(e),'Unexpected preflight failure reason')
        else:raise AssertionError('Incorrect run total was accepted')
        count+=1
    real=real_grid();check_math(real);count+=1
    a=A.profiles(real,'accepted',False);f,_,_=A.filter_genes(a,20)
    r=A.regions(a,f,30);delta=A.differences(r,'percent_gene',['region'])
    value=delta.loc[delta.gene.eq('MT-ND4L')&delta.region.eq('start'),'delta'].iloc[0]
    A.ensure(np.isclose(value,21.063321,atol=1e-6),'Real ND4L raw start-fraction change differs')
    masked=A.profiles(real,'accepted',True);fm,_,_=A.filter_genes(masked,20)
    value2=A.differences(A.regions(masked,fm,30),'percent_gene',['region'])
    value2=value2.loc[value2.gene.eq('MT-ND4L')&value2.region.eq('start'),'delta'].iloc[0]
    A.ensure(np.isclose(value2,-4.000172,atol=1e-6),'Real ND4L masked start-fraction change differs')
    A.ensure(not masked.loc[masked.gene.eq('MT-ND4L'),'position1'].eq(10486).any(),'Mask coordinate remains')
    core=A.profiles(real,'core',False);fc,_,_=A.filter_genes(core,20)
    A.ensure(not fc.loc[fc.gene.eq('MT-ND4L'),'pass'].iloc[0],'Core ND4L filter should fail at 9 reads')
    count+=1
    # Compare every supplied real region count to the independent original Step 10A table.
    ref=pd.read_csv(io.BytesIO(R.embedded('step10a_reference.tsv')),sep='\t')
    ref=ref.loc[ref.tier.eq('accepted_8') & ref.gene.isin(['MT-ND4L','MT-CO2'])]
    ref=ref.merge(mapping()[['sample_id','library_id']],on='sample_id',validate='many_to_one')
    for width in [15,21,30]:
        got=A.regions(a,f,width)
        old=ref.loc[ref.window_nt.eq(width)]
        k=['library_id','condition','gene','window_nt','region']
        chk=got.merge(old,on=k,suffixes=('_new','_old'),validate='one_to_one')
        A.ensure(len(chk)==36,'Missing real nutrient region rows')
        for column in ['gene_p_sites','region_p_sites','eligible_region_nt']:
            A.ensure(np.allclose(chk[column+'_new'],chk[column+'_old'],equal_nan=True), 'Real Step 10A mismatch: '+column)
    count+=1
    print('PASS: '+str(count)+' test groups (raw-input QC, run aggregation, reverse coordinates,\n'
          '      missing versus zero, bin mass, legacy density/polarity, both CDS anchors,\n'
          '      real ND4L masking and 108 original nutrient-region count/length rows).')
