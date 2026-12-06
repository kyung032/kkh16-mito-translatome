#!/usr/bin/env python3
"""Executable Step 13 rebuild. Run this ZIP directly with Python 3."""
import argparse
import hashlib
import io
import json
import platform
import shutil
import sys
import traceback
import zipfile
from datetime import datetime
from pathlib import Path

try:
    import numpy as np
    import pandas as pd
    import matplotlib
except ImportError as exc:
    raise SystemExit('Missing Python dependency: '+str(exc)+'\nInstall: python3 -m pip install numpy pandas matplotlib')

import input_reader as reader
import analysis as A
import plots as P

VERSION = '13-figure2-individual-20261127-v3'
SHORT = {'batch_06':'ER','batch_11':'Inflammatory','batch_15':'Nutrient'}

def save(df,path):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    df.to_csv(path,sep='\t',index=False,na_rep='NA')

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def text_resource(name):
    return reader.embedded(name).decode('utf8')

def audit_variants(filters_by_tag, out):
    merged=[]
    for tag,f in filters_by_tag.items():
        q=f.copy();q['variant']=tag;merged.append(q)
    allf=pd.concat(merged,ignore_index=True)
    save(allf,out/'tables/13a_all_gene_filters.tsv')
    state=allf.pivot(index=['batch','gene'],columns='variant',values='pass').reset_index()
    save(state,out/'tables/13a_gene_membership_across_variants.tsv')
    rows=[]
    for tier in ['accepted','core']:
        for cut in [20,65]:
            raw=filters_by_tag[f'{tier}_all_min{cut}']
            masked=filters_by_tag[f'{tier}_mask10486_min{cut}']
            z=raw[['batch','gene','min_reads','pass']].merge(
                masked[['batch','gene','min_reads','pass']],on=['batch','gene'],
                suffixes=('_raw','_masked'),validate='one_to_one')
            z['tier']=tier;z['cutoff']=cut
            z['common_pass']=z.pass_raw & z.pass_masked
            z['membership_changed']=z.pass_raw.ne(z.pass_masked)
            rows.append(z)
    save(pd.concat(rows,ignore_index=True),out/'tables/13a_mask_gene_membership_audit.tsv')

def install_source(root):
    scripts=root/'03_scripts'
    scripts.mkdir(parents=True,exist_ok=True)
    dest=scripts/'13_figure2_code'
    names=['__main__.py','analysis.py','plots.py','input_reader.py','selftest.py',
           'figure2a_style.py','library_map.tsv','step10a_reference.tsv',
           'real_nutrient_profiles.tsv.gz','README.txt','METHODS.md','REFERENCE_MAPPING.md']
    if dest.exists() and any(not (dest/n).is_file() or (dest/n).read_bytes()!=reader.embedded(n) for n in names):
        old=root/'99_archive'/('13_figure2_code_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
        old.parent.mkdir(parents=True,exist_ok=True);shutil.copytree(dest,old)
    dest.mkdir(parents=True,exist_ok=True)
    for name in names:(dest/name).write_bytes(reader.embedded(name))
    wrapper='''#!/usr/bin/env python3
from pathlib import Path
import runpy, sys
code = Path(__file__).resolve().parent / "13_figure2_code"
sys.path.insert(0, str(code))
sys.argv[0] = str(code / "__main__.py")
runpy.run_path(sys.argv[0], run_name="__main__")
'''
    entry=scripts/'13_figure2.py'
    if entry.exists() and entry.read_text()!=wrapper:
        backup=root/'99_archive'/('13_figure2_entry_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.py')
        backup.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(entry,backup)
    entry.write_text(wrapper,encoding='utf8')
    return entry

def render_a_if_present(root,writer):
    path=root/'07_matrices'/'05_chrM_joint_model_results.long.tsv'
    if not path.is_file():return
    import figure2a_style as F
    model=F.read_model(path)
    panel=F.Layout(178,105.5);F.render_effects(panel,model,range(3))
    panel.fig._step13_assembly=True
    writer.save(panel.fig,'panels/Figure_2a_gene_effects.pdf','13A_gene_effects','upstream_Step05')
    for i,b in enumerate(A.BATCHES):
        panel=F.Layout(68.8,109);F.render_effects(panel,model,[i],True)
        for item in list(panel.fig.texts):
            if item.get_text() in ['a','b','c'] and item.get_fontsize()>11:item.remove()
        panel.fig._step13_assembly=True
        writer.save(panel.fig,f'individual/Figure_2a_gene_effects_{SHORT[b]}.pdf','13A_gene_effects','upstream_Step05')

def publish_result(staging, parent, root, stamp):
    """Replace the stable output only after a completed build, preserving the old one."""
    staging,parent,root=Path(staging),Path(parent),Path(root)
    A.ensure((staging/'13_COMPLETE.txt').is_file(),'Refusing to publish an incomplete result folder')
    stable=parent/'13_figure2'
    backup=None
    if stable.exists():
        backup=root/'99_archive'/('13_figure2_'+stamp)
        backup.parent.mkdir(parents=True,exist_ok=True)
        A.ensure(not backup.exists(),'Backup path unexpectedly exists')
        shutil.move(str(stable),str(backup))
    try:staging.replace(stable)
    except Exception:
        if backup is not None and not stable.exists():shutil.move(str(backup),str(stable))
        raise
    return stable

def run(root, out_base=None, no_archive=False, review_books=False):
    root=Path(root).expanduser().resolve()
    A.ensure(root.is_dir(),'Analysis root does not exist: '+str(root))
    mapping=pd.read_csv(io.BytesIO(reader.embedded('library_map.tsv')),sep='\t')
    reference=pd.read_csv(io.BytesIO(reader.embedded('step10a_reference.tsv')),sep='\t')
    A.ensure(len(mapping)==24 and not mapping.duplicated(['batch','sample_id']).any(),
             'Packaged library map is invalid')
    print('[13A] Checking the existing 09C/09D inputs and aggregating technical runs...',flush=True)
    genes,qc,libs,offsets,runqc,paths=reader.load_inputs(root,mapping)
    A.ensure(np.isfinite(libs[['p_site_count','core_count']].to_numpy()).all(), 'Non-finite counts')
    A.ensure((libs.core_count.le(libs.p_site_count)).all(),'Core counts exceed accepted counts')
    A.ensure(np.equal(libs.p_site_count,np.floor(libs.p_site_count)).all(),'Non-integer P-site counts')
    grid,sites,libraries=reader.make_profiles(genes,qc,libs)
    raw=A.profiles(grid,'accepted',False)
    check=reader.validate10(raw,mapping,reference)
    A.ensure(len(check)==702 and check['pass'].all(),
             'Step 10A mismatch. Original nutrient region counts must match all 702 reference rows; no output created.')
    # Cross-check the unchanged normalization/polarity against the reviewed implementation.
    basef,_,_=A.filter_genes(raw,20)
    modern=A.bins(raw,basef,20)
    legacy,_,_=reader.bin_data(raw,20,20)
    chk=modern.merge(legacy,on=A.K+['bin'],suffixes=('_new','_old'),validate='one_to_one')
    A.ensure(len(chk)==len(legacy) and np.allclose(chk.relative_density_new,chk.relative_density_old,equal_nan=True),
             'Legacy density cross-check failed')
    newp,_,_,_=A.polarity(raw,20,0)
    oldp,_,_=reader.polarity_data(raw,20,0)
    chk=newp.merge(oldp,on=A.K,suffixes=('_new','_old'),validate='one_to_one')
    A.ensure(len(chk)==len(oldp) and np.allclose(chk.polarity_new,chk.polarity_old,equal_nan=True),
             'Legacy polarity cross-check failed')
    parent=Path(out_base).expanduser().resolve() if out_base else root/'10_figprep'
    stamp=datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    out=parent/('.13_figure2_build_'+stamp)
    out.mkdir(parents=True,exist_ok=False)
    writer=None
    try:
        print('[13A] 24 run totals and 702 Step 10A reference rows passed.',flush=True)
        save(check,out/'qc/13a_step10a_validation.tsv')
        save(runqc,out/'qc/13a_run_totals_qc.tsv')
        save(mapping,out/'qc/13a_run_library_map.tsv')
        save(libraries,out/'qc/13a_libraries.tsv')
        save(genes,out/'qc/13a_annotation.tsv')
        save(sites,out/'qc/13a_cds_coordinates_1nt.tsv')
        save(offsets,out/'qc/13a_offset_classes.tsv')
        # Full count grid is retained, so every gene and either CDS anchor can be replotted.
        keep=['batch','library_id','condition','gene','position1','align_strand','cds_nt','length',
              'overlap','p_site_count','core_count']
        save(grid[keep],out/'tables/13a_full_1nt_library_counts.tsv.gz')
        for name in ['METHODS.md','REFERENCE_MAPPING.md','README.txt']:
            (out/name).write_text(text_resource(name),encoding='utf8')
        meta={'version':VERSION,'analysis_root':str(root),'created':datetime.now().isoformat(),
              'python':platform.python_version(),'pandas':pd.__version__,'numpy':np.__version__,
              'matplotlib':matplotlib.__version__,
              'input_files':{k:{'path':str(p),'size_bytes':p.stat().st_size,'sha256':sha256(p)} for k,p in paths.items()},
              'primary_variant':'accepted_all_min20','primary_bins':20,
              'technical_runs':24,'libraries_by_condition':libraries.groupby(['batch','condition']).size().reset_index(name='n').to_dict('records'),
              'coordinate_note':'Feature starts converted from 0-based to 1-based; strand-oriented CDS positions; any mtCDS overlap excluded.',
              'normalization_note':'Preserves previous Step 13 annotated-CDS-length density; additionally exports eligible-length density and fractions.',
              'interpretation':'Descriptive occupancy distributions. No inference of translation rate, physical displacement, or proven stalling; no p values.'}
        (out/'qc/13a_provenance.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False),encoding='utf8')
        writer=P.Writer(out,review_books)
        render_a_if_present(root,writer)
        for metric in ['density','polarity','fraction']:
            for orient in ['vertical','horizontal']:
                writer.save(P.colorbar_only(metric,orient),f'colorbars/13_{metric}_{orient}.pdf','colorbar',metric)
        filters_by_tag={};anchor_members=[];pol_by_tag={};region_by_tag={}
        # Put the primary unmasked accepted variant first in the main and all-version books.
        for tier,mask in [('accepted',False),('accepted',True),('core',False),('core',True)]:
            prof=A.profiles(grid,tier,mask)
            basic=f'{tier}_'+('mask10486' if mask else 'all')
            for cut in [20,65]:
                tag=f'{basic}_min{cut}'
                primary=tag=='accepted_all_min20'
                sub=P.subtitle(tier,mask,cut)
                print('[13B-F]',tag,flush=True)
                filters,counts,_=A.filter_genes(prof,cut)
                filters_by_tag[tag]=filters
                save(filters,out/f'tables/13a_gene_filter_{tag}.tsv')
                save(counts,out/f'tables/13a_library_gene_counts_{tag}.tsv')
                writer.save(P.filter_overview(filters,sub),f'13A_filters/13a_{tag}.pdf','13A',tag)
                for nb in [20,10]:
                    b=A.bins(prof,filters,nb)
                    save(b,out/f'tables/13b_bins{nb}_{tag}.tsv.gz')
                    ml,mm=A.metagene(b)
                    save(ml,out/f'tables/13b_metagene_library_bins{nb}_{tag}.tsv')
                    save(mm,out/f'tables/13b_metagene_mean_bins{nb}_{tag}.tsv')
                    d=A.differences(b,'relative_density',['bin'])
                    pp=A.differences(b,'fraction_pct',['bin'])
                    save(d,out/f'tables/13e_relative_density_bins{nb}_{tag}.tsv')
                    save(pp,out/f'tables/13e_fraction_pp_bins{nb}_{tag}.tsv')
                    writer.save(P.metagene(ml,mm,nb,sub),f'13B_metagene/13b_bins{nb}_{tag}.pdf','13B',tag,main=primary and nb==20)
                    writer.save(P.heatmaps(d,nb,sub),f'13E_position/13e_bins{nb}_{tag}.pdf','13E',tag,main=primary and nb==20)
                    # Percentage-point maps provide the literal occupancy-fraction scale.
                    writer.save(P.heatmaps(pp,nb,sub,metric='fraction'),f'13E_position/13e_fraction_pp_bins{nb}_{tag}.pdf','13E_fraction',tag)
                    if primary and nb==20:
                        writer.save(P.heatmaps(d,nb,sub),'panels/Figure_2b_CDS_position.pdf','13B_assembly',tag)
                        writer.save(P.metagene(ml,mm,nb,sub),'panels/13_global_CDS_metagene.pdf','13B_assembly',tag)
                        for batch in A.BATCHES:
                            short=SHORT[batch]
                            writer.save(P.heatmaps(d,nb,sub,batches=[batch]),f'individual/Figure_2b_CDS_position_{short}.pdf','13B_assembly',tag)
                            writer.save(P.metagene(ml,mm,nb,sub,batches=[batch]),f'individual/13_global_CDS_metagene_{short}.pdf','13B_assembly',tag)
                for trim in [0,15]:
                    p,delta,pf,pc=A.polarity(prof,cut,trim)
                    save(p,out/f'tables/13d_polarity_library_trim{trim}_{tag}.tsv')
                    save(delta,out/f'tables/13d_delta_polarity_trim{trim}_{tag}.tsv')
                    save(pf,out/f'tables/13d_gene_filter_trim{trim}_{tag}.tsv')
                    save(pc,out/f'tables/13d_library_gene_counts_trim{trim}_{tag}.tsv')
                    writer.save(P.polarity_heat(delta,sub,trim),f'13D_polarity/13d_delta_trim{trim}_{tag}.pdf','13D',tag,main=primary and trim==0)
                    writer.save(P.polarity_libraries(p,sub,trim),f'13D_polarity/13d_libraries_trim{trim}_{tag}.pdf','13D_libraries',tag)
                    if trim==0:
                        pol_by_tag[tag]=delta
                        if primary:primary_pol=delta
                    if primary and trim==0:
                        writer.save(P.polarity_heat(delta,sub,trim),'panels/13_delta_polarity.pdf','13D_assembly',tag)
                        for batch in A.BATCHES:
                            writer.save(P.polarity_heat(delta,sub,trim,batches=[batch]),f'individual/13_delta_polarity_{SHORT[batch]}.pdf','13D_assembly',tag)
                            writer.save(P.polarity_libraries(p,sub,trim,batches=[batch]),f'individual/13_library_polarity_{SHORT[batch]}.pdf','13D_assembly',tag)
                for width in [30,21,15]:
                    reg=A.regions(prof,filters,width)
                    delta=A.differences(reg,'percent_gene',['region'])
                    save(reg,out/f'tables/13f_regions{width}_library_{tag}.tsv')
                    save(delta,out/f'tables/13f_regions{width}_delta_{tag}.tsv')
                    end=delta.loc[delta.region.isin(['start','end'])]
                    writer.save(P.end_heat(end,sub,width),f'13F_end_occupancy/13f_ends{width}_{tag}.pdf','13F',tag,main=primary and width==30)
                    if width==30:region_by_tag[tag]=delta
                    if primary and width==30:
                        writer.save(P.end_heat(end,sub,width),'panels/13_start_end_30nt_occupancy.pdf','13F_assembly',tag)
                        for batch in A.BATCHES:
                            writer.save(P.end_heat(end,sub,width,batches=[batch]),f'individual/13_start_end_30nt_{SHORT[batch]}.pdf','13F_assembly',tag)
                for mode in ['paired','complete','available']:
                    nt,al,avg,gc=A.aligned(prof,filters,60,mode)
                    save(nt[[c for c in A.K+['anchor','offset_nt','cds_nt','position1','count','total','relative_density'] if c in nt]],
                         out/f'tables/13c_anchor60_gene_{mode}_{tag}.tsv.gz')
                    save(al,out/f'tables/13c_anchor60_library_{mode}_{tag}.tsv')
                    save(avg,out/f'tables/13c_anchor60_mean_{mode}_{tag}.tsv')
                    save(gc,out/f'tables/13c_anchor60_membership_{mode}_{tag}.tsv')
                    gc['variant']=tag;anchor_members.append(gc)
                    writer.save(P.aligned(al,avg,sub,60,mode),f'13C_start_end/13c_anchor60_{mode}_{tag}.pdf','13C',tag,main=primary and mode=='paired')
                    if primary and mode=='paired':
                        for anchor in ['start','end']:
                            writer.save(P.aligned(al,avg,sub,60,mode,anchors=[anchor]),f'panels/13_{anchor}_aligned.pdf','13C_assembly',tag)
                            for batch in A.BATCHES:
                                writer.save(P.aligned(al,avg,sub,60,mode,batches=[batch],anchors=[anchor]),f'individual/13_{anchor}_aligned_{SHORT[batch]}.pdf','13C_assembly',tag)
            # Every gene is shown; profiles use min20 eligibility labels, including failures.
            f20=filters_by_tag[f'{basic}_min20']
            for gene in A.GENES:
                fig=P.gene_profile(prof,gene,P.subtitle(tier,mask),f20)
                writer.save(fig,f'13G_all_genes/13g_{gene}_{basic}.pdf','13G',basic)
                if tier=='accepted' and not mask:
                    for batch in A.BATCHES:
                        fig=P.gene_profile(prof,gene,P.subtitle(tier,mask,20),f20,batches=[batch])
                        writer.save(fig,f'individual/13_profile_{gene}_{SHORT[batch]}.pdf','13G_assembly',basic)
        audit_variants(filters_by_tag,out)
        save(pd.concat(anchor_members,ignore_index=True),out/'tables/13c_all_anchor_membership.tsv')
        # Raw/masked metrics compared by gene with membership changes explicitly retained.
        for name,store,keys in [('polarity',pol_by_tag,['batch','gene']),
                               ('ends30',region_by_tag,['batch','gene','region'])]:
            for tier in ['accepted','core']:
                for cut in [20,65]:
                    x=store[f'{tier}_all_min{cut}'];y=store[f'{tier}_mask10486_min{cut}']
                    comp=x.merge(y,on=keys,how='outer',suffixes=('_raw','_masked'),indicator=True)
                    save(comp,out/f'tables/13h_mask_comparison_{name}_{tier}_min{cut}.tsv')
        f=filters_by_tag['accepted_all_min20']
        peaks=A.peak_metrics(raw,f)
        selected,rank=A.select_examples(primary_pol,peaks,f)
        save(rank,out/'tables/13g_example_ranking.tsv')
        save(selected,out/'tables/13g_selected_examples.tsv')
        print('[13G] Rendering example candidates; all 13 genes remain available.',flush=True)
        for i,r in selected.iterrows():
            fig=P.gene_profile(raw,r.gene,P.subtitle('accepted',False,20),f,
                               highlight=r.example_type+' in '+P.LABEL[r.batch])
            writer.save(fig,f'13G_examples/13g_example{i+1}_{r.batch}_{r.gene}.pdf','13G_example','accepted_all_min20',main=True)
        writer.close();writer=None
        # Explicit record of which result families are supplied and what Step 13 does not recalculate.
        lines=['Step 13 distribution analysis completed.',
               'Step 09C/09D coordinates and accepted classes retained.',
               'Step 10A region count validation: 702/702 passed.',
               'Legacy relative density and full-CDS polarity cross-checks passed.',
               'Primary: accepted, all positions, min20, 20 bins.',
               'End-aligned profiles use annotated CDS ends, not inferred mature stop codons.',
               'Gene-level RNA-adjusted DeltaTE/OXPHOS results are upstream inputs and are not refitted here.',
               'No statistical significance or protein-synthesis-rate conclusions are assigned by this program.']
        (out/'13_COMPLETE.txt').write_text('\n'.join(lines)+'\n',encoding='utf8')
        records=[]
        for p in sorted(out.rglob('*')):
            if p.is_file():records.append({'file':str(p.relative_to(out)),'size_bytes':p.stat().st_size,'sha256':sha256(p)})
        save(pd.DataFrame(records),out/'00_file_checksums.tsv')
    except Exception:
        if writer:writer.close()
        (out/'13_INCOMPLETE.txt').write_text(traceback.format_exc(),encoding='utf8')
        raise
    out=publish_result(out,parent,root,stamp)
    entry=install_source(root)
    print('\n[완료] '+str(out),flush=True)
    print('개별 PDF: '+str(out/'individual'),flush=True)
    print('패널별 PDF: '+str(out/'panels'),flush=True)
    print('설치된 코드: '+str(entry),flush=True)
    if not no_archive:
        archive=out.parent/'13_figure2_results.zip'
        temporary=out.parent/('.13_figure2_results_'+stamp+'.zip')
        with zipfile.ZipFile(temporary,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for p in sorted(out.rglob('*')):
                if p.is_file():z.write(p,arcname=str(Path(out.name)/p.relative_to(out)))
        temporary.replace(archive)
        print('결과 ZIP: '+str(archive),flush=True)
    return out

def main():
    ap=argparse.ArgumentParser(description='KKH16 Step 13: library-based mtCDS occupancy, polarity, both CDS anchors and all-gene profiles.')
    ap.add_argument('--root',default='.',help='Existing 12_chrM_feature_analysis directory')
    ap.add_argument('--output-base',default=None,help='Optional parent for the fixed 13_figure2 result folder')
    ap.add_argument('--no-archive',action='store_true',help='Do not create the final upload ZIP')
    ap.add_argument('--review-books',action='store_true',help='Additionally save combined review books; individual PDFs are always generated')
    ap.add_argument('--self-test',action='store_true',help='Run bundled mathematical and real nutrient-profile checks; no project files modified')
    args=ap.parse_args()
    if args.self_test:
        from selftest import run_tests
        run_tests();return
    run(args.root,args.output_base,args.no_archive,args.review_books)

if __name__=='__main__':
    try:main()
    except Exception as exc:
        print('\n[오류] '+str(exc),file=sys.stderr)
        traceback.print_exc()
        sys.exit(1)
