"""Step 13 distribution statistics. All calculations start from library P-sites."""
import numpy as np
import pandas as pd

BATCHES = ['batch_06', 'batch_11', 'batch_15']
GENES = ['MT-ND1','MT-ND2','MT-ND3','MT-ND4L','MT-ND4','MT-ND5','MT-ND6',
         'MT-CYB','MT-CO1','MT-CO2','MT-CO3','MT-ATP8','MT-ATP6']
K = ['batch','library_id','condition','gene']

def ensure(ok, message):
    if not bool(ok):
        raise ValueError(message)

def profiles(grid, tier, mask):
    """Preserve CDS coordinates, dropping overlaps and explicitly masked bases."""
    q = grid.loc[~grid.overlap].copy()
    if mask:
        q = q.loc[~(q.batch.eq('batch_15') & q.gene.eq('MT-ND4L') & q.position1.eq(10486))].copy()
    q['count'] = q['p_site_count' if tier == 'accepted' else 'core_count'].astype(float)
    q['total'] = q.groupby(K)['count'].transform('sum')
    q['eligible_cds_nt'] = q.groupby(K)['count'].transform('size')
    q['fraction_pct'] = np.where(q.total.gt(0), 100*q['count']/q.total, np.nan)
    # Keep the existing Step 13 definition; export a second, explicitly named scale.
    q['relative_density'] = np.where(q.total.gt(0), q['count']/q.total*q.length, np.nan)
    q['relative_density_eligible'] = np.where(q.total.gt(0), q['count']/q.total*q.eligible_cds_nt, np.nan)
    return q

def filter_genes(q, cutoff, trim=0):
    z = q.loc[q.cds_nt.gt(trim) & q.cds_nt.le(q.length-trim)].copy()
    expected = q[['batch','library_id','condition']].drop_duplicates().groupby('batch').size()
    universe = q[K+['length']].drop_duplicates()
    v = z.groupby(K, as_index=False).agg(reads=('count','sum'), eligible_nt=('count','size'))
    v = universe.merge(v, on=K, how='left', validate='one_to_one')
    v[['reads','eligible_nt']] = v[['reads','eligible_nt']].fillna(0)
    f = v.groupby(['batch','gene'], as_index=False).agg(
        n_libraries=('library_id','nunique'), min_reads=('reads','min'),
        max_reads=('reads','max'), min_eligible_nt=('eligible_nt','min'))
    f['expected_libraries'] = f.batch.map(expected)
    f['cutoff'] = int(cutoff)
    f['trim_nt'] = int(trim)
    f['pass'] = (f.n_libraries.eq(f.expected_libraries) & f.min_reads.ge(cutoff)
                 & f.min_eligible_nt.gt(0))
    f['reason'] = np.select([f.n_libraries.ne(f.expected_libraries), f.min_eligible_nt.le(0),
                             f.min_reads.lt(cutoff)],
                            ['missing_library','no_eligible_bases','below_read_threshold'], default='pass')
    v = v.merge(f[['batch','gene','pass']], on=['batch','gene'], validate='many_to_one')
    return f, v, z

def admitted(q, filters):
    return q.merge(filters.loc[filters['pass'],['batch','gene']], on=['batch','gene'],
                   how='inner', validate='many_to_one')

def summarize(d, keys, value):
    """Library values are the replicate units, never genes or technical runs."""
    out = d.groupby(keys, as_index=False).agg(mean=(value,'mean'), sd=(value,'std'),
                                             n_libraries=('library_id','nunique'))
    out['sem'] = out.sd/np.sqrt(out.n_libraries)
    return out

def bins(q, filters, n_bins):
    z = admitted(q, filters).copy()
    columns = K+['bin','count','eligible_nt','total','length','eligible_cds_nt',
                 'relative_density','relative_density_eligible','fraction_pct',
                 'start_pct','end_pct','first_cds_nt','last_cds_nt']
    if z.empty:
        return pd.DataFrame(columns=columns)
    z['bin'] = ((z.cds_nt-1)*n_bins//z.length).astype(int)+1
    b = z.groupby(K+['bin'], as_index=False).agg(count=('count','sum'),
        eligible_nt=('count','size'), first_cds_nt=('cds_nt','min'), last_cds_nt=('cds_nt','max'))
    all_bins = z[K+['total','length','eligible_cds_nt']].drop_duplicates().merge(
        pd.DataFrame({'bin':np.arange(1,n_bins+1)}), how='cross')
    b = all_bins.merge(b,on=K+['bin'],how='left',validate='one_to_one')
    b['eligible_nt'] = b.eligible_nt.fillna(0).astype(int)
    b['fraction_pct'] = 100*b['count']/b.total
    b['relative_density'] = b['count']/b.total*b.length/b.eligible_nt.replace(0,np.nan)
    b['relative_density_eligible'] = b['count']/b.total*b.eligible_cds_nt/b.eligible_nt.replace(0,np.nan)
    b['start_pct'] = (b['bin']-1)*100/n_bins
    b['end_pct'] = b['bin']*100/n_bins
    sums = b.groupby(K).fraction_pct.sum()
    ensure(np.allclose(sums,100), 'Binned fractions do not sum to 100 per library/gene')
    # The annotated-CDS scale intentionally preserves previous Step 13 values.
    norm = (b.relative_density*b.eligible_nt/b.length).groupby([b[k] for k in K]).sum()
    ensure(np.allclose(norm,1), 'Annotated-length density normalization failed')
    return b[columns]

def metagene(b):
    cols = ['batch','library_id','condition','bin','value','n_genes']
    if b.empty:
        return pd.DataFrame(columns=cols), pd.DataFrame()
    lib = b.groupby(['batch','library_id','condition','bin'],as_index=False).agg(
        value=('relative_density','mean'), n_genes=('relative_density','count'))
    avg = summarize(lib,['batch','condition','bin'],'value')
    nn = lib.groupby(['batch','condition','bin'],as_index=False).agg(
        min_genes=('n_genes','min'), max_genes=('n_genes','max'))
    return lib, avg.merge(nn,on=['batch','condition','bin'],validate='one_to_one')

def differences(d, value, extra):
    keys = ['batch','gene']+list(extra)
    if d.empty:
        return pd.DataFrame(columns=keys+['control','stress','delta'])
    s = d.groupby(keys+['condition'])[value].mean().unstack('condition')
    s = s.reindex(columns=['control','stress'])
    s['delta'] = s.stress-s.control
    return s.reset_index()

def polarity(q, cutoff, trim):
    filters, counts, z = filter_genes(q, cutoff, trim)
    z = admitted(z, filters).copy()
    cols = K+['weighted','reads','polarity','centroid_nt','centroid_pct']
    if z.empty:
        return pd.DataFrame(columns=cols), pd.DataFrame(), filters, counts
    z['weighted'] = z['count']*(2*(z.cds_nt-1)/(z.length-1)-1)
    p = z.groupby(K,as_index=False).agg(weighted=('weighted','sum'),reads=('count','sum'),
                                       length=('length','first'))
    p['polarity'] = p.weighted/p.reads
    p['centroid_nt'] = 1+(p.polarity+1)*(p.length-1)/2
    p['centroid_pct'] = 50*(p.polarity+1)
    ensure(p.polarity.between(-1-1e-12,1+1e-12).all(), 'Polarity outside [-1,1]')
    rows = []
    for (batch,gene), v in p.groupby(['batch','gene']):
        c = v.loc[v.condition.eq('control'),'polarity'].to_numpy()
        s = v.loc[v.condition.eq('stress'),'polarity'].to_numpy()
        cm = float(c.mean()) if len(c) else np.nan
        sm = float(s.mean()) if len(s) else np.nan
        delta = float(sm-cm)
        loov = [s.mean()-np.delete(c,i).mean() for i in range(len(c))] if len(c)>1 else []
        if len(s)>1:
            loov += [np.delete(s,i).mean()-c.mean() for i in range(len(s))]
        low,high = (min(loov),max(loov)) if loov else (np.nan,np.nan)
        rows.append({'batch':batch,'gene':gene,'control':cm,'stress':sm,
                     'delta':delta,'delta_centroid_pct':50*delta,'n_control':len(c),'n_stress':len(s),
                     'sem_control':c.std(ddof=1)/np.sqrt(len(c)) if len(c)>1 else np.nan,
                     'sem_stress':s.std(ddof=1)/np.sqrt(len(s)) if len(s)>1 else np.nan,
                     'loo_min_delta':low,'loo_max_delta':high,
                     'loo_sign_stable': bool((low>0 and delta>0) or (high<0 and delta<0))})
    return p, pd.DataFrame(rows), filters, counts

def aligned(q, filters, width, mode):
    """CDS-only anchors; 0=start nucleotide, 0=end nucleotide, respectively.

    available: all qualifying genes, variable eligible genes at each coordinate.
    complete: fixed, complete window per anchor, with gene sets reported separately.
    paired: same genes with complete windows at BOTH anchors in every library.
    Complete-window membership is recomputed after masking and explicitly audited.
    """
    z = admitted(q,filters).copy()
    rows = []
    for anchor in ['start','end']:
        v = z.loc[z.cds_nt.le(width) if anchor=='start' else z.cds_nt.gt(z.length-width)].copy()
        v['anchor'] = anchor
        v['offset_nt'] = v.cds_nt-1 if anchor=='start' else v.cds_nt-v.length
        rows.append(v)
    a = pd.concat(rows,ignore_index=True)
    if a.empty:
        return a, pd.DataFrame(columns=['batch','library_id','condition','anchor','offset_nt','value','n_genes']), pd.DataFrame(), pd.DataFrame(columns=['batch','gene','anchor','selected','mode','window_nt'])
    expected = q[['batch','library_id','condition']].drop_duplicates().groupby('batch').size()
    coverage = a.groupby(['batch','gene','anchor','library_id'],as_index=False).agg(
        eligible_window_nt=('cds_nt','nunique'))
    gc = coverage.groupby(['batch','gene','anchor'],as_index=False).agg(
        n_libraries=('library_id','nunique'), min_window_nt=('eligible_window_nt','min'))
    gc['complete'] = gc.n_libraries.eq(gc.batch.map(expected)) & gc.min_window_nt.eq(width)
    gc['selected'] = True
    if mode == 'complete':
        gc['selected'] = gc.complete
    elif mode == 'paired':
        pair = gc.groupby(['batch','gene'],as_index=False).agg(
            n_anchors=('anchor','nunique'), both_complete=('complete','all'))
        keep = pair.loc[pair.n_anchors.eq(2)&pair.both_complete,['batch','gene']]
        gc = gc.drop(columns='selected').merge(keep.assign(selected=True),on=['batch','gene'],
                                              how='left',validate='many_to_one')
        gc['selected'] = gc.selected.eq(True)
    elif mode != 'available':
        raise ValueError(mode)
    a = a.merge(gc[['batch','gene','anchor','selected']],on=['batch','gene','anchor'],validate='many_to_one')
    a = a.loc[a.selected].copy()
    lib = a.groupby(['batch','library_id','condition','anchor','offset_nt'],as_index=False).agg(
        value=('relative_density','mean'),n_genes=('gene','nunique'))
    avg = summarize(lib,['batch','condition','anchor','offset_nt'],'value') if len(lib) else pd.DataFrame()
    if len(lib):
        ng = lib.groupby(['batch','condition','anchor','offset_nt'],as_index=False).agg(
            min_genes=('n_genes','min'),max_genes=('n_genes','max'))
        avg = avg.merge(ng,on=['batch','condition','anchor','offset_nt'],validate='one_to_one')
    gc['mode'] = mode
    gc['window_nt'] = width
    if mode in ['complete','paired'] and len(lib):
        check = lib.groupby(['batch','anchor']).n_genes.nunique()
        ensure(check.eq(1).all(), 'Complete-window metagene has a changing gene denominator')
    return a, lib, avg, gc

def regions(q, filters, width):
    z = admitted(q,filters).copy()
    if z.empty:
        return pd.DataFrame(columns=K+['region','region_p_sites','eligible_region_nt',
                                     'gene_p_sites','percent_gene','window_nt'])
    z['region'] = np.where(z.cds_nt.le(width),'start',
                          np.where(z.cds_nt.gt(z.length-width),'end','body'))
    tab = z.groupby(K+['region'],as_index=False).agg(region_p_sites=('count','sum'),
                                                   eligible_region_nt=('count','size'))
    universe = z[K+['total','length']].drop_duplicates().merge(
        pd.DataFrame({'region':['start','body','end']}),how='cross')
    tab = universe.merge(tab,on=K+['region'],how='left',validate='one_to_one')
    tab['eligible_region_nt'] = tab.eligible_region_nt.fillna(0).astype(int)
    # An empty eligible region is NA, not a region with observed zero occupancy.
    tab['percent_gene'] = 100*tab.region_p_sites/tab.total
    tab['window_nt'] = width
    tab = tab.rename(columns={'total':'gene_p_sites'})
    ensure(np.allclose(tab.groupby(K).percent_gene.sum(),100), 'Region mass does not sum to 100')
    return tab

def peak_metrics(q, filters):
    z = admitted(q,filters)
    if z.empty:
        return pd.DataFrame()
    d = z.groupby(['batch','gene','cds_nt','position1','condition']).fraction_pct.mean().unstack('condition')
    d = d.reindex(columns=['control','stress'])
    d['delta_pp'] = d.stress-d.control
    ans = []
    for (batch,gene), v in d.reset_index().groupby(['batch','gene']):
        v = v.sort_values(['delta_pp','cds_nt'],ascending=[False,True])
        r = v.iloc[0]
        ans.append({'batch':batch,'gene':gene,'peak_cds_nt':int(r.cds_nt),
                    'peak_chrM_position1':int(r.position1),'peak_control_pct':r.control,
                    'peak_stress_pct':r.stress,'peak_delta_pp':r.delta_pp})
    return pd.DataFrame(ans)

def select_examples(pol, peaks, filters):
    if pol.empty:
        return pd.DataFrame(), pd.DataFrame()
    rank = pol.merge(peaks,on=['batch','gene'],how='left',validate='one_to_one')
    rank = rank.merge(filters[['batch','gene','min_reads']],on=['batch','gene'],validate='one_to_one')
    selected, used = [], set()
    rules = [('toward_5prime',rank.loc[rank.loo_sign_stable & rank.delta.lt(0)].sort_values('delta')),
             ('toward_3prime',rank.loc[rank.loo_sign_stable & rank.delta.gt(0)].sort_values('delta',ascending=False)),
             ('localized_gain',rank.sort_values('peak_delta_pp',ascending=False))]
    for category, pool in rules:
        for _,r in pool.iterrows():
            key = (r.batch,r.gene)
            if key not in used:
                row = r.to_dict();row['example_type'] = category
                row['selection_rule'] = ('largest positive single-coordinate fraction difference among remaining qualifying genes'
                                         if category=='localized_gain' else
                                         'largest directional centroid shift retaining its sign after every single-library omission')
                selected.append(row);used.add(key);break
    return pd.DataFrame(selected), rank
