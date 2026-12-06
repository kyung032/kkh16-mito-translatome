"""Readable vector PDFs and explicit library denominators for Step 13."""
from pathlib import Path
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap, Normalize
from matplotlib.colorbar import ColorbarBase
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from analysis import BATCHES, GENES

LABEL = {'batch_06':'ER stress','batch_11':'Inflammatory stress','batch_15':'Nutrient stress'}
COLOR = {'batch_06':'#FFDB1A','batch_11':'#FF9F24','batch_15':'#48A84A'}
INK, GREY, GENE_TEXT = '#263138','#566570','#151A1D'
CMAP = LinearSegmentedColormap.from_list('figure1_blue_red',
    ['#0A396D','#256AAF','#4B98C6','#99C8DF','#D5E7F1','#F7F7F7',
     '#FCD5BF','#EF9C7A','#D15748','#A6142A','#66001D'],N=257)
GROUPS = {'I':GENES[:7],'III':GENES[7:8],'IV':GENES[8:11],'V':GENES[11:]}
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
    'font.size':8,'pdf.fonttype':42,'text.color':INK,'axes.edgecolor':INK,
    'xtick.color':INK,'ytick.color':INK,
    'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
    'axes.linewidth':.65,'xtick.major.size':2.5,'ytick.major.size':2.5,
    'xtick.major.width':.6,'ytick.major.width':.6,'savefig.facecolor':'white'})

def subtitle(tier, mask, cut=None):
    return ('Accepted classes' if tier=='accepted' else 'Core classes')+' | '+(
        'Nutrient ND4L chrM:10486 excluded' if mask else 'All positions')+(
        f' | at least {cut} P-sites per library' if cut is not None else '')

def header(fig, title, sub):
    w,h=fig.get_size_inches()
    if w<4:
        title={'P-site distribution along the CDS':'CDS P-site distribution',
               'Polarity in individual libraries':'Library polarity',
               'Start- and CDS-end-aligned P-site profiles':'CDS start/end profiles'}.get(title,title)
        tier='Accepted' if sub.startswith('Accepted') else 'Core'
        sites='10486 masked' if 'excluded' in sub else 'all sites'
        import re
        found=re.search(r'at least (\d+)',sub)
        sub=f'{tier} | {sites}'+(f' | min{found.group(1)} per library' if found else '')
    fs=10 if w<4 else 11
    title_lines=textwrap.wrap(title,width=max(18,int(w*72*.88/(fs*.51))))
    fig.text(.07,.98,'\n'.join(title_lines),ha='left',va='top',fontsize=fs,fontweight='bold',linespacing=1.05)
    subtitle_y=.98-len(title_lines)*fs*1.12/(h*72)-.015
    sub_lines=textwrap.wrap(sub,width=max(25,int(w*72*.88/(7*.49))))
    fig.text(.07,subtitle_y,'\n'.join(sub_lines),ha='left',va='top',fontsize=7,color='#555555',linespacing=1.1)

def legend(fig, y=.025):
    h=[Line2D([0],[0],color='#333333',ls='--',lw=1.3,label='Control'),
       Line2D([0],[0],color='#777777',lw=1.5,label='Stress')]
    fig.legend(handles=h,loc='lower center',bbox_to_anchor=(.5,y),ncol=2,
               frameon=False,fontsize=7)

def empty(ax):
    ax.text(.5,.5,'No eligible genes',transform=ax.transAxes,ha='center',va='center',color='#666')

def limits(v, fallback=1):
    a=np.asarray(v,dtype=float);a=a[np.isfinite(a)]
    return max(float(a.max())*1.08,.1) if len(a) else fallback

class Writer:
    def __init__(self, out, review_books=False):
        self.out=Path(out);self.rows=[];self.nall=0;self.nmain=0
        self.allbook=PdfPages(self.out/'13_ALL_SUMMARY_VERSIONS.pdf') if review_books else None
        self.mainbook=PdfPages(self.out/'13_MAIN_CANDIDATES.pdf') if review_books else None
    def save(self,fig,relative,category,variant,main=False):
        path=self.out/relative if str(relative).startswith(('individual/','panels/','colorbars/')) else self.out/'figures'/relative
        path.parent.mkdir(parents=True,exist_ok=True)
        opts={} if getattr(fig,'_step13_assembly',False) else {'bbox_inches':'tight'}
        fig.savefig(path,**opts)
        self.nall+=1
        if self.allbook:self.allbook.savefig(fig,**opts)
        mainpage=''
        if main:
            self.nmain+=1;mainpage=self.nmain
            if self.mainbook:self.mainbook.savefig(fig,**opts)
        self.rows.append({'file':str(path.relative_to(self.out)), 'analysis':category,
                          'variant':variant,'file_sequence':self.nall,'main_candidate':bool(main),
                          'all_book_page':self.nall if self.allbook else '',
                          'main_book_page':mainpage if self.mainbook else ''})
        plt.close(fig)
    def close(self):
        if self.allbook:self.allbook.close()
        if self.mainbook:self.mainbook.close()
        pd.DataFrame(self.rows).to_csv(self.out/'00_figure_index.tsv',sep='\t',index=False)

def draw_lines(ax,lib,avg,x, batch):
    for cond,style,color in [('control','--','#333333'),('stress','-',COLOR[batch])]:
        for _,q in lib.loc[lib.condition.eq(cond)].groupby('library_id'):
            q=q.sort_values(x)
            ax.plot(q[x],q.value,color=color,ls=style,lw=.55,alpha=.20,zorder=1)
        q=avg.loc[avg.condition.eq(cond)].sort_values(x)
        if len(q):ax.plot(q[x],q['mean'],color=color,ls=style,lw=1.4,zorder=3)
    ax.set_ylim(bottom=0)

def metagene(lib,avg,n_bins,sub,batches=None):
    batches=BATCHES if batches is None else batches
    fig,axes=plt.subplots(1,len(batches),figsize=(7.2 if len(batches)==3 else 2.8,3.05))
    axes=np.atleast_1d(axes)
    fig.subplots_adjust(left=.085,right=.985,bottom=.24,top=.72,wspace=.4)
    header(fig,'P-site distribution along the CDS',sub+f' | {n_bins} bins')
    for ax,b in zip(axes,batches):
        l=lib.loc[lib.batch.eq(b)].copy()
        a=avg.loc[avg.batch.eq(b)].copy() if len(avg) else pd.DataFrame()
        ng='0';nc=ns=0
        if len(l):
            l['x']=(l['bin']-.5)*100/n_bins;a['x']=(a['bin']-.5)*100/n_bins
            draw_lines(ax,l,a,'x',b)
            lo,hi=int(l.n_genes.min()),int(l.n_genes.max())
            ng=str(lo) if lo==hi else f'{lo}-{hi}'
            nc=l.loc[l.condition.eq('control'),'library_id'].nunique()
            ns=l.loc[l.condition.eq('stress'),'library_id'].nunique()
        else:empty(ax)
        ax.set_title(LABEL[b],loc='left',color=COLOR[b],fontsize=9,fontweight='bold',pad=17)
        ax.text(0,1.025,f'Genes/bin: {ng}; libraries: {nc}/{ns}',transform=ax.transAxes,fontsize=6.5)
        ax.set_xlim(0,100);ax.set_xticks([0,50,100])
        ax.set_xlabel('Relative CDS position (%)',fontsize=7)
        ax.set_ylabel('Relative P-site density',fontsize=7)
    fig.text(.085,.105,'Faint lines: libraries. Equal gene weight, then equal library weight. Separate y scales.',fontsize=6.4,color='#555')
    legend(fig,.005)
    return fig

def heatmaps_legacy(delta,n_bins,sub,value='delta',metric='density'):
    fig,axes=plt.subplots(1,3,figsize=(7.4,4.7),sharey=True)
    fig.subplots_adjust(left=.09,right=.87,bottom=.17,top=.79,wspace=.12)
    header(fig,'Within-gene P-site redistribution',sub+f' | {n_bins} bins; stress minus control')
    cap=1.5 if metric=='density' else 15
    cmap=CMAP.copy();cmap.set_bad('#d9d9d9')
    for ax,b in zip(axes,BATCHES):
        q=delta.loc[delta.batch.eq(b)]
        m=(q.pivot(index='gene',columns='bin',values=value).reindex(index=GENES,columns=range(1,n_bins+1))
           if len(q) else pd.DataFrame(np.nan,index=GENES,columns=range(1,n_bins+1)))
        im=ax.imshow(np.ma.masked_invalid(m.to_numpy(dtype=float)),aspect='auto',
                     cmap=cmap,norm=TwoSlopeNorm(vmin=-cap,vcenter=0,vmax=cap),
                     interpolation='nearest',extent=(0,100,12.5,-.5))
        n=int(m.notna().any(axis=1).sum())
        ax.set_title(f'{LABEL[b]}\n{n} genes',color=COLOR[b],fontsize=8.5,fontweight='bold')
        ax.set_xticks([0,50,100]);ax.set_xlabel('Relative CDS position (%)',fontsize=7)
        ax.tick_params(axis='y',length=0)
    axes[0].set_yticks(range(13),[g.removeprefix('MT-') for g in GENES],fontsize=9.2,fontweight='bold')
    cb=fig.colorbar(im,cax=fig.add_axes([.90,.29,.014,.36]),extend='both',ticks=[-cap,0,cap])
    cb.set_label('Change in relative density' if metric=='density' else 'P-site fraction change (pp)',fontsize=7)
    fig.text(.09,.055,f'Gray: gene excluded or no eligible bases. Colors capped at +/-{cap:g}; numeric values retained in TSV.',fontsize=6.4,color='#555')
    return fig

def heatmaps(delta,n_bins,sub,value='delta',metric='density',batches=None):
    """Physical dimensions, row gaps, fonts and palette copied from Figure 2a."""
    batches=BATCHES if batches is None else batches
    w=178 if len(batches)==3 else 68.8
    h=105.5
    fig=plt.figure(figsize=(w/25.4,h/25.4))
    def text(x,y,t,fs=7.4,**kw):
        fig.text(x/w,1-y/h,t,fontsize=fs,ha=kw.pop('ha','left'),va='center',**kw)
    def axis(x,y,aw,ah):
        return fig.add_axes([x/w,1-(y+ah)/h,aw/w,ah/h])
    positions={};centers={};pos=0
    for group,members in GROUPS.items():
        for gene in members:positions[gene]=pos;pos+=1
        centers[group]=(positions[members[0]]+positions[members[-1]])/2
        pos+=.48
    low,high=-.66,max(positions.values())+.66
    top,height=19.1,63
    ymm=lambda y:top+(y-low)/(high-low)*height
    cap=1.5 if metric=='density' else 15
    normal=Normalize(-cap,cap)
    for k,b in enumerate(batches):
        left=20.7+52.2*k
        text(left,4.9,LABEL[b],9.7,weight='bold',color=COLOR[b])
        text(left,10,f'{n_bins} bins; stress minus control',7.4,color=GREY)
        ax=axis(left,top,46.2,height)
        ax.set(xlim=(0,100),ylim=(high,low))
        ax.spines[['top','left','right']].set_visible(False)
        ax.spines['bottom'].set_linewidth(.6);ax.set_yticks([])
        ax.set_xticks([0,50,100]);ax.tick_params(axis='x',length=2.3,width=.65,pad=1.8,labelsize=7.2)
        q=delta.loc[delta.batch.eq(b)]
        data=q.set_index(['gene','bin'])[value] if len(q) else pd.Series(dtype=float)
        for group,mid in centers.items():
            if k==0:text(3.5,ymm(mid),group,7.7,ha='center',weight='bold',color=GREY)
            if group!='V':ax.axhline(positions[GROUPS[group][-1]]+.72,color='#CFD5D7',lw=.52,zorder=0)
        for gene,y in positions.items():
            if k==0:text(left-1.4,ymm(y),gene.removeprefix('MT-'),9.2,ha='right',weight='bold',color=GENE_TEXT)
            for bin_id in range(1,n_bins+1):
                v=data.get((gene,bin_id),np.nan)
                fill=CMAP(normal(v)) if pd.notna(v) else '#D9D9D9'
                ax.add_patch(Rectangle(((bin_id-1)*100/n_bins,y-.42),100/n_bins,.84,
                                       facecolor=fill,edgecolor='none',linewidth=0))
        text(left+23.1,89.1,'Relative CDS position (%)',7.7,ha='center')
    text(.45,16.0,'Complex',7.0,color=GREY)
    text(19.3,16.0,'Gene',7.4,ha='right',color=GREY)
    # The same flat, outlined 22 x 2.4 mm colorbar used by Figure 2a.
    center=160.5 if len(batches)==3 else 51
    cax=axis(center-11,97,22,2.4)
    cb=ColorbarBase(cax,cmap=CMAP,norm=normal,orientation='horizontal',ticks=[-cap,0,cap])
    cb.outline.set_edgecolor('#727B80');cb.outline.set_linewidth(.45)
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor('face')
    cax.set_xticks(np.linspace(-cap,cap,7)[[1,2,4,5]],minor=True)
    cax.tick_params(which='minor',length=1.5,width=.55)
    cax.set_xticklabels([f'{-cap:g}'.replace('-','\N{MINUS SIGN}'),'0',f'+{cap:g}'])
    cax.tick_params(length=2.3,width=.65,pad=1,labelsize=7.8)
    text(center,94.3,'\N{GREEK CAPITAL LETTER DELTA} relative density' if metric=='density' else '\N{GREEK CAPITAL LETTER DELTA} P-site fraction (pp)',7.6,weight='bold',ha='center')
    # Full variant metadata are stored in the tables/index, leaving panel assembly clean.
    fig._step13_assembly=True
    return fig

def colorbar_only(metric='density',orientation='vertical'):
    cap={'density':1.5,'polarity':.25,'fraction':30}[metric]
    fig=plt.figure(figsize=((18/25.4,75/25.4) if orientation=='vertical' else (46/25.4,18/25.4)))
    cax=fig.add_axes([.14,.08,.16,.84] if orientation=='vertical' else [.12,.38,.76,.15])
    cb=ColorbarBase(cax,cmap=CMAP,norm=Normalize(-cap,cap),orientation=orientation,ticks=[-cap,0,cap])
    cb.outline.set_edgecolor('#727B80');cb.outline.set_linewidth(.45);cb.solids.set_rasterized(False);cb.solids.set_edgecolor('face')
    cax.tick_params(length=2.3,width=.65,pad=1,labelsize=7.8)
    cb.set_label({'density':'\N{GREEK CAPITAL LETTER DELTA} relative density','polarity':'\N{GREEK CAPITAL LETTER DELTA}polarity',
                  'fraction':'\N{GREEK CAPITAL LETTER DELTA} P-site fraction (pp)'}[metric],fontsize=7.6)
    return fig

def polarity_heat(delta,sub,trim,batches=None):
    batches=BATCHES if batches is None else batches
    # Compact the header gap while keeping the heatmap and footer dimensions.
    original_height = 5.2
    figure_height = 4.65
    height_scale = original_height / figure_height
    fig,ax=plt.subplots(figsize=(4.6,figure_height))
    fig.subplots_adjust(left=.18,right=.77,bottom=.21*height_scale,top=.78*height_scale)
    header(fig,'P-site polarity change',sub+f' | CDS end trim: {trim} nt')
    fig.texts[-1].set_text(f'{sub}\nCDS end trim: {trim} nt')
    m=(delta.pivot(index='gene',columns='batch',values='delta').reindex(index=GENES,columns=batches)
       if len(delta) else pd.DataFrame(np.nan,index=GENES,columns=batches))
    cm=CMAP.copy();cm.set_bad('#d9d9d9')
    im=ax.imshow(np.ma.masked_invalid(m.to_numpy(dtype=float)),aspect='auto',cmap=cm,
                 norm=TwoSlopeNorm(vmin=-.25,vcenter=0,vmax=.25),interpolation='nearest')
    for i in range(13):
        for j in range(len(batches)):
            v=m.iloc[i,j]
            if pd.notna(v):ax.text(j,i,'0.00' if abs(v)<.005 else f'{v:+.2f}',ha='center',va='center',fontsize=7,color='white' if abs(v)>.15 else '#222')
    ax.set_yticks(range(13),[g.removeprefix('MT-') for g in GENES],fontsize=9.2,fontweight='bold')
    ax.set_xticks(range(len(batches)),[f'{LABEL[b]}\n(n={int(m[b].notna().sum())})' for b in batches],fontsize=7)
    ax.tick_params(length=0)
    cb=fig.colorbar(im,ax=ax,shrink=.7,pad=.045,extend='both',ticks=[-.25,0,.25])
    cb.set_label('Polarity: stress minus control',fontsize=7)
    fig.text(.18,.095*height_scale,'Negative: toward 5\N{PRIME}. Positive: toward 3\N{PRIME}.',fontsize=6.7)
    fig.text(.18,.055*height_scale,'Gray: not evaluable. Values are differences of library means.',fontsize=6.4,color='#555')
    return fig

def polarity_libraries(lib,sub,trim,batches=None):
    batches=BATCHES if batches is None else batches
    fig,axes=plt.subplots(1,len(batches),figsize=(7.2 if len(batches)==3 else 2.8,3.8),sharey=True)
    axes=np.atleast_1d(axes)
    fig.subplots_adjust(left=.075,right=.985,bottom=.27,top=.74,wspace=.12)
    header(fig,'Polarity in individual libraries',sub+f' | CDS end trim: {trim} nt')
    for ax,b in zip(axes,batches):
        ax.axhline(0,color='#aaa',lw=.6)
        q=lib.loc[lib.batch.eq(b)]
        for i,g in enumerate(GENES):
            for cond,offset,col in [('control',-.15,'#555'),('stress',.15,COLOR[b])]:
                y=q.loc[q.gene.eq(g)&q.condition.eq(cond),'polarity'].to_numpy()
                if len(y):
                    jitter=np.linspace(-.065,.065,len(y))
                    ax.scatter(i+offset+jitter,y,s=11,c=col,edgecolors='white',linewidths=.35,zorder=3)
                    ax.plot([i+offset-.09,i+offset+.09],[y.mean()]*2,color=col,lw=1.2)
        ax.set_title(LABEL[b],color=COLOR[b],fontsize=9,fontweight='bold')
        ax.set_xticks(range(13),[g.removeprefix('MT-') for g in GENES],rotation=90,fontsize=6.4)
        ax.set_ylim(-1.05,1.05);ax.set_xlim(-.6,12.6)
    axes[0].set_ylabel('P-site polarity')
    fig.text(.075,.07,'Points: independent libraries. Short bars: means. Technical runs are aggregated before calculation.',fontsize=6.5)
    legend(fig,.005)
    return fig

def end_heat(delta,sub,width,batches=None):
    batches=BATCHES if batches is None else batches
    # Remove the gap above the heatmap and keep the panel's content the same size.
    height_scale = 4.9 / 4.3
    fig,ax=plt.subplots(figsize=(5.7,4.3))
    fig.subplots_adjust(left=.17,right=.81,bottom=.22*height_scale,top=.73*height_scale)
    header(fig,f'CDS end occupancy: first and last {width} nt',sub)
    cols=pd.MultiIndex.from_tuples([(r,b) for r in ['start','end'] for b in batches])
    m=(delta.pivot(index='gene',columns=['region','batch'],values='delta').reindex(index=GENES,columns=cols)
       if len(delta) else pd.DataFrame(np.nan,index=GENES,columns=cols))
    cm=CMAP.copy();cm.set_bad('#d9d9d9')
    im=ax.imshow(np.ma.masked_invalid(m.to_numpy(dtype=float)),aspect='auto',cmap=cm,
                 norm=TwoSlopeNorm(vmin=-30,vcenter=0,vmax=30),interpolation='nearest')
    n=len(batches);ax.axvline(n-.5,color='white',lw=2.5)
    ax.set_yticks(range(13),[g.removeprefix('MT-') for g in GENES],fontsize=8.3,fontweight='bold')
    short={'batch_06':'ER','batch_11':'Infl.','batch_15':'Nutr.'}
    ax.set_xticks(range(2*n),[short[b] for b in batches]*2,fontsize=7);ax.tick_params(length=0)
    ax.text((n-1)/2,-1.05,'5\N{PRIME} CDS',ha='center',fontsize=8,fontweight='bold')
    ax.text(n+(n-1)/2,-1.05,'3\N{PRIME} CDS',ha='center',fontsize=8,fontweight='bold')
    cb=fig.colorbar(im,ax=ax,shrink=.7,pad=.04,extend='both',ticks=[-30,0,30])
    cb.set_label('P-site fraction: stress minus control (pp)',fontsize=7)
    fig.text(.17,.09*height_scale,'Denominator: all eligible P-sites within the same gene and library.',fontsize=6.4)
    fig.text(.17,.055*height_scale,'Gray: excluded gene or zero eligible region length. Colors capped at +/-30 pp.',fontsize=6.3,color='#555')
    return fig

def aligned(lib,avg,sub,width,mode,batches=None,anchors=None):
    batches=BATCHES if batches is None else batches
    anchors=['start','end'] if anchors is None else anchors
    fig,axes=plt.subplots(len(anchors),len(batches),figsize=(7.2 if len(batches)==3 else 2.8,5.0 if len(anchors)==2 else 3.05),squeeze=False)
    fig.subplots_adjust(left=.17 if len(batches)==1 else .085,right=.985,
                        bottom=.27 if len(anchors)==1 else .23,
                        top=.70 if len(anchors)==1 else .79,hspace=.69,wspace=.4)
    title={'paired':'Same genes at both CDS anchors','complete':'Complete window at each CDS anchor',
           'available':'Available genes at each CDS coordinate'}[mode]
    plot_title=('Start-aligned P-sites' if anchors==['start'] else
                'CDS-end-aligned P-sites' if anchors==['end'] else
                'Start- and CDS-end-aligned P-site profiles')
    header(fig,plot_title,sub+' | '+title)
    for i,anchor in enumerate(anchors):
        for ax,b in zip(axes[i],batches):
            l=lib.loc[lib.batch.eq(b)&lib.anchor.eq(anchor)]
            a=avg.loc[avg.batch.eq(b)&avg.anchor.eq(anchor)] if len(avg) else pd.DataFrame()
            if len(l):
                draw_lines(ax,l,a,'offset_nt',b)
                lo,hi=int(l.n_genes.min()),int(l.n_genes.max())
                ng=str(lo) if lo==hi else f'{lo}-{hi}'
                nc=l.loc[l.condition.eq('control'),'library_id'].nunique()
                ns=l.loc[l.condition.eq('stress'),'library_id'].nunique()
            else:ng='0';nc=ns=0;empty(ax)
            ax.set_title(LABEL[b],color=COLOR[b],fontsize=8.5,fontweight='bold',loc='left',pad=16)
            ax.text(0,1.03,f'Genes/nt: {ng}; libraries: {nc}/{ns}',transform=ax.transAxes,fontsize=6.3)
            ax.set_ylabel('Relative P-site density',fontsize=7)
            if anchor=='start':
                ax.set_xlim(0,width-1);ax.set_xticks([0,20,40,width-1])
                ax.set_xlabel('Distance from CDS start (nt)',fontsize=7)
            else:
                ax.set_xlim(1-width,0);ax.set_xticks([1-width,-40,-20,0])
                ax.set_xlabel('Distance from annotated CDS end (nt)',fontsize=7)
    if len(batches)==1:
        fig.text(.17,.12,'Annotated CDS only; no inferred UTR.',fontsize=6.3)
        fig.text(.17,.08,'Faint lines: independent libraries.',fontsize=6.3,color='#555')
    else:
        fig.text(.085,.11,'Inside annotated CDS only; no inferred UTRs or poly(A)-completed stop codons. Separate y scales.',fontsize=6.3)
        fig.text(.085,.075,'Faint lines: libraries. Exact gene membership and each position\N{RIGHT SINGLE QUOTATION MARK}s gene count are saved.',fontsize=6.3,color='#555')
    legend(fig,-.004)
    return fig

def gene_profile(q,gene,sub,filters,highlight=None,batches=None):
    batches=BATCHES if batches is None else batches
    fig,axes=plt.subplots(len(batches),3,figsize=(7.2,7.2 if len(batches)==3 else 3.0),squeeze=False)
    fig.subplots_adjust(left=.08,right=.985,bottom=.25 if len(batches)==1 else .14,
                        top=.72 if len(batches)==1 else .82,hspace=.85,wspace=.32)
    extra=f' | {highlight}' if highlight else ''
    header(fig,gene+' P-site profiles'+extra,sub+' | within-library gene fractions; no smoothing')
    z=q.loc[q.gene.eq(gene)].copy()
    length=int(z.length.iloc[0])
    f=filters.loc[filters.gene.eq(gene)].set_index('batch')
    for row,b in enumerate(batches):
        v=z.loc[z.batch.eq(b)]
        eligible_n=len(v.cds_nt.unique())
        passed=bool(f.loc[b,'pass']) if b in f.index else False
        reads=float(f.loc[b,'min_reads']) if b in f.index else 0
        for col,window in enumerate(['whole','start','end']):
            ax=axes[row,col]
            t=v if window=='whole' else v.loc[v.cds_nt.le(60) if window=='start' else v.cds_nt.gt(length-60)]
            # Reindex on original CDS positions: excluded bases make gaps, never zeros.
            for cond,style,color in [('control','--','#444'),('stress','-',COLOR[b])]:
                c=t.loc[t.condition.eq(cond)]
                if c.empty:continue
                x_positions=range(1,length+1) if window=='whole' else (
                    range(1,61) if window=='start' else range(length-59,length+1))
                pivot=c.pivot(index='cds_nt',columns='library_id',values='fraction_pct').reindex(x_positions)
                for lid in pivot:
                    ax.plot(pivot.index,pivot[lid],color=color,ls=style,lw=.45,alpha=.17)
                ax.plot(pivot.index,pivot.mean(axis=1),color=color,ls=style,lw=1.0)
            ax.set_ylim(bottom=0)
            if window=='whole':
                ax.set_xlim(1,length);ax.set_xlabel('CDS position (nt)',fontsize=7)
            elif window=='start':
                ax.set_xlim(1,60);ax.set_xticks([1,20,40,60]);ax.set_xlabel('First 60 CDS nt',fontsize=7)
            else:
                ax.set_xlim(length-59,length);ax.set_xlabel('Last 60 CDS nt',fontsize=7)
            if gene=='MT-ND4L' and window!='end':
                ax.axvline(17,color='#555',ls=':',lw=.65)
            ax.tick_params(labelsize=6.6)
            status='passes' if passed else 'below filter; descriptive only'
            ax.set_title(f'{LABEL[b]} | {window}\nmin count {reads:g}; {status}',color=COLOR[b],fontsize=6.8,loc='left')
            if col==0:ax.set_ylabel('P-sites (% of gene total)',fontsize=7)
    fig.text(.08,.075 if len(batches)==1 else .065,'Means of library fractions; faint lines: libraries. Gaps: excluded coordinates. ND4L dotted line: CDS nt 17.',fontsize=6.5)
    legend(fig,-.005)
    return fig

def filter_overview(filters,sub):
    fig,ax=plt.subplots(figsize=(5.7,4.8))
    fig.subplots_adjust(left=.17,right=.80,bottom=.18,top=.75)
    header(fig,'Gene eligibility and minimum library counts',sub)
    m=filters.pivot(index='gene',columns='batch',values='min_reads').reindex(index=GENES,columns=BATCHES)
    passed=filters.pivot(index='gene',columns='batch',values='pass').reindex(index=GENES,columns=BATCHES).fillna(False)
    cm=plt.get_cmap('Greens').copy();cm.set_bad('#ddd')
    arr=np.log10(1+m.to_numpy(dtype=float));im=ax.imshow(arr,aspect='auto',cmap=cm,vmin=0,vmax=max(1,np.nanmax(arr)))
    for i in range(13):
        for j in range(3):
            v=m.iloc[i,j]
            if pd.notna(v):
                txt=f'{v:,.0f}'+('' if passed.iloc[i,j] else ' x')
                ax.text(j,i,txt,ha='center',va='center',fontsize=7,
                        color='white' if arr[i,j]>np.nanmax(arr)*.62 else '#222')
    ax.set_yticks(range(13),[g.removeprefix('MT-') for g in GENES],fontsize=9.2,fontweight='bold');ax.set_xticks(range(3),['ER','Inflammatory','Nutrient'],fontsize=7)
    ax.tick_params(length=0);fig.colorbar(im,ax=ax,shrink=.7,pad=.04,label='log10(minimum count + 1)')
    fig.text(.17,.06,'Number: smallest eligible gene count among all libraries. x: fails the threshold.',fontsize=6.4)
    return fig
