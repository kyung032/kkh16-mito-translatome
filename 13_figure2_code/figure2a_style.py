"""Plot the Step 05 gene responses, OXPHOS summaries and individual libraries, plus the archived Step 10B CDS profiles."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.colorbar import ColorbarBase
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

GROUPS = {"I": "ND1 ND2 ND3 ND4L ND4 ND5 ND6", "III": "CYB", "IV": "CO1 CO2 CO3", "V": "ATP8 ATP6"}
# Step 13 stress identifiers, adjusted from Figure 1c–d for this figure.
ER_COLOR = "#FFDB1A"
INFLAMMATORY_COLOR = "#FF9F24"
NUTRIENT_COLOR = "#48A84A"
GENE_TEXT = "#151A1D"
RNA_MARKER_PT = 8.0
RPF_MARKER_PT = 4.9
STUDIES = [
    ("batch_06","ER stress","Tunicamycin · 1 h",ER_COLOR,2,2),
    ("batch_11","Inflammatory stress","LPS · 3 h",INFLAMMATORY_COLOR,4,5),
    ("batch_15","Nutrient stress","Amino acid starvation · 2 h",NUTRIENT_COLOR,3,3),
]
GENES = [g for group in GROUPS.values() for g in group.split()]
PROFILES = ["MT-CO2","MT-ND4L"]
NATIVE_MODEL = "05_chrM_joint_model_results.long.tsv"
PROFILE_TABLE = "10b_MT_ND4L_MT_CO2_nucleotide_profiles.tsv.gz"
COORD_TABLE = "10a_mtCDS_coordinates.tsv"
NAME = "Figure_2_gene_responses"
BIN_NT = 15
INK, GREY = "#263138","#566570"
CONTROL = "#737373"
# Hue progression sampled from Figure 1f. The middle swatch is neutral at zero.
CMAP = LinearSegmentedColormap.from_list(
    "figure1_blue_red",
    ["#0A396D", "#256AAF", "#4B98C6", "#99C8DF", "#D5E7F1", "#F7F7F7",
     "#FCD5BF", "#EF9C7A", "#D15748", "#A6142A", "#66001D"],
    N=257,
)
MM = 25.4

def read_model(path):
    table = pd.read_csv(path,sep="\t")
    parts=[]
    for batch,_,_,_,rna,ribo in STUDIES:
        all_features=table[table.batch.eq(batch)]
        units=all_features[["n_RNA_control","n_RNA_stress","n_Ribo_control","n_Ribo_stress"]]
        if len(all_features)!=15 or not units.eq([rna,rna,ribo,ribo]).all().all():
            raise ValueError(f"{batch}: expected the final pooled-library fit across 15 features.")
        d=all_features[all_features.feature_class.eq("mtCDS")].copy()
        d["gene"]=d.feature_id.str.removeprefix("MT-")
        if sorted(d.gene)!=sorted(GENES):
            raise ValueError(f"Incomplete coding gene set for {batch}")
        for group,members in GROUPS.items():
            if set(d.loc[d.gene.isin(members.split()),"complex"])!={"Complex_"+group}:
                raise ValueError("Complex annotation differs from Step 05.")
        vals=d[["RNA_log2FC","Ribo_log2FC","delta_RPF_over_RNA","delta_FDR"]]
        if not np.isfinite(vals).all().all() or not d.delta_FDR.between(0,1).all():
            raise ValueError("Invalid Step 05 estimate.")
        np.testing.assert_allclose(d.Ribo_log2FC-d.RNA_log2FC,d.delta_RPF_over_RNA,atol=1e-5)
        parts.append(d)
    return pd.concat(parts,ignore_index=True)

def get_profiles(path, coord_path, model):
    frame=pd.read_csv(path,sep="\t")
    frame=frame[frame.tier.eq("accepted_8") & frame.gene.isin(PROFILES)].copy()
    coords=pd.read_csv(coord_path,sep="\t").set_index("gene")
    sites=[]
    for gene in PROFILES:
        d=frame[frame.gene.eq(gene)]
        coord=coords.loc[gene]
        length=int(coord.end-coord.start+1)
        model_gene=model[model.feature_id.eq(gene)]
        if not (model_gene.start.eq(coord.start-1) & model_gene.end.eq(coord.end) & model_gene.strand.eq(coord.strand)).all():
            raise ValueError(f"{gene}: disagreement between genomic annotations")
        if not d.align_strand.eq(coord.strand).all() or not (d.position1 == coord.start+d.cds_nt-1).all():
            raise ValueError(f"{gene}: unexpected orientation or nucleotide index")
        if not pd.api.types.is_bool_dtype(d.overlap):
            raise ValueError("Expected boolean overlap flags from Step 10B")
        if d.sample_id.nunique()!=6 or d.duplicated(["sample_id","cds_nt"]).any():
            raise ValueError("Expected the six distinct HepG2 libraries")
        if not d.groupby("sample_id").cds_nt.nunique().eq(length).all() or d.cds_nt.min()!=1 or d.cds_nt.max()!=length:
            raise ValueError(f"{gene}: incomplete nucleotide profile")
        if set(d.groupby('sample_id').condition.nunique())!={1} or d.groupby("condition").sample_id.nunique().to_dict()!={"control":3,"stress":3}:
            raise ValueError("Expected three libraries per condition")
        if not d.groupby("sample_id").overlap.sum().eq(coord.excluded_overlap_nt).all():
            raise ValueError("Overlap counts differ from the Step 10 annotation")
        eligible=d[~d.overlap].copy()
        if not eligible.p_sites.ge(0).all() or not eligible.gene_p_sites.gt(0).all():
            raise ValueError("Invalid eligible P-site counts")
        per_sample=eligible.groupby("sample_id")
        if not per_sample.gene_p_sites.nunique().eq(1).all():
            raise ValueError("Inconsistent within-library denominator")
        np.testing.assert_allclose(per_sample.p_sites.sum(),per_sample.gene_p_sites.first())
        np.testing.assert_allclose(eligible.percent_gene,100*eligible.p_sites/eligible.gene_p_sites,atol=1e-7)
        eligible["first_nt"]=((eligible.cds_nt-1)//BIN_NT)*BIN_NT+1
        by_bin=eligible.groupby(["gene","sample_id","condition","first_nt"],as_index=False).agg(
            last_nt=("cds_nt","max"),eligible_nt=("cds_nt","size"),p_sites=("p_sites","sum"),
            gene_p_sites=("gene_p_sites","first"),percent_gene=("percent_gene","sum"))
        sites.append(by_bin)
    if frame.groupby('gene').sample_id.apply(lambda x: frozenset(x)).nunique()!=1:
        raise ValueError("The two genes were not quantified in the same libraries")
    bins=pd.concat(sites,ignore_index=True)
    means=bins.groupby(["gene","condition","first_nt","last_nt"],as_index=False).agg(mean_pct=("percent_gene","mean"),n=("sample_id","nunique"))
    if not means.n.eq(3).all(): raise ValueError("Incomplete condition mean")
    np.testing.assert_allclose(means.groupby(["gene","condition"]).mean_pct.sum(),100)
    return coords,bins,means

class Layout:
    def __init__(self,w,h):
        self.w,self.h=w,h
        self.fig=plt.figure(figsize=(w/MM,h/MM))
    def text(self,x,y,t,fs=7.4,**kw):
        self.fig.text(x/self.w,1-y/self.h,t,fontsize=fs,ha=kw.pop("ha","left"),va="center",**kw)
    def axis(self,x,y,w,h):
        return self.fig.add_axes([x/self.w,1-(y+h)/self.h,w/self.w,h/self.h])

def render_effects(canvas,model,indices,standalone=False):
    y_positions={}
    centers={}
    pos=0
    for group,members in GROUPS.items():
        genes=members.split()
        for g in genes:
            y_positions[g]=pos
            pos+=1
        centers[group]=(y_positions[genes[0]]+y_positions[genes[-1]])/2
        pos+=.48
    low,high=-.66,max(y_positions.values())+.66
    top,height=19.1,63
    y_mm=lambda g: top+(g-low)/(high-low)*height
    raw=model[["RNA_log2FC","Ribo_log2FC"]].to_numpy()
    lo=min(-1.5,np.floor(raw.min()*2)/2); hi=max(1,np.ceil(raw.max()*2)/2)
    limit = max(1, np.ceil(model.delta_RPF_over_RNA.abs().max()*2)/2)
    normal = Normalize(-limit, limit)
    dx=52.2
    for k,idx in enumerate(indices):
        batch,title,treatment,color,*_=STUDIES[idx]
        left=20.7+k*dx
        if standalone or k == 0:
            canvas.text(left-6 if standalone else 0.45,4.6,"abc"[idx] if standalone else "a",11.6,weight="bold")
        canvas.text(left,4.9,title,9.7,weight="bold",color=color)
        canvas.text(left,10,treatment,7.4,color=GREY)
        ax=canvas.axis(left,top,34.5,height)
        ax.set(xlim=(lo-.10,hi+.10),ylim=(high,low))
        ax.spines[["top","left","right"]].set_visible(False)
        ax.spines["bottom"].set_linewidth(.6)
        ax.set_yticks([])
        ticks=np.arange(lo,hi+.01,.5)
        ax.set_xticks(ticks,[f"{v:g}".replace("-","−") for v in ticks])
        ax.tick_params(axis="x",length=2.3,width=.65,pad=1.8,labelsize=7.2)
        ax.axvline(0,c="#97A3A8",lw=.75,zorder=0)
        tile=canvas.axis(left+35.6,top,10.6,height)
        tile.set(xlim=(0,1),ylim=(high,low));tile.axis("off")
        canvas.text(left+40.9,15.9,"ΔTE",8.2,ha="center",weight="bold")
        data=model[model.batch.eq(batch)].set_index("gene")
        for group,mid in centers.items():
            if k==0:
                canvas.text(3.5,y_mm(mid),group,7.7,ha="center",weight="bold",color=GREY)
            if group!="V":
                div=y_positions[GROUPS[group].split()[-1]]+.72
                ax.axhline(div,c="#CFD5D7",lw=.52,zorder=0)
        for g,y in y_positions.items():
            v=data.loc[g]; hit=v.delta_FDR<.05
            if k==0:
                canvas.text(left-1.4,y_mm(y),g,9.2,ha="right",weight="bold",color=GENE_TEXT)
            ax.plot([v.RNA_log2FC,v.Ribo_log2FC],[y,y],c=color if hit else "#79868C",lw=1.8 if hit else 1.15,zorder=1)
            ax.plot(v.RNA_log2FC,y,"o",ms=RNA_MARKER_PT,mfc="white",mec=INK,mew=1.05,zorder=2)
            ax.plot(v.Ribo_log2FC,y,"D",ms=RPF_MARKER_PT,mfc=color,mec=INK,mew=.65,zorder=3)
            fill = CMAP(normal(v.delta_RPF_over_RNA))
            tile.add_patch(Rectangle((.055,y-.42),.89,.84,fc=fill,ec=INK if hit else "none",lw=1.25))
            if hit:
                rgb = np.array(fill[:3])
                linear_rgb = np.where(rgb <= .04045, rgb/12.92, ((rgb+.055)/1.055)**2.4)
                luminance = linear_rgb @ [.2126, .7152, .0722]
                tile.text(.5,y,f"{v.delta_RPF_over_RNA:+.2f}",ha="center",va="center",
                          fontsize=7.9,fontweight="bold",color="white" if luminance < .18 else "#151A1D")
    axis_center = 20.7 + 17.25 + dx * (len(indices)-1) / 2
    canvas.text(axis_center,89.1,"log₂ fold change (stress/control)",7.7,ha="center")
    canvas.text(.45,16.0,"Complex",7.0,color=GREY)
    canvas.text(19.3,16.0,"Gene",7.4,ha="right",color=GREY)
    kax=canvas.axis(3.3,94.3,51,3.8);kax.axis("off");kax.set(xlim=(0,1),ylim=(0,1))
    for x,marker,fill,lab,ms in [(.04,"o","white","RNA",RNA_MARKER_PT),(.36,"D","#697E81","RPF",RPF_MARKER_PT)]:
        kax.plot(x,.5,marker=marker,ms=ms,mec=INK,mew=.85,mfc=fill)
        kax.text(x+.074,.5,lab,fontsize=7.8,va="center")
    bar_center_x = 51.0 if standalone else 160.5
    bar_top, bar_width, bar_height = 97.0, 22.0, 2.4  # millimetres from the top of the figure
    bar_left = bar_center_x - bar_width / 2
    cax = canvas.axis(bar_left, bar_top, bar_width, bar_height)
    cb=ColorbarBase(cax,cmap=CMAP,norm=normal,orientation="horizontal",ticks=[normal.vmin,0,normal.vmax])
    cb.outline.set_edgecolor("#727B80")
    cb.outline.set_linewidth(.45)
    cb.solids.set_rasterized(False)
    cax.set_xticks(np.linspace(-limit,limit,7)[[1,2,4,5]],minor=True)
    cax.tick_params(which="minor",length=1.5,width=.55)
    cax.set_xticklabels([f"{normal.vmin:g}".replace("-","−"),"0",f"+{normal.vmax:g}"])
    cax.tick_params(length=2.3,width=.65,pad=1,labelsize=7.8)
    canvas.text(bar_center_x,bar_top-2.7,"ΔTE",7.6,weight="bold",ha="center")

def render_profile(canvas,gene,coord,binned,x,y,width,label,show_y=True):
    length=int(coord.end-coord.start+1)
    peak=binned.mean_pct.max()
    limit=max(50,int(np.ceil(peak/10)*10))
    canvas.text(x-6.0,y-8.6,label,11.6,weight="bold")
    canvas.text(x,y-8.3,gene.removeprefix("MT-"),11.0,weight="bold",color=GENE_TEXT)
    canvas.text(x+14.0,y-8.2,f"{length} nt",7.5,color=GREY)
    ax=canvas.axis(x,y,width,26.2)
    d=binned[binned.gene.eq(gene)]
    for c,sign,col in [("control",1,CONTROL),("stress",-1,NUTRIENT_COLOR)]:
        g=d[d.condition.eq(c)]
        ax.bar(g.first_nt-.5,sign*g.mean_pct,g.last_nt-g.first_nt+1,align="edge",color=col,ec=col,lw=.32)
    stress=d[d.condition.eq("stress")]
    highest=stress.loc[stress.mean_pct.idxmax()]
    xpeak=(highest.first_nt+highest.last_nt)/2
    ax.annotate(f"{highest.mean_pct:.1f}%",(xpeak,-highest.mean_pct),
                xytext=(8,7 if highest.mean_pct>limit*.75 else -7),textcoords="offset points",
                fontsize=7.5,fontweight="bold",ha="left",va="center",color=INK,
                arrowprops={"arrowstyle":"-","lw":.45,"color":NUTRIENT_COLOR,"shrinkA":.6,"shrinkB":1})
    ax.axhline(0,lw=.55,c=INK)
    # Only the seven terminal bases shared by ND4L and ND4 have been excluded.
    if coord.excluded_overlap_nt:
        ax.axvspan(length-coord.excluded_overlap_nt+.5,length+.5,facecolor="#E8E9EA",edgecolor="#A8AFB4",hatch="////",lw=.35,zorder=0)
    ax.set(xlim=(.5,length+.5),ylim=(-limit,limit))
    ax.spines[["right","top"]].set_visible(False)
    ax.spines[["bottom","left"]].set_linewidth(.55)
    yt=[-limit, -limit/2, 0, limit/2, limit]
    ax.set_yticks(yt,[f"{abs(v):g}" for v in yt])
    if not show_y:ax.tick_params(axis="y",labelleft=False)
    ticks=[1]+[v for v in range(100,length,100) if length-v>28]+[length]
    ax.set_xticks(ticks,[str(t) for t in ticks])
    ax.tick_params(axis="both",labelsize=7.1,length=2.1,width=.65,pad=1.5)
    ax.set_xlabel("Position in CDS (nt)",fontsize=7.5,labelpad=2)
    if show_y:ax.set_ylabel("Gene P-sites (%)",fontsize=7.5,labelpad=2)
    mid=y+13.1
    canvas.text(x+width-1.7,mid-8.7,"Control",7.0,color=CONTROL,ha="right")
    canvas.text(x+width-1.7,mid+8.7,"Stress",7.0,color=INK,ha="right")

def save(canvas,path):
    canvas.fig.savefig(path,metadata={"Title":"RNA and footprint responses across mitochondrial coding genes","CreationDate":None})

LIB_COUNTS = "05_chrM_library_counts.tsv"
LIB_FACTORS = "05_chrM_joint_model_size_factors.tsv"
EXAMPLES = [("batch_11", "ND6"), ("batch_15", "CO2"), ("batch_15", "ND4L")]


def library_abundances(count_file, factor_file, model):
    counts = pd.read_csv(count_file, sep="\t").set_index("feature_id", verify_integrity=True)
    factors = pd.read_csv(factor_file, sep="\t")
    key = "library_id" if "library_id" in factors.columns else "sample_id"
    examples = []
    for batch, gene in EXAMPLES:
        data = factors[factors.batch.eq(batch)].copy()
        if data[key].duplicated().any() or data.sample_id.duplicated().any():
            raise ValueError(f"{batch}: duplicate libraries in the size-factor table")
        v = model[model.batch.eq(batch) & model.gene.eq(gene)].iloc[0]
        expected = {("RNA-seq","control"):v.n_RNA_control, ("RNA-seq","stress"):v.n_RNA_stress,
                    ("Ribo-seq","control"):v.n_Ribo_control, ("Ribo-seq","stress"):v.n_Ribo_stress}
        if data.groupby(["assay","condition"]).size().to_dict() != expected:
            raise ValueError(f"{batch}: library counts do not match the joint model")
        data["gene"] = gene
        data["library"] = data[key]
        data["count"] = counts.loc["MT-"+gene,data.sample_id].to_numpy(dtype=float)
        norm = data.external_size_factor_chrM
        if not np.isfinite(norm).all() or not norm.gt(0).all() or not data["count"].ge(0).all():
            raise ValueError(f"{batch}: invalid counts or size factors")
        data["normalized_count"] = data["count"]/norm
        data["log2_abundance"] = np.log2(data.normalized_count+1)
        baseline = data[data.condition.eq("control")].groupby("assay").log2_abundance.mean()
        data["centered_log2_abundance"] = data.log2_abundance-data.assay.map(baseline)
        examples.append(data[["batch","gene","assay","condition","library","sample_id","count",
                              "external_size_factor_chrM","normalized_count","log2_abundance","centered_log2_abundance"]])
    return pd.concat(examples,ignore_index=True)


def clean_axis(ax, show_y):
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_linewidth(.65)
    ax.tick_params(labelsize=7.4, width=.6, length=2.5, pad=2.3)
    ax.tick_params(axis="y",labelleft=show_y)
    ax.axhline(0,lw=.65,c="#9AA5A8",zorder=0)


def render_complexes(canvas, model, y):
    canvas.text(1.0,y+3,"b",11.6,weight="bold")
    canvas.text(9,y+3,"RNA-adjusted footprint changes by OXPHOS complex",9.2,weight="bold")
    for k,(batch,title,_,color,*_) in enumerate(STUDIES):
        x=20.5+k*53.5
        canvas.text(x+19.7,y+10.7,title,8.3,ha="center",weight="bold",color=color)
        ax=canvas.axis(x,y+16,43,29)
        clean_axis(ax,k==0)
        ax.set(xlim=(-.47,3.5),ylim=(-1.55,1.47),yticks=[-1.5,-1,-.5,0,.5,1])
        ax.set_xticks(range(4),["I (7)","III (1)","IV (3)","V (2)"])
        if k==0:
            ax.set_ylabel("Δlog₂(TE)",fontsize=8)
        for j,(group,members) in enumerate(GROUPS.items()):
            genes=members.split()
            block=model[model.batch.eq(batch)].set_index("gene").loc[genes]
            dist=block.delta_RPF_over_RNA
            if len(genes)>1:
                ax.errorbar(j+.19,dist.mean(),yerr=dist.std(),fmt="_",ms=6,mew=1.3,
                            capsize=1.8,elinewidth=.8,color=INK,zorder=2)
            xs=j+np.linspace(-.19,.04,len(genes)) if len(genes)>1 else [j]
            for (gene,row),px in zip(block.iterrows(),xs):
                hit=row.delta_FDR<.05
                ax.plot(px,row.delta_RPF_over_RNA,"o",ms=5.4 if hit else 4.3,
                        mfc=color,mec=INK if hit else "#68757A",mew=1.1 if hit else .45,zorder=3)
                if hit:
                    ax.annotate(gene,(px,row.delta_RPF_over_RNA),xytext=(0,5),
                                textcoords="offset points",ha="center",size=7.3,weight="bold")
    canvas.text(92,y+55,"OXPHOS complex (number of mtDNA-encoded genes)",7.7,ha="center")


def render_libraries(canvas, samples, y):
    canvas.text(1,y+3,"c",11.6,weight="bold")
    canvas.text(9,y+3,"RNA and RPF abundance in individual libraries",9.2,weight="bold")
    canvas.text(174,y+3,"Open, control    Filled, stress",7.4,ha="right",color=GREY)
    limit=max(1,np.ceil(samples.centered_log2_abundance.abs().max()*2)/2)
    for k,(batch,gene) in enumerate(EXAMPLES):
        x=20.5+k*53.5
        _,title,_,color,*_=next(s for s in STUDIES if s[0]==batch)
        canvas.text(x+21,y+10.0,gene,9,weight="bold",ha="center")
        canvas.text(x+21,y+15,title,7.7,color=color,ha="center",weight="bold")
        ax=canvas.axis(x,y+19,43,28)
        clean_axis(ax,k==0)
        ax.set(xlim=(-.6,1.6),ylim=(-limit-.06,limit+.06),yticks=np.arange(-limit,limit+.01,.5))
        ax.set_xticks([0,1],["RNA","RPF"])
        if k==0:
            ax.set_ylabel("Centered log₂ abundance",fontsize=7.7)
        subset=samples[samples.batch.eq(batch) & samples.gene.eq(gene)]
        for j,(assay,marker) in enumerate([("RNA-seq","o"),("Ribo-seq","D")]):
            for condition,shift in [("control",-.17),("stress",.17)]:
                vals=subset[(subset.assay==assay)&(subset.condition==condition)].sort_values("library").centered_log2_abundance
                pos=j+shift
                ax.hlines(vals.mean(),pos-.14,pos+.14,color=INK,lw=1.0,zorder=1)
                ax.scatter(pos+np.linspace(-.10,.10,len(vals)),vals,s=20 if marker=="o" else 17,
                           marker=marker,facecolor="white" if condition=="control" else color,
                           edgecolor=INK,lw=.65,zorder=3)


def draw(model,coords,bins,means,samples,out):
    width=178
    full=Layout(width,221)
    render_effects(full,model,range(3))
    render_complexes(full,model,105.5)
    render_libraries(full,samples,165.5)
    save(full,out/(NAME+".pdf"))
    full.fig.savefig(out/(NAME+".png"),dpi=220)
    plt.close(full.fig)
    panel_a = Layout(width,105.5)
    render_effects(panel_a,model,range(3))
    save(panel_a,out/"Figure_2a_three_stresses.pdf")
    plt.close(panel_a.fig)
    panel_b = Layout(width,58.5)
    render_complexes(panel_b,model,0)
    save(panel_b,out/"Figure_2b_OXPHOS_complexes.pdf")
    plt.close(panel_b.fig)
    panel_c = Layout(width,55.5)
    render_libraries(panel_c,samples,0)
    save(panel_c,out/"Figure_2c_individual_libraries.pdf")
    plt.close(panel_c.fig)
    samples.to_csv(out/"Figure_2c_library_values.tsv",sep="\t",index=False)
    summary = model.groupby(["batch","complex"]).delta_RPF_over_RNA.agg(["count","mean","std"])
    summary.to_csv(out/"Figure_2b_complex_summary.tsv",sep="\t")
    for idx,(batch,*_) in enumerate(STUDIES):
        panel=Layout(68.8,109)
        render_effects(panel,model,[idx],True)
        save(panel,out/f"Figure_2{'abc'[idx]}_{batch}_gene_effects.pdf")
        plt.close(panel.fig)
    for label,gene in zip("de",PROFILES):
        c=coords.loc[gene]
        w=(c.end-c.start+1)*.142
        panel=Layout(w+21,58)
        panel.text(14.5,4.5,"HepG2 · amino acid starvation, 2 h",6.7,color=GREY)
        render_profile(panel,gene,c,means,14.5,19.0,w,label)
        panel.text(14.5,54.4,"15-nt bins · 3 libraries per condition",6.5,color=GREY)
        save(panel,out/f"Figure_2{label}_{gene[3:]}_CDS_profile.pdf")
        plt.close(panel.fig)
    model.to_csv(out/"Figure_2_model_values.tsv",sep="\t",index=False)
    bins.to_csv(out/"Figure_2_position_by_library.tsv",sep="\t",index=False)
    means.to_csv(out/"Figure_2_position_means.tsv",sep="\t",index=False)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    choose=parser.add_mutually_exclusive_group()
    choose.add_argument("--root",type=Path)
    choose.add_argument("--source",type=Path)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if args.source:
        model_path=args.source/"Figure_2_final_all_features.tsv"
        profile=args.source/PROFILE_TABLE; coord=args.source/COORD_TABLE
        out=args.output or Path.cwd()/"10_figprep"/"13_figure2_gene_responses"
    else:
        root=(args.root or Path.cwd()).expanduser().resolve()
        base=next((p for p in (root,root/"mapping/12_chrM_feature_analysis",root/"12_chrM_feature_analysis") if (p/"07_matrices").is_dir()),None)
        if base is None:parser.error("Cannot locate 12_chrM_feature_analysis/07_matrices")
        model_path=base/"07_matrices"/NATIVE_MODEL;profile=base/"07_matrices"/PROFILE_TABLE;coord=base/"11_qc"/COORD_TABLE
        out=args.output or base/"10_figprep"/"13_figure2_gene_responses"
    count_dir = args.source or base/"05_feature_counts"
    factor_dir = args.source or base/"11_qc"
    model=read_model(model_path)
    samples=library_abundances(count_dir/LIB_COUNTS,factor_dir/LIB_FACTORS,model)
    coords,bins,means=get_profiles(profile,coord,model)
    out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Liberation Sans","DejaVu Sans"],"pdf.fonttype":42,
                         "text.color":INK,"axes.edgecolor":INK,"xtick.color":INK,"ytick.color":INK,"hatch.linewidth":.35})
    with TemporaryDirectory(dir=out) as tmp:
        stage=Path(tmp);draw(model,coords,bins,means,samples,stage)
        for file in stage.iterdir():file.replace(out/file.name)
    print(out.resolve()/(NAME+".pdf"))

if __name__=="__main__":
    main()
