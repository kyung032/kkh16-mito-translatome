#!/usr/bin/env python3
"""Summarize OXPHOS effects across gene origins and complexes."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


STUDY = {"batch_06": ("Tunicamycin", "#AA810C"), "batch_11": ("LPS", "#BA5B29"),
         "batch_15": ("Amino acid deprivation", "#397C54")}
COMPLEX = ["I", "II", "III", "IV", "V"]
METRICS = {"RNA_log2FC": "RNA log₂ fold change", "RPF_log2FC": "RPF log₂ fold change",
           "deltaTE": "RNA-adjusted RPF change (ΔTE, log₂)"}


def summary(data, flag):
    records = []
    for (batch, complex_id, origin), group in data.groupby(["batch", "complex", "origin"], sort=False):
        observed = group[group.status.eq("estimated")]
        for metric in METRICS:
            vals = observed[metric].dropna()
            records.append({
                "batch": batch, "study": STUDY[batch][0], "complex": complex_id, "origin": origin,
                "metric": metric, "membership_set": flag, "n_in_inventory": len(group), "n_estimated": len(vals),
                "n_positive": int((vals > 0).sum()), "n_negative": int((vals < 0).sum()),
                "median": vals.median() if len(vals) else np.nan,
                "q25": vals.quantile(.25) if len(vals) else np.nan,
                "q75": vals.quantile(.75) if len(vals) else np.nan,
            })
    return pd.DataFrame(records)


def draw(data, metric):
    fig, axes = plt.subplots(1, 3, figsize=(7.35, 3.55), sharex=True, sharey=True)
    negative = data[metric].min()
    positive = data[metric].max()
    limit = max(.5, abs(negative)*1.07, abs(positive)*1.07)
    for ax, (batch, (name, color)) in zip(axes, STUDY.items()):
        ax.axvline(0, c="#a1a7ab", lw=.75)
        panel = data[data.batch.eq(batch)]
        for y, complex_id in enumerate(COMPLEX):
            for origin, offset in [("nDNA", -.15), ("mtDNA", .15)]:
                x = panel.loc[panel.complex.eq(complex_id) & panel.origin.eq(origin), metric].dropna().sort_values()
                fill = "white" if origin == "nDNA" else color
                jitter = np.zeros(1) if len(x) == 1 else (np.arange(len(x)) % 4 - 1.5) * .045
                ax.scatter(x, y+offset+jitter, s=10.5, edgecolor=color, facecolor=fill, lw=.57, alpha=.86, zorder=3)
                if len(x):
                    ax.plot(x.median(), y+offset, marker="|", color="#23313b",
                            markersize=10, markeredgewidth=1.05, zorder=4)
        ax.set_title(name, fontsize=8.7, color=color, pad=9)
        ax.set(xlim=(-limit, limit), ylim=(4.5, -.5))
        ax.set_yticks(range(len(COMPLEX)), COMPLEX, fontsize=8)
        ax.tick_params(axis="x", labelsize=7.5)
        ax.tick_params(axis="y", length=0)
        ax.spines[["top", "right", "left"]].set_visible(False)
    axes[0].set_ylabel("OXPHOS complex", fontsize=8.5)
    handles = [Line2D([], [], marker="o", color="#65747f", markerfacecolor="white", ls="", label="nDNA"),
               Line2D([], [], marker="o", color="#65747f", ls="", label="mtDNA"),
               Line2D([], [], marker="|", color="#23313b", ls="", label="Median")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.51,.035),
               frameon=False, ncol=3, fontsize=8, handletextpad=.35)
    fig.supxlabel(METRICS[metric], x=.55, y=.165, fontsize=8.8)
    fig.subplots_adjust(left=.13, right=.98, bottom=.245, top=.89, wspace=.18)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    args = parser.parse_args()
    out = args.run_dir
    data = pd.concat([pd.read_csv(out / b / "14b_oxphos_effects.tsv", sep="\t") for b in STUDY], ignore_index=True)
    if data.groupby("batch").size().to_dict() != dict.fromkeys(STUDY, 100) or data.duplicated(["batch", "gene_id"]).any():
        raise ValueError("Expected 100 unique annotated OXPHOS rows per study.")
    primary = data[data.primary_subunit_set.eq(1)]
    if primary.groupby(["batch", "origin"]).size().to_dict() != {
        (batch, origin): n for batch in STUDY for origin, n in [("nDNA", 85), ("mtDNA", 13)]
    }:
        raise ValueError("Primary membership must contain 85 nuclear and 13 mtDNA genes per study.")
    usable = primary[primary.status.eq("estimated")]
    if set(usable.batch) != set(STUDY) or set(usable.origin) != {"nDNA", "mtDNA"}:
        raise ValueError("Incomplete or unsupported results across studies or origins.")
    support = usable.groupby(["batch", "origin"]).size().unstack(fill_value=0)
    if not support.gt(0).all().all():
        raise ValueError("Each study needs at least one supported effect per origin.")
    tab = pd.concat([summary(primary, "primary_subunit_set"),
                     summary(data, "mitopathways_subunits_including_auxiliary")], ignore_index=True)
    mt_nuc = tab.pivot(index=["batch","study","complex","metric","membership_set"], columns="origin",
                       values="median").reset_index()
    mt_nuc["mtDNA_minus_nDNA_median_descriptive"] = mt_nuc.mtDNA - mt_nuc.nDNA
    data.to_csv(out/"14c_gene_effects.tsv", sep="\t", index=False, na_rep="NA")
    tab.to_csv(out/"14c_complex_summary.tsv", sep="\t", index=False, na_rep="NA")
    mt_nuc.to_csv(out/"14c_origin_medians.tsv", sep="\t", index=False, na_rep="NA")
    mpl.rcParams.update({"pdf.fonttype":42, "svg.fonttype":"none", "axes.linewidth":1.0})
    with PdfPages(out/"14c_OXPHOS_figures.pdf") as pdf:
        for metric in METRICS:
            fig = draw(usable, metric)
            pdf.savefig(fig)
            if metric == "deltaTE":
                fig.savefig(out/"14c_OXPHOS_deltaTE.svg")
            plt.close(fig)
    print(support.to_string())
    print(out/"14c_OXPHOS_figures.pdf")


if __name__ == "__main__":
    main()
