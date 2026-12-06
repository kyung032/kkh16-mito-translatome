#!/usr/bin/env python3
"""Recompute the four nuclear MitoCarta pathways from the reviewed Step 11 inputs."""
import argparse
from datetime import datetime
import fcntl
import hashlib
import importlib
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from zipfile import BadZipFile, ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
KEY = ["batch", "contrast_id", "gene_id"]
PANELS = "11g_Figure_1fg_MitoCarta"
REFIT_NAME = "KKH16_11C_refit_results.zip"
REFIT_06 = "batch_06/deltaTE_results.tsv"
PATHWAYS = {
    "OXPHOS subunits": "OXPHOS\nsubunits",
    "Mitochondrial ribosome": "Mitoribosomal\nproteins",
    "mtRNA metabolism": "mtRNA\nmetabolism",
    "Protein import and sorting": "Protein import\nand sorting",
}
MATCHED = "median_difference_abundance_matched"
UNMATCHED = "median_difference_unmatched"
REFIT_DIR = Path("07_matrices/11c_nuclear_library_refit")
MATRIX_DIR = Path("07_matrices/11g_mitocarta_pathways")
FIGURE_DIR = Path("10_figprep/11_nuclear_mitocarta")
PATHWAYS_FILE = Path("02_ref/11g_mitopathways3_selected.tsv")
BASELINE = Path("07_matrices/11e_nuclear_mitocarta/11e_nuclear_medians.tsv")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def find_refit(root):
    folder = root / REFIT_DIR
    reviewed = folder / "11E_source" / REFIT_NAME
    if reviewed.is_file():
        return reviewed
    candidates = sorted(folder.glob("**/" + REFIT_NAME))
    require(candidates, f"11C refit ZIP을 찾을 수 없습니다: {folder}")
    # Only batch_06 is used by the nine primary contrasts in this analysis.
    checksums = set()
    for candidate in candidates:
        with ZipFile(candidate) as bundle:
            checksums.add(hashlib.sha256(bundle.read(REFIT_06)).hexdigest())
    require(len(checksums) == 1,
            "batch_06 refit이 여러 버전입니다. 11E에서 사용한 ZIP을 --refit으로 지정하세요.")
    return candidates[-1]


def load_reviewed_effects(root, refit, original):
    mapping = root.parent
    tables = mapping / "05_tables"
    meta_path = tables / original.META
    ref = root / "02_ref/11_Human_MitoCarta3_reference.tsv"
    universe = mapping / "02_ref/rebuild/gene_universe_analysis_included.tsv"
    effects, audit = original.load_inputs(meta_path, ref, universe)

    baseline = pd.read_csv(root / BASELINE, sep="\t")
    primary = baseline.loc[baseline.role.eq("primary")].reset_index(drop=True)
    require(len(primary) == 9 and primary.study.nunique() == 8 and primary.batch.is_unique,
            "11E의 주 분석 9개 비교와 8개 연구를 확인할 수 없습니다.")
    require("batch_06" in set(primary.batch), "11E의 batch_06 주 분석 비교가 없습니다.")
    effects = effects[effects.batch.isin(primary.batch)].copy()

    base = pd.read_csv(tables / "05_nbglm_deltaTE_master.tsv", sep="\t",
                       usecols=KEY + ["baseMean", "log2FC_deltaTE"])
    effects = effects.merge(base[base.batch.isin(primary.batch)], on=KEY, how="left",
                            validate="one_to_one")
    require(np.allclose(effects.beta_deltaTE, effects.log2FC_deltaTE, atol=1e-8, rtol=0),
            "Step 05 ΔTE와 Step 06 ΔTE가 일치하지 않습니다.")
    with ZipFile(refit) as bundle:
        with bundle.open(REFIT_06) as stream:
            reviewed = pd.read_csv(stream, sep="\t", usecols=["gene_id", "baseMean", "log2FC_deltaTE"])
    reviewed = reviewed.set_index("gene_id", verify_integrity=True)
    effects = effects.loc[~effects.batch.eq("batch_06") | effects.gene_id.isin(reviewed.index)].copy()
    is_refit = effects.batch.eq("batch_06")
    effects.loc[is_refit, "beta_deltaTE"] = effects.loc[is_refit, "gene_id"].map(reviewed.log2FC_deltaTE)
    effects.loc[is_refit, "baseMean"] = effects.loc[is_refit, "gene_id"].map(reviewed.baseMean)
    require(np.isfinite(effects[["beta_deltaTE", "baseMean"]]).all().all() and effects.baseMean.ge(0).all(),
            "유효하지 않은 ΔTE 또는 baseMean 값이 있습니다.")

    shared_count = effects.groupby("gene_id").batch.nunique()
    shared_ids = shared_count.index[shared_count.eq(len(primary))]
    for row in primary.itertuples(index=False):
        group = effects.loc[effects.batch.eq(row.batch)]
        require(set(group.contrast_id) == {row.contrast_id}, f"11E contrast 불일치: {row.batch}")
        mito = group.loc[group.mito, "beta_deltaTE"]
        other = group.loc[~group.mito, "beta_deltaTE"]
        common = group[group.gene_id.isin(shared_ids)]
        require((len(mito), len(other), int(common.mito.sum()), int((~common.mito).sum()))
                == (row.n_mito, row.n_other, row.common_n_mito, row.common_n_other),
                f"11E 유전자 수 불일치: {row.batch}")
        reconstructed = [mito.median(), other.median(), original.meddiff(group),
                         original.meddiff(common), original.expression_sensitivity(group)]
        expected = [row.median_mito, row.median_other, row.difference,
                    row.common_difference, row.baseMean_matched_difference]
        require(np.allclose(reconstructed, expected, atol=1e-8, rtol=0),
                f"11E 기준 효과 불일치: {row.batch}")
    return effects, audit, primary


def summarize_pathways(effects, audit, primary, pathway_path, original):
    membership = pd.read_csv(pathway_path, sep="\t", dtype=str)
    require(set(membership.pathway) == set(PATHWAYS) and not membership.duplicated().any(),
            "MitoPathways 기능군 또는 membership이 유효하지 않습니다.")
    genes = membership.merge(audit, on="symbol", how="left", validate="many_to_one")
    require(genes.status.notna().all(), "MitoCarta 참조에 없는 pathway symbol이 있습니다.")
    included = genes.loc[genes.selected_id.ne("")]
    groups = {label: set(included.loc[included.pathway.eq(label), "selected_id"]) for label in PATHWAYS}
    stats = []
    for row in primary.itertuples(index=False):
        mito = effects.loc[effects.batch.eq(row.batch) & effects.mito].copy()
        for label, ids in groups.items():
            member = mito.gene_id.isin(ids)
            require(member.any() and (~member).any(), f"비교 불가: {row.batch} {label}")
            selected = mito.loc[member, "beta_deltaTE"]
            remainder = mito.loc[~member, "beta_deltaTE"]
            matched = original.expression_sensitivity(mito.assign(mito=member))
            stats.append({
                "batch": row.batch,
                "study": row.study,
                "contrast_id": row.contrast_id,
                "contrast": row.contrast,
                "pathway": label,
                "n_pathway": len(selected),
                "n_other_nuclear_mitocarta": len(remainder),
                "pathway_median_deltaTE": selected.median(),
                "other_median_deltaTE": remainder.median(),
                "matched_other_median_deltaTE": selected.median() - matched,
                UNMATCHED: selected.median() - remainder.median(),
                MATCHED: matched,
            })
    results = pd.DataFrame(stats)
    require(len(results) == 36 and np.isfinite(results[MATCHED]).all(), "9 × 4 결과가 완전하지 않습니다.")
    return results, genes


def draw(primary, stats, folder):
    width, height = 174, 46  # mm
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7.25, "text.color": "#202D37", "axes.labelcolor": "#202D37",
        "axes.edgecolor": "#53616A", "axes.linewidth": 0.55,
        "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "KKH16-11G",
        "savefig.transparent": True,
    })
    fig = plt.figure(figsize=(width / 25.4, height / 25.4))
    ink, secondary, accent, zero = "#202D37", "#4B5964", "#285D6A", "#87979D"

    def put(x, y, msg, **opts):
        return fig.text(x / width, y / height, msg, **opts)

    def axes(x, y, w, h):
        return fig.add_axes((x / width, y / height, w / width, h / height))

    put(0.6, 42.2, "f", fontsize=10.5, fontweight="bold")
    put(5.3, 42.2, "Nuclear MitoCarta across nine contrasts", fontsize=8.3, fontweight="bold")
    put(5.3, 39.0, "MitoCarta − other nuclear coding genes", fontsize=7.1, color=secondary)
    put(102.5, 42.2, "g", fontsize=10.5, fontweight="bold")
    put(107.2, 42.2, "Pathways within nuclear MitoCarta", fontsize=8.3, fontweight="bold")

    left = axes(43.5, 11.7, 54.4, 23.7)
    y = np.arange(len(primary))
    left.set_ylim(8.5, -0.5)
    left.set_xlim(-.253, .446)
    left.set_xticks([-.2, -.1, 0, .1, .2, .3, .4], ["−0.2", "−0.1", "0", "0.1", "0.2", "0.3", "0.4"])
    left.set_yticks([])
    left.grid(axis="x", color="#E7EBED", linewidth=.48)
    left.axvline(0, color=zero, linewidth=.72)
    left.spines[["left", "right", "top"]].set_visible(False)
    left.tick_params(axis="x", length=2, width=.55, pad=2, labelsize=7.0)
    left.set_xlabel("Difference in median ΔTE (log₂)", labelpad=2.2, fontsize=7.3)
    for yi, row in enumerate(primary.itertuples(index=False)):
        left.annotate(row.contrast, (0, yi), xycoords=("axes fraction", "data"),
                      xytext=(-43.7, 0), textcoords="offset points", ha="right",
                      va="center", fontsize=6.8, color=ink, annotation_clip=False)
        left.annotate(row.study, (0, yi), xycoords=("axes fraction", "data"),
                      xytext=(-5.0, 0), textcoords="offset points", ha="right",
                      va="center", fontsize=6.2, color=secondary, annotation_clip=False)
    markers = [
        ("difference", -.25, "o", accent, accent, "All evaluable genes"),
        ("common_difference", 0., "o", secondary, "none", "Shared genes"),
        ("baseMean_matched_difference", .25, "x", secondary, "none", "Abundance-matched"),
    ]
    handles = []
    for column, offset, marker, edge, face, label in markers:
        attrs = dict(linestyle="none", marker=marker, markeredgecolor=edge,
                     markerfacecolor=face, markersize=3.2, markeredgewidth=.65)
        left.plot(primary[column], y + offset, **attrs)
        handles.append(Line2D([], [], label=label, **attrs))
    fig.legend(handles=handles, loc="center", ncol=3, frameon=False, fontsize=6.75,
               bbox_to_anchor=(53 / width, 2.15 / height), handlelength=.75,
               handletextpad=.34, columnspacing=1.05, borderaxespad=0)

    right = axes(105.5, 11.7, 66.2, 23.7)
    matrix = stats.pivot(index="batch", columns="pathway", values=MATCHED).loc[primary.batch, list(PATHWAYS)]
    limit = max(.45, np.ceil(np.abs(matrix.to_numpy()).max() * 20) / 20)
    tiles = right.pcolormesh(np.arange(5) - .5, np.arange(10) - .5, matrix.to_numpy(),
                            cmap=LinearSegmentedColormap.from_list(
                                "pathways", ["#21618A", "#F7F7F6", "#B4372B"]),
                            norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit),
                            edgecolors="white", linewidth=.42, antialiased=True)
    right.set_ylim(*left.get_ylim())
    right.set_xticks(range(4), list(PATHWAYS.values()))
    right.xaxis.tick_top()
    right.tick_params(length=0, labelsize=6.55, pad=2.2)
    right.set_yticks([])
    for spine in right.spines.values():
        spine.set_visible(False)
    cb = fig.colorbar(tiles, cax=axes(116.8, 7.3, 43.6, 1.65), orientation="horizontal",
                      ticks=[-.4, 0, .4])
    cb.ax.set_xticklabels(["−0.4", "0", "0.4"])
    cb.ax.tick_params(length=1.9, width=.5, pad=1.45, labelsize=6.45)
    cb.outline.set_linewidth(.45)
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor("face")
    put(138.6, 1.35, "Median ΔTE diff. vs matched MitoCarta (log₂)",
        fontsize=6.6, ha="center", color=ink)

    fig.savefig(folder / (PANELS + ".pdf"), metadata={"CreationDate": None, "Creator": "KKH16 Step 11G"})
    fig.savefig(folder / (PANELS + ".svg"), metadata={"Date": None, "Creator": "KKH16 Step 11G"})
    fig.savefig(folder / (PANELS + ".png"), dpi=600)
    plt.close(fig)


def publish(project, work, files):
    # Validate every target and stage every changed file before any replacement.
    updates = []
    for target, source in files.items():
        require(target.resolve() == target and project in target.parents, f"잘못된 출력 위치: {target}")
        require(not target.exists() or target.is_file(), f"출력 경로가 파일이 아닙니다: {target}")
        if target.is_file() and digest(target) == digest(source):
            continue
        staged = work / f"publish_{len(updates)}"
        shutil.copy2(source, staged)
        require(digest(staged) == digest(source), f"복사 확인 실패: {target}")
        updates.append((target, staged))
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    archive = project / "99_archive" / ("11G_" + timestamp)
    backups, written = {}, []
    try:
        for target, staged in updates:
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists():
                backup = archive / target.relative_to(project)
                backup.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(target, backup)
                backups[target] = backup
            os.replace(staged, target)
            written.append(target)
    except BaseException:
        for target in reversed(written):
            if target in backups:
                shutil.copy2(backups[target], target)
            else:
                target.unlink()
        raise
    return len(written), archive if backups else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--refit", type=Path, help="11E에서 사용한 11C refit ZIP")
    parser.add_argument("--pathways", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--workflow", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    root = args.root.resolve()
    try:
        require(root.name == "12_chrM_feature_analysis" and root.parent.name == "mapping" and root.is_dir(),
                "기존 프로젝트의 mapping/12_chrM_feature_analysis를 지정하세요.")
        project = root.parent.parent
        original_script = root / "03_scripts/11_nuclear_mitocarta.py"
        require(original_script.is_file(), f"기존 Step 11 코드가 없습니다: {original_script}")
        sys.path.insert(0, str(original_script.parent))
        original = importlib.import_module("11_nuclear_mitocarta")
        refit = args.refit.resolve() if args.refit else find_refit(root)
        pathway_path = args.pathways or (root / PATHWAYS_FILE)
        effects, audit, primary = load_reviewed_effects(root, refit, original)
        stats, genes = summarize_pathways(effects, audit, primary, pathway_path, original)

        with TemporaryDirectory(dir=project, prefix=".kkh16-11g-") as tmp:
            work = Path(tmp)
            table = work / "11g_mitocarta_pathway_effects.tsv"
            gene_map = work / "11g_mitocarta_pathway_gene_map.tsv"
            stats.to_csv(table, sep="\t", index=False, lineterminator="\n", float_format="%.12g")
            genes.to_csv(gene_map, sep="\t", index=False, lineterminator="\n")
            draw(primary, stats, work)
            files = {
                root / "03_scripts/11g_mitocarta_pathways.py": Path(__file__).resolve(),
                root / PATHWAYS_FILE: pathway_path,
                root / MATRIX_DIR / table.name: table,
                root / MATRIX_DIR / gene_map.name: gene_map,
            }
            if args.workflow:
                files[root / "13_workflow/KKH16_Step11G_261125.md"] = args.workflow
            for ext in (".pdf", ".svg", ".png"):
                name = PANELS + ext
                files[root / FIGURE_DIR / name] = work / name
            submission = project / "submission/G3_Genes|Genomes|Genetics"
            if submission.is_dir():
                files[submission / "figure/Figure_1_panels/Figure_1fg_MitoCarta_11G.pdf"] = work / (PANELS + ".pdf")
            lock_path = root / "03_scripts/.11g_publish.lock"
            with lock_path.open("a") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                count, backup = publish(project, work, files)
        print(f"11G PASS | 9 contrasts / 8 studies / 4 pathways | 11E 대조 완료 | 갱신 {count}개")
        print("그림", root / FIGURE_DIR / (PANELS + ".pdf"))
        print("결과", root / MATRIX_DIR / table.name)
        if submission.is_dir():
            print("투고용 패널", submission / "figure/Figure_1_panels/Figure_1fg_MitoCarta_11G.pdf")
        if backup:
            print("이전 11G 파일", backup)
    except (ValueError, OSError, KeyError, ImportError, BadZipFile) as exc:
        parser.exit(1, f"11G 중단 | {exc}\n")


if __name__ == "__main__":
    main()

