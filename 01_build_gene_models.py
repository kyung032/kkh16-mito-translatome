#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Tuple, Iterable, Set


EXON = "exon"
CDS = "CDS"
TRANSCRIPT = "transcript"
GENE = "gene"


@dataclass
class TranscriptRec:
    gene_id: str
    tx_id: str
    gene_name: str
    chrom: str
    strand: str
    gene_type: str = ""
    tx_type: str = ""
    tags: Set[str] = field(default_factory=set)
    exon_intervals: List[Tuple[int, int]] = field(default_factory=list)
    cds_intervals: List[Tuple[int, int]] = field(default_factory=list)

    @property
    def exon_bp(self) -> int:
        return sum(max(0, e - s + 1) for s, e in self.exon_intervals)

    @property
    def cds_bp(self) -> int:
        return sum(max(0, e - s + 1) for s, e in self.cds_intervals)

    @property
    def is_mane_select(self) -> int:
        return int(any(t in {"MANE_Select", "MANE Plus Clinical", "MANE_Plus_Clinical"} for t in self.tags))

    @property
    def appris_rank(self) -> int:
        # larger is better
        for t in self.tags:
            m = re.match(r"appris_principal_(\d+)", t)
            if m:
                return 100 - int(m.group(1))
        if "appris_principal" in self.tags:
            return 100
        for t in self.tags:
            m = re.match(r"appris_alternative_(\d+)", t)
            if m:
                return 50 - int(m.group(1))
        if "appris_alternative" in self.tags:
            return 50
        return 0


def open_text_maybe_gzip(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def parse_gtf_attrs(attr_text: str) -> Dict[str, List[str]]:
    out: Dict[str, List[str]] = defaultdict(list)
    for part in attr_text.strip().split(";"):
        part = part.strip()
        if not part or " " not in part:
            continue
        key, val = part.split(" ", 1)
        out[key].append(val.strip().strip('"'))
    return out


def attr_first(attrs: Dict[str, List[str]], *keys: str, default: str = "") -> str:
    for k in keys:
        vals = attrs.get(k)
        if vals:
            return vals[0]
    return default


def stable_id(x: str) -> str:
    return x.split(".", 1)[0]


def get_biotype(attrs: Dict[str, List[str]], prefix: str) -> str:
    return attr_first(attrs, f"{prefix}_type", f"{prefix}_biotype", "gene_type", "gene_biotype", default="")


def merge_intervals(intervals: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    xs = sorted((int(s), int(e)) for s, e in intervals if int(s) <= int(e))
    if not xs:
        return []
    merged = [list(xs[0])]
    for s, e in xs[1:]:
        if s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def trim_intervals_by_codons(intervals: List[Tuple[int, int]], strand: str, trim5_codons: int = 15, trim3_codons: int = 5) -> List[Tuple[int, int]]:
    # intervals should be transcript-order-aware by genomic sort + strand handling
    trim5 = trim5_codons * 3
    trim3 = trim3_codons * 3
    merged = merge_intervals(intervals)
    if not merged:
        return []

    # flatten in transcript order
    ordered = merged if strand == "+" else list(reversed(merged))
    segs = [(s, e, e - s + 1) for s, e in ordered]
    total_bp = sum(L for _, _, L in segs)
    if total_bp <= (trim5 + trim3):
        return []

    # trim from 5'
    out = []
    remaining_trim5 = trim5
    for s, e, L in segs:
        if remaining_trim5 >= L:
            remaining_trim5 -= L
            continue
        if strand == "+":
            s2 = s + remaining_trim5
            e2 = e
        else:
            s2 = s
            e2 = e - remaining_trim5
        out.append([s2, e2])
        remaining_trim5 = 0

    # trim from 3'
    ordered2 = out if strand == "+" else list(reversed(out))
    remaining_trim3 = trim3
    out2 = []
    for s, e in reversed(ordered2):
        L = e - s + 1
        if remaining_trim3 >= L:
            remaining_trim3 -= L
            continue
        if strand == "+":
            s2 = s
            e2 = e - remaining_trim3
        else:
            s2 = s + remaining_trim3
            e2 = e
        out2.append([s2, e2])
        remaining_trim3 = 0
    out2 = list(reversed(out2))
    final = [(s, e) for s, e in out2 if s <= e]
    return merge_intervals(final)


def saf_rows_from_intervals(gene_id: str, chrom: str, strand: str, intervals: List[Tuple[int, int]]) -> List[Dict[str, object]]:
    rows = []
    for i, (s, e) in enumerate(intervals, start=1):
        rows.append({
            "GeneID": gene_id,
            "Chr": chrom,
            "Start": s,
            "End": e,
            "Strand": strand,
            "FeatureID": f"{gene_id}.part{i}",
        })
    return rows


def write_tsv(path: Path, rows: Iterable[Dict[str, object]], fieldnames: List[str]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fw:
        w = csv.DictWriter(fw, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def build_models(gtf: Path, include_gene_ids: Set[str]):
    tx: Dict[str, TranscriptRec] = {}
    gene_names: Dict[str, str] = {}
    gene_chrom: Dict[str, str] = {}
    gene_strand: Dict[str, str] = {}

    with open_text_maybe_gzip(gtf) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                continue
            chrom, source, feature, start, end, score, strand, frame, attrs_txt = cols
            attrs = parse_gtf_attrs(attrs_txt)
            gene_id_raw = attr_first(attrs, "gene_id")
            if not gene_id_raw:
                continue
            gene_id = stable_id(gene_id_raw)
            if gene_id not in include_gene_ids:
                continue
            gene_name = attr_first(attrs, "gene_name", default=gene_id)
            gene_type = get_biotype(attrs, "gene")
            tx_id_raw = attr_first(attrs, "transcript_id")
            tx_id = stable_id(tx_id_raw) if tx_id_raw else ""
            tx_type = get_biotype(attrs, "transcript")
            tags = set(attrs.get("tag", []))

            gene_names[gene_id] = gene_name
            gene_chrom[gene_id] = chrom
            gene_strand[gene_id] = strand

            if feature in {TRANSCRIPT, EXON, CDS} and tx_id:
                if tx_id not in tx:
                    tx[tx_id] = TranscriptRec(
                        gene_id=gene_id,
                        tx_id=tx_id,
                        gene_name=gene_name,
                        chrom=chrom,
                        strand=strand,
                        gene_type=gene_type,
                        tx_type=tx_type,
                        tags=set(tags),
                    )
                else:
                    tx[tx_id].tags |= tags
                    if tx_type and not tx[tx_id].tx_type:
                        tx[tx_id].tx_type = tx_type
                if feature == EXON:
                    tx[tx_id].exon_intervals.append((int(start), int(end)))
                elif feature == CDS:
                    tx[tx_id].cds_intervals.append((int(start), int(end)))

    # keep only protein-coding tx with CDS
    tx_by_gene: Dict[str, List[TranscriptRec]] = defaultdict(list)
    for rec in tx.values():
        if rec.gene_id not in include_gene_ids:
            continue
        if rec.tx_type != "protein_coding":
            continue
        if rec.cds_bp <= 0:
            continue
        rec.exon_intervals = merge_intervals(rec.exon_intervals)
        rec.cds_intervals = merge_intervals(rec.cds_intervals)
        tx_by_gene[rec.gene_id].append(rec)

    return tx_by_gene, gene_names, gene_chrom, gene_strand


def choose_longest_transcript(recs: List[TranscriptRec]) -> TranscriptRec:
    # CDS length > exon length > MANE > APPRIS > transcript id
    return sorted(
        recs,
        key=lambda r: (r.cds_bp, r.exon_bp, r.is_mane_select, r.appris_rank, r.tx_id),
        reverse=True,
    )[0]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--gene-universe", required=True, help="gene_universe_analysis_included.tsv")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    gtf = Path(args.gtf)
    gene_universe_fp = Path(args.gene_universe)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    include_gene_ids: Set[str] = set()
    with open(gene_universe_fp, "r", encoding="utf-8") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        for row in rdr:
            include_gene_ids.add(row["gene_id"])

    tx_by_gene, gene_names, gene_chrom, gene_strand = build_models(gtf, include_gene_ids)

    longest_meta_rows = []
    unified_meta_rows = []
    longest_rna_saf = []
    longest_ribo_saf = []
    unified_rna_saf = []
    unified_ribo_saf = []

    for gene_id in sorted(include_gene_ids):
        recs = tx_by_gene.get(gene_id, [])
        if not recs:
            continue
        chrom = gene_chrom[gene_id]
        strand = gene_strand[gene_id]
        gene_name = gene_names[gene_id]

        chosen = choose_longest_transcript(recs)
        chosen_trimmed_cds = trim_intervals_by_codons(chosen.cds_intervals, strand=strand)
        chosen_exons = merge_intervals(chosen.exon_intervals)
        longest_rna_saf.extend(saf_rows_from_intervals(gene_id, chrom, strand, chosen_exons))
        longest_ribo_saf.extend(saf_rows_from_intervals(gene_id, chrom, strand, chosen_trimmed_cds))
        longest_meta_rows.append({
            "gene_id": gene_id,
            "gene_name": gene_name,
            "model": "longest",
            "selected_transcript_id": chosen.tx_id,
            "selected_cds_bp": chosen.cds_bp,
            "selected_exon_bp": chosen.exon_bp,
            "selected_is_mane": chosen.is_mane_select,
            "selected_appris_rank": chosen.appris_rank,
            "n_candidate_transcripts": len(recs),
            "rna_feature_parts": len(chosen_exons),
            "ribo_feature_parts": len(chosen_trimmed_cds),
            "rna_feature_bp": sum(e - s + 1 for s, e in chosen_exons),
            "ribo_feature_bp": sum(e - s + 1 for s, e in chosen_trimmed_cds),
        })

        union_exons = merge_intervals([iv for r in recs for iv in r.exon_intervals])
        trimmed_cds_all = [iv for r in recs for iv in trim_intervals_by_codons(r.cds_intervals, strand=strand)]
        union_trimmed_cds = merge_intervals(trimmed_cds_all)
        unified_rna_saf.extend(saf_rows_from_intervals(gene_id, chrom, strand, union_exons))
        unified_ribo_saf.extend(saf_rows_from_intervals(gene_id, chrom, strand, union_trimmed_cds))
        unified_meta_rows.append({
            "gene_id": gene_id,
            "gene_name": gene_name,
            "model": "unified",
            "selected_transcript_id": "NA",
            "selected_cds_bp": max(r.cds_bp for r in recs),
            "selected_exon_bp": max(r.exon_bp for r in recs),
            "selected_is_mane": max(r.is_mane_select for r in recs),
            "selected_appris_rank": max(r.appris_rank for r in recs),
            "n_candidate_transcripts": len(recs),
            "rna_feature_parts": len(union_exons),
            "ribo_feature_parts": len(union_trimmed_cds),
            "rna_feature_bp": sum(e - s + 1 for s, e in union_exons),
            "ribo_feature_bp": sum(e - s + 1 for s, e in union_trimmed_cds),
        })

    saf_fields = ["GeneID", "Chr", "Start", "End", "Strand", "FeatureID"]
    meta_fields = [
        "gene_id", "gene_name", "model", "selected_transcript_id", "selected_cds_bp", "selected_exon_bp",
        "selected_is_mane", "selected_appris_rank", "n_candidate_transcripts", "rna_feature_parts",
        "ribo_feature_parts", "rna_feature_bp", "ribo_feature_bp"
    ]

    longest_rna_fp = outdir / "longest.rna_union_exon.saf.tsv"
    longest_ribo_fp = outdir / "longest.ribo_cds_trimmed.saf.tsv"
    unified_rna_fp = outdir / "unified.rna_union_exon.saf.tsv"
    unified_ribo_fp = outdir / "unified.ribo_cds_trimmed.saf.tsv"
    longest_meta_fp = outdir / "longest.model_gene_table.tsv"
    unified_meta_fp = outdir / "unified.model_gene_table.tsv"
    summary_fp = outdir / "gene_model_summary.tsv"

    write_tsv(longest_rna_fp, longest_rna_saf, saf_fields)
    write_tsv(longest_ribo_fp, longest_ribo_saf, saf_fields)
    write_tsv(unified_rna_fp, unified_rna_saf, saf_fields)
    write_tsv(unified_ribo_fp, unified_ribo_saf, saf_fields)
    write_tsv(longest_meta_fp, longest_meta_rows, meta_fields)
    write_tsv(unified_meta_fp, unified_meta_rows, meta_fields)

    summary_rows = [
        {"metric": "genes_included", "value": len(include_gene_ids)},
        {"metric": "genes_with_protein_coding_transcripts_and_cds", "value": len(longest_meta_rows)},
        {"metric": "longest_rna_features", "value": len(longest_rna_saf)},
        {"metric": "longest_ribo_features", "value": len(longest_ribo_saf)},
        {"metric": "unified_rna_features", "value": len(unified_rna_saf)},
        {"metric": "unified_ribo_features", "value": len(unified_ribo_saf)},
    ]
    write_tsv(summary_fp, summary_rows, ["metric", "value"])

    print(f"[OK] wrote {longest_rna_fp}")
    print(f"[OK] wrote {longest_ribo_fp}")
    print(f"[OK] wrote {unified_rna_fp}")
    print(f"[OK] wrote {unified_ribo_fp}")
    print(f"[OK] wrote {longest_meta_fp}")
    print(f"[OK] wrote {unified_meta_fp}")
    print(f"[OK] wrote {summary_fp}")


if __name__ == "__main__":
    main()
