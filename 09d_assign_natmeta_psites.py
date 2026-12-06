#!/usr/bin/env python3

import argparse
from pathlib import Path
from collections import Counter
import pandas as pd

try:
    import pysam
except ImportError:
    raise SystemExit("ERROR: pysam is required. Install with: pip install pysam")


CHR_LEN = 16569

READ_CLASS_MAP = {
    "Exact match only": "exactM_only",
    "Soft clipped single match block": "clipped_singleM_no_indel",
}


def load_manifest(path):
    df = pd.read_csv(path, sep="\t")

    required = [
        "run_accession", "batch", "study_accession", "stress_axis",
        "contrast", "assay", "condition", "bam"
    ]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Manifest missing columns: {missing}")

    df = df[df["assay"].astype(str).str.contains("Ribo", case=False, na=False)].copy()
    df = df.reset_index(drop=True)

    missing_bam = [p for p in df["bam"].astype(str) if not Path(p).exists()]
    if missing_bam:
        raise FileNotFoundError("Missing BAM paths:\n" + "\n".join(missing_bam[:20]))

    if df.empty:
        raise ValueError("No Ribo-seq rows found in manifest.")

    return df


def load_offsets(path):
    df = pd.read_csv(path, sep="\t")

    required = [
        "stress_axis", "batch", "query_length", "ref_span",
        "Read class", "off3_mode", "Evidence class",
        "Use in positional analysis", "Calibration status"
    ]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Offset table missing columns: {missing}")

    df = df[df["Use in positional analysis"].eq("Main positional assignment")].copy()

    offset_map = {}
    meta_map = {}

    for _, r in df.iterrows():
        read_class = str(r["Read class"])
        if read_class not in READ_CLASS_MAP:
            continue

        cigar_class = READ_CLASS_MAP[read_class]

        key = (
            str(r["stress_axis"]),
            str(r["batch"]),
            int(r["query_length"]),
            int(r["ref_span"]),
            cigar_class,
        )

        if key in offset_map:
            raise ValueError(f"Duplicated offset key: {key}")

        offset_map[key] = int(r["off3_mode"])
        meta_map[key] = {
            "read_class": read_class,
            "evidence_class": str(r["Evidence class"]),
            "calibration_status": str(r["Calibration status"]),
        }

    if not offset_map:
        raise ValueError("No usable main offset keys loaded.")

    return df, offset_map, meta_map


def classify_cigar(read):
    cigar = read.cigartuples or []

    query_length = int(read.query_length or 0)
    ref_span = int(read.reference_length or 0)

    left_soft = int(cigar[0][1]) if cigar and cigar[0][0] == 4 else 0
    right_soft = int(cigar[-1][1]) if cigar and cigar[-1][0] == 4 else 0

    has_soft = left_soft > 0 or right_soft > 0
    has_indel_or_complex = any(op in {1, 2, 3, 5, 6} for op, _ in cigar)

    match_blocks = [(op, n) for op, n in cigar if op in {0, 7, 8}]
    n_match_blocks = len(match_blocks)
    total_match = sum(n for _, n in match_blocks)

    if read.is_reverse:
        molecular_3p_soft = left_soft
        molecular_5p_soft = right_soft
    else:
        molecular_3p_soft = right_soft
        molecular_5p_soft = left_soft

    if (
        n_match_blocks == 1
        and total_match == ref_span
        and not has_soft
        and not has_indel_or_complex
        and query_length == ref_span
    ):
        cigar_class = "exactM_only"

    elif (
        n_match_blocks == 1
        and total_match == ref_span
        and has_soft
        and not has_indel_or_complex
    ):
        cigar_class = "clipped_singleM_no_indel"

    else:
        cigar_class = "other_or_unusable"

    return {
        "query_length": query_length,
        "ref_span": ref_span,
        "cigar_class": cigar_class,
        "left_soft": left_soft,
        "right_soft": right_soft,
        "molecular_3p_soft": molecular_3p_soft,
        "molecular_5p_soft": molecular_5p_soft,
        "cigar": read.cigarstring or "*",
    }


def molecular_3p_aligned_end(read):
    r_start = int(read.reference_start)
    r_end_inclusive = int(read.reference_end) - 1

    if read.is_reverse:
        strand = "-"
        e3 = r_start
    else:
        strand = "+"
        e3 = r_end_inclusive

    return strand, e3


def assign_psite(e3, strand, off3, chr_len):
    if strand == "+":
        p0 = e3 - off3
    else:
        p0 = e3 + off3

    return int(p0 % chr_len)


def process_one_bam(row, offset_map, meta_map, chr_len):
    sample = str(row["run_accession"])
    batch = str(row["batch"])
    stress_axis = str(row["stress_axis"])
    condition = str(row["condition"])
    contrast = str(row["contrast"])
    bam_path = str(row["bam"])

    pos_counts = Counter()
    class_counts = Counter()
    qc = Counter()

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped:
                qc["skip_unmapped"] += 1
                continue
            if read.is_secondary:
                qc["skip_secondary"] += 1
                continue
            if read.is_supplementary:
                qc["skip_supplementary"] += 1
                continue

            ref_name = bam.get_reference_name(read.reference_id)
            if ref_name not in {"chrM", "MT", "M"}:
                qc["skip_non_chrM"] += 1
                continue

            qc["primary_chrM_seen"] += 1

            cp = classify_cigar(read)

            if cp["cigar_class"] not in {"exactM_only", "clipped_singleM_no_indel"}:
                qc["skip_unusable_cigar"] += 1
                continue

            key = (
                stress_axis,
                batch,
                cp["query_length"],
                cp["ref_span"],
                cp["cigar_class"],
            )

            if key not in offset_map:
                qc["skip_no_matching_offset"] += 1
                continue

            # Important:
            # 09C final already decided which soft clipped classes are accepted.
            # Do NOT exclude individual reads by molecular 3′ soft clipping here.
            if cp["molecular_3p_soft"] > 0:
                qc["assigned_with_molecular_3p_softclip_qc"] += 1

            off3 = offset_map[key]
            meta = meta_map[key]

            strand, e3 = molecular_3p_aligned_end(read)
            p0 = assign_psite(e3, strand, off3, chr_len)

            pos_key = (
                sample, batch, stress_axis, condition, contrast,
                "chrM", strand, p0, p0 + 1
            )
            pos_counts[pos_key] += 1

            class_key = (
                sample, batch, stress_axis, condition, contrast,
                "chrM", strand, p0, p0 + 1,
                cp["query_length"], cp["ref_span"], cp["cigar_class"],
                meta["read_class"], off3,
                meta["evidence_class"], meta["calibration_status"],
                cp["cigar"], cp["left_soft"], cp["right_soft"],
                cp["molecular_5p_soft"], cp["molecular_3p_soft"],
            )
            class_counts[class_key] += 1

            qc["assigned_p_site_reads"] += 1
            qc[f"assigned_{cp['cigar_class']}"] += 1

    pos_rows = []
    for k, count in pos_counts.items():
        (
            sample, batch, stress_axis, condition, contrast,
            chrom, strand, p0, p1
        ) = k
        pos_rows.append({
            "sample_id": sample,
            "run_accession": sample,
            "batch": batch,
            "stress_axis": stress_axis,
            "condition": condition,
            "contrast": contrast,
            "chr": chrom,
            "align_strand": strand,
            "position0": p0,
            "position1": p1,
            "p_site_count": count,
        })

    class_rows = []
    for k, count in class_counts.items():
        (
            sample, batch, stress_axis, condition, contrast,
            chrom, strand, p0, p1,
            query_length, ref_span, cigar_class,
            read_class, off3,
            evidence_class, calibration_status,
            cigar, left_soft, right_soft,
            molecular_5p_soft, molecular_3p_soft,
        ) = k
        class_rows.append({
            "sample_id": sample,
            "run_accession": sample,
            "batch": batch,
            "stress_axis": stress_axis,
            "condition": condition,
            "contrast": contrast,
            "chr": chrom,
            "align_strand": strand,
            "position0": p0,
            "position1": p1,
            "query_length": query_length,
            "ref_span": ref_span,
            "cigar_class": cigar_class,
            "read_class": read_class,
            "off3": off3,
            "evidence_class": evidence_class,
            "calibration_status": calibration_status,
            "cigar": cigar,
            "left_soft": left_soft,
            "right_soft": right_soft,
            "molecular_5p_soft": molecular_5p_soft,
            "molecular_3p_soft": molecular_3p_soft,
            "p_site_count": count,
        })

    qc_row = {
        "sample_id": sample,
        "run_accession": sample,
        "batch": batch,
        "stress_axis": stress_axis,
        "condition": condition,
        "contrast": contrast,
        "bam": bam_path,
    }
    qc_row.update(dict(qc))

    return pd.DataFrame(pos_rows), pd.DataFrame(class_rows), qc_row


def add_rpm(pos):
    if pos.empty:
        return pos

    totals = (
        pos.groupby("sample_id", dropna=False)["p_site_count"]
        .sum()
        .reset_index(name="assigned_p_site_total")
    )
    pos = pos.merge(totals, on="sample_id", how="left")
    pos["p_site_rpm"] = pos["p_site_count"] / pos["assigned_p_site_total"] * 1_000_000
    return pos


def group_mean(pos):
    if pos.empty:
        return pos

    out = (
        pos.groupby(
            ["stress_axis", "condition", "chr", "align_strand", "position0", "position1"],
            dropna=False
        )
        .agg(
            mean_p_site_rpm=("p_site_rpm", "mean"),
            sd_p_site_rpm=("p_site_rpm", "std"),
            sum_p_site_count=("p_site_count", "sum"),
            n_samples=("sample_id", "nunique"),
        )
        .reset_index()
    )
    out["sd_p_site_rpm"] = out["sd_p_site_rpm"].fillna(0)
    return out


def main():
    ap = argparse.ArgumentParser(
        description="09D: assign chrM P site positions using 09C final NatMeta 3prime anchored accepted offsets."
    )
    ap.add_argument("--manifest", default="04_bam_manifest/02_chrM_bam_manifest_with_meta.tsv")
    ap.add_argument("--offsets", default="07_matrices/09c_final_natmeta_off3_accepted_offsets.tsv")
    ap.add_argument("--outdir", default="07_matrices")
    ap.add_argument("--qcdir", default="11_qc")
    ap.add_argument("--chr-len", type=int, default=CHR_LEN)
    args = ap.parse_args()

    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    Path(args.qcdir).mkdir(parents=True, exist_ok=True)

    manifest = load_manifest(args.manifest)
    offsets, offset_map, meta_map = load_offsets(args.offsets)

    print("[INFO] Ribo-seq BAM rows:", manifest.shape[0], flush=True)
    print("[INFO] 09C final accepted offset rows:", offsets.shape[0], flush=True)
    print("[INFO] offset keys:", len(offset_map), flush=True)

    Path(args.qcdir, "09d_final_natmeta_psite_offsets_used.tsv").write_text(
        offsets.to_csv(sep="\t", index=False)
    )

    all_pos = []
    all_class = []
    all_qc = []

    for i, row in manifest.iterrows():
        print(
            f"[INFO] {i+1}/{manifest.shape[0]} {row['run_accession']} "
            f"{row['batch']} {row['stress_axis']} {row['condition']}",
            flush=True
        )
        pos, cls, qc = process_one_bam(row, offset_map, meta_map, args.chr_len)

        if not pos.empty:
            all_pos.append(pos)
        if not cls.empty:
            all_class.append(cls)
        all_qc.append(qc)

    pos = pd.concat(all_pos, ignore_index=True) if all_pos else pd.DataFrame()
    cls = pd.concat(all_class, ignore_index=True) if all_class else pd.DataFrame()
    qc = pd.DataFrame(all_qc).fillna(0)

    pos = add_rpm(pos)
    gm = group_mean(pos)

    pos.to_csv(
        Path(args.outdir) / "09d_final_natmeta_psite_accepted_position.long.tsv.gz",
        sep="\t", index=False, compression="gzip"
    )
    cls.to_csv(
        Path(args.outdir) / "09d_final_natmeta_psite_accepted_by_readclass.long.tsv.gz",
        sep="\t", index=False, compression="gzip"
    )
    gm.to_csv(
        Path(args.outdir) / "09d_final_natmeta_psite_accepted_group_mean.tsv.gz",
        sep="\t", index=False, compression="gzip"
    )
    qc.to_csv(
        Path(args.qcdir) / "09d_final_natmeta_psite_assignment_qc.tsv",
        sep="\t", index=False
    )

    pd.DataFrame([{
        "script": "03_scripts/09d_assign_natmeta_psites.py",
        "manifest": args.manifest,
        "offsets": args.offsets,
        "rule": "3prime anchored P site assignment using 09C final accepted offsets",
        "query_length_role": "offset key and QC descriptor",
        "effective_footprint_length": "reference aligned span",
        "softclip_rule": "individual molecular 3prime soft clipping is recorded as QC, not used for read-level exclusion after 09C final class-level filtering",
        "chr_len": args.chr_len,
    }]).to_csv(
        Path(args.qcdir) / "09d_final_natmeta_psite_settings.tsv",
        sep="\t", index=False
    )

    print("[OK] wrote clean 09D outputs", flush=True)
    print("position long:", pos.shape, flush=True)
    print("by readclass:", cls.shape, flush=True)
    print("group mean:", gm.shape, flush=True)
    print("qc:", qc.shape, flush=True)

    if "assigned_p_site_reads" not in qc.columns:
        qc["assigned_p_site_reads"] = 0

    print("\n=== assigned reads by stress / condition ===", flush=True)
    print(qc.groupby(["stress_axis", "condition"])["assigned_p_site_reads"].sum().to_string(), flush=True)

    print("\n=== QC short ===", flush=True)
    keep = [
        "sample_id", "batch", "stress_axis", "condition",
        "primary_chrM_seen", "assigned_p_site_reads",
        "assigned_with_molecular_3p_softclip_qc",
        "skip_no_matching_offset", "skip_unusable_cigar"
    ]
    for c in keep:
        if c not in qc.columns:
            qc[c] = 0
    print(qc[keep].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()

