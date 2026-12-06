#!/usr/bin/env python3

import argparse
from pathlib import Path
import pandas as pd


READ_CLASS_LABEL = {
    "exactM_only": "Exact match only",
    "clipped_singleM_no_indel": "Soft clipped single match block",
    "singleM_no_indel": "Single match block, no indel",
    "other_or_indel_complex": "Complex or indel containing alignment",
}

CIGAR_FROM_READ_CLASS = {v: k for k, v in READ_CLASS_LABEL.items()}

READ_CLASS_FROM_AUDIT = {
    "exactM_only": "Exact match only",
    "clipped_singleM_no_indel": "Soft clipped single match block",
    "singleM_no_indel": "Single match block, no indel",
    "other_or_unusable": "Complex or indel containing alignment",
    "other_or_indel_complex": "Complex or indel containing alignment",
}


def require_cols(df, cols, label):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"{label} missing columns: {missing}\nExisting columns: {list(df.columns)}")


def evidence_class(decision):
    mapping = {
        "primary_off3_evidence": "Primary evidence",
        "secondary_off3_evidence": "Secondary evidence",
        "ambiguous_off3_evidence": "Ambiguous evidence",
        "ambiguous_high_3p_softclip": "Ambiguous high 3′ soft clipping",
        "reject_low_stop_spanning_signal": "Excluded by low stop spanning support",
        "reject_no_stable_mode": "Excluded by unstable mode",
        "reject_single_sample": "Excluded by single sample support",
        "reject_high_3p_softclip": "Excluded by high 3′ soft clipping",
    }
    return mapping.get(decision, decision)


def read_class_role(cigar_class):
    if cigar_class == "exactM_only":
        return "Clean calibration class"
    if cigar_class == "clipped_singleM_no_indel":
        return "3′ anchored clipped class"
    if cigar_class == "singleM_no_indel":
        return "Inclusive QC class"
    return "Excluded complex class"


def good_off3_evidence(row):
    return row["decision"] in {"primary_off3_evidence", "secondary_off3_evidence"}


def stable_core(row):
    return (
        row["total_stop_spanning_reads"] >= 20
        and row["median_mode_fraction"] >= 0.25
        and row["sample_consistency"] >= 0.30
        and row["control_stress_consistency"] >= 0.30
        and row["n_conditions"] >= 2
    )


def initial_use(row):
    """
    Core 09C rule derived from 09C v2.
    This gives the strict/core accepted set before nutrient expansion.
    """
    cigar = row["cigar_class"]
    decision = row["decision"]
    soft = row["median_3p_soft_fraction"]

    if cigar == "singleM_no_indel":
        return "QC only: inclusive read class"

    if cigar == "other_or_indel_complex":
        return "Excluded: complex alignment"

    if decision == "reject_low_stop_spanning_signal":
        return "Excluded: low stop spanning support"

    if decision == "reject_no_stable_mode":
        return "Excluded: unstable off3 mode"

    if decision == "reject_single_sample":
        return "Excluded: single sample support"

    if decision in {"reject_high_3p_softclip", "ambiguous_high_3p_softclip"}:
        return "Excluded: high 3′ soft clipping"

    if not good_off3_evidence(row):
        return "Excluded: insufficient evidence class"

    if soft < 0.20 and stable_core(row):
        if cigar in {"exactM_only", "clipped_singleM_no_indel"}:
            return "Main positional assignment"

    if soft < 0.20 and not stable_core(row):
        return "Sensitivity: condition limited or low consistency"

    if 0.20 <= soft < 0.50:
        return "Sensitivity: moderate 3′ soft clipping"

    if soft >= 0.50:
        return "Excluded: high 3′ soft clipping"

    return "Excluded: review required"


def use_rank(use):
    if use == "Main positional assignment":
        return 1
    if use == "Sensitivity: moderate 3′ soft clipping":
        return 2
    if use == "Sensitivity: condition limited or low consistency":
        return 3
    if str(use).startswith("QC only"):
        return 8
    if str(use).startswith("Excluded"):
        return 9
    return 9


def final_calibration_status(row):
    if row["Use in positional analysis"] != "Main positional assignment":
        return "Not a calibration source"

    if (
        row["cigar_class"] == "exactM_only"
        and row["stress_axis"] in {"ER stress", "Inflammation"}
    ):
        return "Calibration source"

    return "Main assignment, not calibration"


def make_comment(row):
    if row["Final acceptance tier"] == "Core accepted":
        if row["cigar_class"] == "exactM_only":
            return "Core accepted exact match 3′ anchored off3 class."
        if row["cigar_class"] == "clipped_singleM_no_indel":
            return "Core accepted clipped class based on aligned span and 3′ anchored off3 evidence."

    if row["Final acceptance tier"] == "Expanded accepted":
        return (
            "Expanded accepted nutrient class based on primary/secondary off3 evidence, "
            "observed reads in both control and stress libraries, and median modal support ≥ 0.25."
        )

    if row["cigar_class"] == "singleM_no_indel":
        return "Inclusive class retained for QC only to avoid double counting exact and clipped subsets."

    return str(row["Use in positional analysis"])


def row_key(row):
    return (
        str(row["stress_axis"]),
        str(row["batch"]),
        int(row["query_length"]),
        int(row["ref_span"]),
        str(row["Read class"]),
    )


def make_nutrient_expanded_keys(audit):
    """
    Final nutrient expansion rule.
    A nutrient clipped class is expanded accepted when:
    1) primary or secondary off3 evidence
    2) observed in both control and stress libraries
    3) median mode fraction >= 0.25
    4) has a valid off3 mode
    """
    x = audit.copy()
    x["Read class"] = x["cigar_class"].map(READ_CLASS_FROM_AUDIT)

    keep = (
        x["decision"].isin(["primary_off3_evidence", "secondary_off3_evidence"])
        & x["off3_mode"].notna()
        & (x["control_reads"] > 0)
        & (x["stress_reads"] > 0)
        & (x["median_mode_fraction"] >= 0.25)
        & x["Read class"].notna()
    )

    y = x[keep].copy()

    keys = set(
        zip(
            ["Nutrient deprivation"] * len(y),
            ["batch_15"] * len(y),
            y["query_length"].astype(int),
            y["ref_span"].astype(int),
            y["Read class"].astype(str),
        )
    )

    return keys, y


def main():
    ap = argparse.ArgumentParser(
        description="09C final: classify NatMeta 3′ anchored off3 offsets into final accepted classes."
    )
    ap.add_argument("--summary", default="07_matrices/09b_natmeta_off3_stress_summary.tsv")
    ap.add_argument("--mode", default="07_matrices/09b_natmeta_off3_mode_by_sample_refspan.tsv")
    ap.add_argument("--nutrient-audit", default="07_matrices/temp/09c_final_audit/01_nutrient_observed_vs_09c_evidence.tsv")
    ap.add_argument("--outdir", default="07_matrices")
    ap.add_argument("--qcdir", default="11_qc")
    args = ap.parse_args()

    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    Path(args.qcdir).mkdir(parents=True, exist_ok=True)

    print("[INFO] reading summary:", args.summary, flush=True)
    summary = pd.read_csv(args.summary, sep="\t")

    print("[INFO] reading mode:", args.mode, flush=True)
    mode = pd.read_csv(args.mode, sep="\t")

    print("[INFO] reading nutrient audit:", args.nutrient_audit, flush=True)
    audit = pd.read_csv(args.nutrient_audit, sep="\t")

    required_summary = [
        "stress_axis", "batch", "query_length", "ref_span", "cigar_class",
        "molecular_end_basis", "anchor_type", "off3_mode", "off3_mode_mod3",
        "total_stop_spanning_reads", "total_mode_count",
        "median_mode_fraction", "mean_mode_fraction",
        "n_samples", "n_conditions", "n_control_samples", "n_stress_samples",
        "sample_consistency", "control_stress_consistency",
        "median_3p_soft_fraction", "softclip_class",
        "off3_evidence_score", "decision"
    ]

    required_mode = [
        "sample_id", "run_accession", "batch", "stress_axis", "condition",
        "query_length", "ref_span", "cigar_class", "molecular_end_basis",
        "anchor_type", "off3_mode", "off3_mode_mod3",
        "n_stop_spanning_reads", "off3_mode_count", "mode_fraction",
        "molecular_3p_soft_fraction"
    ]

    required_audit = [
        "query_length", "ref_span", "cigar_class", "observed_reads",
        "control_reads", "stress_reads", "off3_mode", "median_mode_fraction",
        "decision"
    ]

    require_cols(summary, required_summary, "09B summary")
    require_cols(mode, required_mode, "09B mode")
    require_cols(audit, required_audit, "nutrient audit")

    expanded_keys, expanded_source = make_nutrient_expanded_keys(audit)

    x = summary.copy()

    x["Read class"] = x["cigar_class"].map(READ_CLASS_LABEL)
    x["Read class role"] = x["cigar_class"].map(read_class_role)
    x["Evidence class"] = x["decision"].map(evidence_class)
    x["Initial use"] = x.apply(initial_use, axis=1)
    x["Initial use rank"] = x["Initial use"].map(use_rank)

    x = x.sort_values(
        [
            "stress_axis", "batch", "ref_span", "query_length", "cigar_class",
            "Initial use rank", "off3_evidence_score",
            "total_stop_spanning_reads", "total_mode_count"
        ],
        ascending=[True, True, True, True, True, True, False, False, False],
    ).reset_index(drop=True)

    key_cols = ["stress_axis", "batch", "query_length", "ref_span", "cigar_class"]
    x["Rank within read class"] = x.groupby(key_cols, dropna=False).cumcount() + 1

    top = x[x["Rank within read class"].eq(1)].copy()

    top["Expanded by nutrient audit"] = top.apply(lambda r: row_key(r) in expanded_keys, axis=1)

    core_mask = top["Initial use"].eq("Main positional assignment")
    expanded_mask = top["Expanded by nutrient audit"] & ~core_mask

    top["Final accepted"] = core_mask | expanded_mask
    top["Final acceptance tier"] = "Not accepted"
    top.loc[core_mask, "Final acceptance tier"] = "Core accepted"
    top.loc[expanded_mask, "Final acceptance tier"] = "Expanded accepted"

    top["Use in positional analysis"] = top["Initial use"]
    top.loc[top["Final accepted"], "Use in positional analysis"] = "Main positional assignment"

    top["Calibration status"] = top.apply(final_calibration_status, axis=1)
    top["Comment"] = top.apply(make_comment, axis=1)

    accepted = top[top["Final accepted"]].copy()
    core = top[top["Final acceptance tier"].eq("Core accepted")].copy()
    expanded = top[top["Final acceptance tier"].eq("Expanded accepted")].copy()
    excluded_or_qc = top[~top["Final accepted"]].copy()

    sort_cols = ["stress_axis", "batch", "ref_span", "query_length", "Read class"]
    accepted = accepted.sort_values(sort_cols).reset_index(drop=True)
    core = core.sort_values(sort_cols).reset_index(drop=True)
    expanded = expanded.sort_values(sort_cols).reset_index(drop=True)
    excluded_or_qc = excluded_or_qc.sort_values(sort_cols).reset_index(drop=True)
    top = top.sort_values(sort_cols).reset_index(drop=True)

    merge_cols = [
        "stress_axis", "batch", "query_length", "ref_span",
        "cigar_class", "molecular_end_basis", "anchor_type", "off3_mode"
    ]

    accepted_keys = accepted[
        merge_cols + ["Use in positional analysis", "Calibration status", "Final acceptance tier"]
    ].drop_duplicates()

    mode_selected = mode.merge(accepted_keys, on=merge_cols, how="inner")

    output_cols = [
        "stress_axis", "batch",
        "query_length", "ref_span",
        "Read class", "Read class role",
        "cigar_class",
        "molecular_end_basis", "anchor_type",
        "off3_mode", "off3_mode_mod3",
        "total_stop_spanning_reads", "total_mode_count",
        "median_mode_fraction", "mean_mode_fraction",
        "n_samples", "n_conditions", "n_control_samples", "n_stress_samples",
        "sample_consistency", "control_stress_consistency",
        "median_3p_soft_fraction", "softclip_class",
        "off3_evidence_score",
        "decision", "Evidence class",
        "Initial use",
        "Use in positional analysis",
        "Calibration status",
        "Final accepted", "Final acceptance tier",
        "Expanded by nutrient audit",
        "Rank within read class",
        "Comment",
    ]

    all_out = Path(args.outdir) / "09c_final_natmeta_off3_all_evidence_labeled.tsv"
    accepted_out = Path(args.outdir) / "09c_final_natmeta_off3_accepted_offsets.tsv"
    core_out = Path(args.outdir) / "09c_final_natmeta_off3_core_offsets.tsv"
    expanded_out = Path(args.outdir) / "09c_final_natmeta_off3_expanded_offsets.tsv"
    excluded_out = Path(args.outdir) / "09c_final_natmeta_off3_excluded_or_qc_offsets.tsv"
    mode_out = Path(args.outdir) / "09c_final_natmeta_off3_accepted_sample_modes.tsv"
    expanded_source_out = Path(args.outdir) / "09c_final_natmeta_off3_nutrient_expansion_source.tsv"

    top[output_cols].to_csv(all_out, sep="\t", index=False)
    accepted[output_cols].to_csv(accepted_out, sep="\t", index=False)
    core[output_cols].to_csv(core_out, sep="\t", index=False)
    expanded[output_cols].to_csv(expanded_out, sep="\t", index=False)
    excluded_or_qc[output_cols].to_csv(excluded_out, sep="\t", index=False)
    mode_selected.to_csv(mode_out, sep="\t", index=False)
    expanded_source.to_csv(expanded_source_out, sep="\t", index=False)

    counts = (
        top.groupby(
            ["stress_axis", "batch", "Read class", "Use in positional analysis",
             "Final acceptance tier", "Calibration status"],
            dropna=False
        )
        .size()
        .reset_index(name="n_rows")
        .sort_values(["stress_axis", "Read class", "Final acceptance tier"])
    )

    counts_out = Path(args.qcdir) / "09c_final_natmeta_off3_use_counts.tsv"
    settings_out = Path(args.qcdir) / "09c_final_natmeta_off3_settings.tsv"

    counts.to_csv(counts_out, sep="\t", index=False)

    pd.DataFrame([{
        "script": "03_scripts/09c_final_make_natmeta_off3_tables.py",
        "input_summary": args.summary,
        "input_mode": args.mode,
        "input_nutrient_audit": args.nutrient_audit,
        "core_rule": "Core accepted classes use the 09C v2 strict rule: primary/secondary off3 evidence, stable sample/condition support, median_mode_fraction >= 0.25, total_stop_spanning_reads >= 20, n_conditions >= 2, and median_3p_soft_fraction < 0.20.",
        "expanded_rule": "Additional nutrient classes are accepted when they show primary/secondary off3 evidence, have observed reads in both control and stress libraries, have valid off3_mode, and median_mode_fraction >= 0.25.",
        "query_length_rule": "query_length is retained as an offset key and QC descriptor, not as an exclusion criterion by itself.",
        "effective_length_rule": "reference aligned span is used as the effective footprint length.",
        "softclip_rule": "soft clipped classes are judged by aligned span, off3 evidence, modal support, and observed condition support; individual query length alone is not used for exclusion.",
        "accepted_output": str(accepted_out),
        "core_output": str(core_out),
        "expanded_output": str(expanded_out),
        "sample_mode_output": str(mode_out),
    }]).to_csv(settings_out, sep="\t", index=False)

    print("[OK] wrote", all_out)
    print("[OK] wrote", accepted_out)
    print("[OK] wrote", core_out)
    print("[OK] wrote", expanded_out)
    print("[OK] wrote", excluded_out)
    print("[OK] wrote", mode_out)
    print("[OK] wrote", expanded_source_out)
    print("[OK] wrote", counts_out)
    print("[OK] wrote", settings_out)

    print("\n=== row counts ===")
    print("all_top:", top.shape)
    print("accepted:", accepted.shape)
    print("core:", core.shape)
    print("expanded:", expanded.shape)
    print("excluded_or_qc:", excluded_or_qc.shape)
    print("accepted_sample_modes:", mode_selected.shape)

    print("\n=== final accepted counts ===")
    print(
        accepted.groupby(["stress_axis", "Read class", "Final acceptance tier", "Calibration status"])
        .size()
        .to_string()
    )

    print("\n=== nutrient accepted offsets ===")
    show = [
        "stress_axis", "batch", "query_length", "ref_span", "Read class",
        "off3_mode", "median_mode_fraction", "sample_consistency",
        "control_stress_consistency", "median_3p_soft_fraction",
        "decision", "Initial use", "Final acceptance tier",
        "Use in positional analysis", "Calibration status"
    ]
    print(
        accepted[accepted["stress_axis"].eq("Nutrient deprivation")][show]
        .sort_values(["ref_span", "query_length"])
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()

