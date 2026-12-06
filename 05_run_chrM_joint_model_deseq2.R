suppressPackageStartupMessages({
  library(DESeq2)
})

root <- normalizePath(".", mustWork = TRUE)

# ============================================================
# Input
# ============================================================
count_file <- file.path(root, "05_feature_counts/04c_mt_mRNA_mt_rRNA_joint_count_matrix.tsv")
feature_file <- file.path(root, "05_feature_counts/04c_mt_mRNA_mt_rRNA_counts_wide.tsv")
sample_file <- file.path(root, "05_feature_counts/04_sample_table.tsv")
run_qc_file <- file.path(root, "11_qc/04_chrM_mRNA_rRNA_count_run_qc.tsv")

# ============================================================
# Output
# ============================================================
outdir <- file.path(root, "07_matrices")
qcdir <- file.path(root, "11_qc")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(qcdir, showWarnings = FALSE, recursive = TRUE)

out_results <- file.path(outdir, "05_chrM_joint_model_results.long.tsv")
out_effect_matrix <- file.path(outdir, "05_chrM_joint_model_effect_matrix.tsv")
out_qc <- file.path(qcdir, "05_chrM_joint_model_qc.tsv")
out_sf <- file.path(qcdir, "05_chrM_joint_model_size_factors.tsv")

message("[INFO] count file: ", count_file)
message("[INFO] feature file: ", feature_file)
message("[INFO] sample file: ", sample_file)
message("[INFO] run QC file: ", run_qc_file)

# ============================================================
# Load input
# ============================================================
counts_df <- read.delim(count_file, check.names = FALSE, stringsAsFactors = FALSE)
feature_df <- read.delim(feature_file, check.names = FALSE, stringsAsFactors = FALSE)
sample_df <- read.delim(sample_file, check.names = FALSE, stringsAsFactors = FALSE)
run_qc <- read.delim(run_qc_file, check.names = FALSE, stringsAsFactors = FALSE)

required_sample_cols <- c(
  "sample_id", "run_accession", "batch", "study_accession",
  "stress_axis", "contrast", "assay", "condition"
)

missing_sample_cols <- setdiff(required_sample_cols, colnames(sample_df))
if (length(missing_sample_cols) > 0) {
  stop("Missing columns in sample table: ", paste(missing_sample_cols, collapse = ", "))
}

required_feature_cols <- c(
  "feature_id", "feature_name", "feature_group", "feature_class",
  "complex", "start", "end", "strand"
)

missing_feature_cols <- setdiff(required_feature_cols, colnames(feature_df))
if (length(missing_feature_cols) > 0) {
  stop("Missing columns in feature table: ", paste(missing_feature_cols, collapse = ", "))
}

required_qc_cols <- c("run_accession", "total_alignments_counted")
missing_qc_cols <- setdiff(required_qc_cols, colnames(run_qc))
if (length(missing_qc_cols) > 0) {
  stop("Missing columns in run QC table: ", paste(missing_qc_cols, collapse = ", "))
}

# ============================================================
# Feature metadata
# ============================================================
feature_meta <- unique(feature_df[, required_feature_cols])
feature_meta <- feature_meta[match(counts_df$feature_id, feature_meta$feature_id), ]

if (any(is.na(feature_meta$feature_id))) {
  stop("Feature metadata does not match count matrix feature_id.")
}

# ============================================================
# Count matrix and sample matching
# ============================================================
sample_ids <- sample_df$sample_id
count_sample_cols <- setdiff(colnames(counts_df), c("feature_id", "feature_name"))

missing_in_counts <- setdiff(sample_ids, count_sample_cols)
missing_in_samples <- setdiff(count_sample_cols, sample_ids)

if (length(missing_in_counts) > 0) {
  stop("Samples missing in count matrix: ", paste(missing_in_counts, collapse = ", "))
}
if (length(missing_in_samples) > 0) {
  stop("Count columns missing in sample table: ", paste(missing_in_samples, collapse = ", "))
}

count_mat_all <- as.matrix(counts_df[, sample_ids, drop = FALSE])
mode(count_mat_all) <- "numeric"
stopifnot(all(is.finite(count_mat_all)), all(count_mat_all == round(count_mat_all)))
rownames(count_mat_all) <- counts_df$feature_id

if (any(count_mat_all < 0)) {
  stop("Negative count detected.")
}
if (any(duplicated(rownames(count_mat_all)))) {
  stop("Duplicated feature_id detected.")
}

# Attach chrM primary alignment denominator
sample_df <- merge(
  sample_df,
  run_qc[, c("run_accession", "total_alignments_counted")],
  by = "run_accession",
  all.x = TRUE,
  sort = FALSE
)

sample_df <- sample_df[match(sample_ids, sample_df$sample_id), ]

if (any(is.na(sample_df$total_alignments_counted))) {
  stop("Missing total_alignments_counted for some samples.")
}

# Use the run-to-library assignment from the project manifest.
mapping <- read.delim(file.path(root, "05_feature_counts/05_run_to_library.tsv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(!anyDuplicated(sample_df$sample_id), !anyDuplicated(sample_df$run_accession),
          !anyDuplicated(run_qc$run_accession), !anyDuplicated(mapping$run_accession),
          setequal(mapping$run_accession, sample_df$run_accession),
          all(is.finite(sample_df$total_alignments_counted)), all(sample_df$total_alignments_counted > 0))
mapping <- mapping[match(sample_df$run_accession, mapping$run_accession), ]
stopifnot(identical(mapping$study_accession, sample_df$study_accession),
          identical(mapping$lib_type, sample_df$assay), identical(mapping$condition_type, sample_df$condition),
          all(sample_df$assay %in% c("RNA-seq","Ribo-seq")),
          all(sample_df$condition %in% c("control","stress")),
          all(!is.na(mapping$sample_accession)), all(grepl("^SRX[0-9]+$", mapping$exp_accession)))
run_meta <- sample_df
raw_mat <- count_mat_all[, run_meta$sample_id, drop = FALSE]
groups <- split(seq_len(nrow(run_meta)), factor(mapping$exp_accession, levels=unique(mapping$exp_accession)))
check_fields <- data.frame(run_meta[c("batch","study_accession","assay","condition","contrast")],
                           sample_accession=mapping$sample_accession)
stopifnot(all(vapply(groups, function(i) nrow(unique(check_fields[i,,drop=FALSE])) == 1L, logical(1))))
sample_df <- run_meta[vapply(groups, function(i) i[1L], integer(1)),,drop=FALSE]
sample_df$library_id <- names(groups)
sample_df$member_runs <- vapply(groups, function(i) paste(run_meta$run_accession[i], collapse=","), character(1))
sample_df$n_technical_runs <- lengths(groups)
# The representative SRR is a join key for legacy plots. library_id identifies the fitted SRX.
# member_runs lists all input SRRs, including those represented by that join key.
sample_df$total_alignments_counted <- vapply(groups, function(i) sum(run_meta$total_alignments_counted[i]), numeric(1))
count_mat_all <- vapply(groups, function(i) rowSums(raw_mat[,i,drop=FALSE]), numeric(nrow(raw_mat)))
colnames(count_mat_all) <- sample_df$sample_id
rownames(count_mat_all) <- rownames(raw_mat)
rownames(sample_df) <- NULL
stopifnot(identical(as.numeric(rowSums(count_mat_all)),as.numeric(rowSums(raw_mat))),
          sum(run_meta$total_alignments_counted)==sum(sample_df$total_alignments_counted),
          !anyDuplicated(sample_df$sample_id))
# BAM paths refer to runs. A pooled library has no single BAM.
if ("bam" %in% names(sample_df)) sample_df$bam[sample_df$n_technical_runs > 1L] <- NA_character_
lib_counts <- data.frame(feature_id=counts_df$feature_id, feature_name=counts_df$feature_name,
                         count_mat_all, check.names=FALSE)
write_model_tsv <- function(x, path) write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE)
write_model_tsv(lib_counts, file.path(root,"05_feature_counts/05_chrM_library_counts.tsv"))
write_model_tsv(data.frame(feature_meta,count_mat_all,check.names=FALSE),
                file.path(root,"05_feature_counts/05_chrM_library_counts_wide.tsv"))
write_model_tsv(sample_df, file.path(root,"05_feature_counts/05_chrM_library_samples.tsv"))

# ============================================================
# Batch-wise joint model
# ============================================================
batches <- unique(sample_df$batch)

all_results <- list()
all_qc <- list()
all_sf <- list()

for (batch_id in batches) {
  message("[INFO] running batch: ", batch_id)

  coldata <- sample_df[sample_df$batch == batch_id, , drop = FALSE]
  coldata <- coldata[order(coldata$assay, coldata$condition, coldata$sample_id), , drop = FALSE]

  batch_samples <- coldata$sample_id
  mat <- count_mat_all[, batch_samples, drop = FALSE]

  rownames(coldata) <- coldata$sample_id

  coldata$assay_model <- ifelse(coldata$assay == "Ribo-seq", "ribo", "rna")
  coldata$assay_model <- factor(coldata$assay_model, levels = c("rna", "ribo"))

  coldata$condition_model <- factor(coldata$condition, levels = c("control", "stress"))

  group_tab <- table(coldata$assay_model, coldata$condition_model)

  if (!all(c("rna", "ribo") %in% rownames(group_tab))) {
    stop("Missing RNA or Ribo group in ", batch_id)
  }
  if (!all(c("control", "stress") %in% colnames(group_tab))) {
    stop("Missing control or stress group in ", batch_id)
  }
  if (any(group_tab[c("rna", "ribo"), c("control", "stress")] < 2)) {
    stop("At least one assay-condition group has fewer than 2 samples in ", batch_id)
  }

  dds <- DESeqDataSetFromMatrix(
    countData = mat,
    colData = coldata,
    design = ~ assay_model + condition_model + assay_model:condition_model
  )

  # External size factors: chrM primary alignment denominator
  denom <- coldata$total_alignments_counted
  sf <- denom / exp(mean(log(denom)))
  sizeFactors(dds) <- sf

  dds <- DESeq(dds, fitType = "mean", quiet = TRUE)

  rn <- resultsNames(dds)

  cond_name <- "condition_model_stress_vs_control"
  if (!(cond_name %in% rn)) {
    stop("RNA condition coefficient not found in ", batch_id,
         ". Available: ", paste(rn, collapse = ", "))
  }

  inter_name <- grep("assay_model.*condition_model", rn, value = TRUE)
  if (length(inter_name) != 1) {
    stop("Interaction coefficient not uniquely found in ", batch_id,
         ". Available: ", paste(rn, collapse = ", "))
  }

  # RNA stress/control
  rna_res <- results(
    dds,
    name = cond_name,
    independentFiltering = FALSE,
    cooksCutoff = FALSE
  )

  # Delta = Ribo response - RNA response
  delta_res <- results(
    dds,
    name = inter_name,
    independentFiltering = FALSE,
    cooksCutoff = FALSE
  )

  # Ribo stress/control = RNA condition effect + interaction
  ribo_res <- results(
    dds,
    contrast = list(c(cond_name, inter_name)),
    independentFiltering = FALSE,
    cooksCutoff = FALSE
  )

  batch_meta <- unique(coldata[, c("batch", "study_accession", "stress_axis", "contrast")])
  if (nrow(batch_meta) != 1) {
    stop("Batch metadata is not unique for ", batch_id)
  }

  res_df <- data.frame(
    batch = batch_meta$batch,
    study_accession = batch_meta$study_accession,
    stress_axis = batch_meta$stress_axis,
    contrast = batch_meta$contrast,

    feature_id = rownames(count_mat_all),
    feature_name = feature_meta$feature_name,
    feature_group = feature_meta$feature_group,
    feature_class = feature_meta$feature_class,
    complex = feature_meta$complex,
    start = feature_meta$start,
    end = feature_meta$end,
    strand = feature_meta$strand,

    baseMean = delta_res$baseMean,

    RNA_log2FC = rna_res$log2FoldChange,
    RNA_SE = rna_res$lfcSE,
    RNA_Wald_P = rna_res$pvalue,
    RNA_FDR = rna_res$padj,

    Ribo_log2FC = ribo_res$log2FoldChange,
    Ribo_SE = ribo_res$lfcSE,
    Ribo_Wald_P = ribo_res$pvalue,
    Ribo_FDR = ribo_res$padj,

    delta_RPF_over_RNA = delta_res$log2FoldChange,
    delta_SE = delta_res$lfcSE,
    delta_Wald_P = delta_res$pvalue,
    delta_FDR = delta_res$padj,

    n_RNA_control = as.integer(group_tab["rna", "control"]),
    n_RNA_stress = as.integer(group_tab["rna", "stress"]),
    n_Ribo_control = as.integer(group_tab["ribo", "control"]),
    n_Ribo_stress = as.integer(group_tab["ribo", "stress"]),

    stringsAsFactors = FALSE
  )

  all_results[[batch_id]] <- res_df

  sf_df <- data.frame(
    batch = batch_id,
    sample_id = coldata$sample_id,
    library_id = coldata$library_id,
    member_runs = coldata$member_runs,
    n_technical_runs = coldata$n_technical_runs,
    assay = coldata$assay,
    condition = coldata$condition,
    total_chrM_primary_alignments = coldata$total_alignments_counted,
    external_size_factor_chrM = sf,
    stringsAsFactors = FALSE
  )
  all_sf[[batch_id]] <- sf_df

  qc_df <- data.frame(
    batch = batch_id,
    study_accession = batch_meta$study_accession,
    stress_axis = batch_meta$stress_axis,
    contrast = batch_meta$contrast,
    n_features = nrow(mat),
    n_samples = ncol(mat),
    n_runs = sum(coldata$n_technical_runs),
    n_RNA_control = as.integer(group_tab["rna", "control"]),
    n_RNA_stress = as.integer(group_tab["rna", "stress"]),
    n_Ribo_control = as.integer(group_tab["ribo", "control"]),
    n_Ribo_stress = as.integer(group_tab["ribo", "stress"]),
    normalization = "external_size_factor_from_total_chrM_primary_alignments",
    design = "~ assay_model + condition_model + assay_model:condition_model",
    RNA_coef = cond_name,
    interaction_coef = inter_name,
    min_size_factor = min(sf),
    max_size_factor = max(sf),
    results_names = paste(rn, collapse = ";"),
    stringsAsFactors = FALSE
  )
  all_qc[[batch_id]] <- qc_df
}

results_all <- do.call(rbind, all_results)
qc_all <- do.call(rbind, all_qc)
sf_all <- do.call(rbind, all_sf)

# ============================================================
# Save long result table
# ============================================================
write.table(
  results_all,
  out_results,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  qc_all,
  out_qc,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  sf_all,
  out_sf,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ============================================================
# Save wide effect matrix with P values and FDR included
# ============================================================
effect <- unique(results_all[, c(
  "feature_id", "feature_name", "feature_group", "feature_class",
  "complex", "start", "end", "strand"
)])

effect <- effect[match(counts_df$feature_id, effect$feature_id), ]

for (batch_id in batches) {
  tmp <- results_all[
    results_all$batch == batch_id,
    c(
      "feature_id",
      "RNA_log2FC", "RNA_SE", "RNA_Wald_P", "RNA_FDR",
      "Ribo_log2FC", "Ribo_SE", "Ribo_Wald_P", "Ribo_FDR",
      "delta_RPF_over_RNA", "delta_SE", "delta_Wald_P", "delta_FDR"
    )
  ]

  colnames(tmp) <- c(
    "feature_id",
    paste0(batch_id, "__RNA_log2FC"),
    paste0(batch_id, "__RNA_SE"),
    paste0(batch_id, "__RNA_Wald_P"),
    paste0(batch_id, "__RNA_FDR"),
    paste0(batch_id, "__Ribo_log2FC"),
    paste0(batch_id, "__Ribo_SE"),
    paste0(batch_id, "__Ribo_Wald_P"),
    paste0(batch_id, "__Ribo_FDR"),
    paste0(batch_id, "__delta_RPF_over_RNA"),
    paste0(batch_id, "__delta_SE"),
    paste0(batch_id, "__delta_Wald_P"),
    paste0(batch_id, "__delta_FDR")
  )

  effect <- merge(effect, tmp, by = "feature_id", all.x = TRUE, sort = FALSE)
  effect <- effect[match(counts_df$feature_id, effect$feature_id), ]
}

write.table(
  effect,
  out_effect_matrix,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("[OK] wrote ", out_results)
message("[OK] wrote ", out_effect_matrix)
message("[OK] wrote ", out_qc)
message("[OK] wrote ", out_sf)

message("")
message("=== Step 05 result summary ===")
print(table(results_all$batch, results_all$feature_group))

writeLines(capture.output(sessionInfo()),file.path(qcdir,"05_chrM_model_sessionInfo.txt"))
