#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag) {
  idx <- match(flag, args)
  if (is.na(idx) || idx == length(args)) {
    stop(sprintf("Missing required argument: %s", flag), call. = FALSE)
  }
  args[idx + 1]
}

sample_table_path <- get_arg("--sample-table")
joint_counts_path <- get_arg("--joint-counts")
batch_id          <- get_arg("--batch")
contrast_id       <- get_arg("--contrast-id")
outdir            <- get_arg("--outdir")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

status_file <- file.path(outdir, "status.txt")
writeLines("RUNNING", status_file)

main <- function() {
  sample_tab <- read.delim(sample_table_path, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  joint_tab  <- read.delim(joint_counts_path, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

  required_sample_cols <- c("contrast_id", "sample_id", "condition")
  miss_cols <- setdiff(required_sample_cols, colnames(sample_tab))
  if (length(miss_cols) > 0) {
    stop(sprintf("sample_table missing columns: %s", paste(miss_cols, collapse = ", ")))
  }

  assay_col <- NA_character_
  if ("assay_dir" %in% colnames(sample_tab)) {
    assay_col <- "assay_dir"
  } else if ("assay" %in% colnames(sample_tab)) {
    assay_col <- "assay"
  } else {
    stop("sample_table needs assay_dir or assay")
  }

  sub <- sample_tab[sample_tab$contrast_id == contrast_id, , drop = FALSE]
  if (nrow(sub) == 0) {
    stop(sprintf("No rows found for contrast_id=%s", contrast_id))
  }

  if (anyDuplicated(sub$sample_id)) {
    dup_ids <- unique(sub$sample_id[duplicated(sub$sample_id)])
    stop(sprintf("Duplicated sample_id in contrast subset: %s", paste(dup_ids, collapse = ", ")))
  }

  count_cols <- colnames(joint_tab)
  if (!"gene_id" %in% count_cols) {
    stop("joint count file must contain gene_id column")
  }

  missing_samples <- setdiff(sub$sample_id, count_cols)
  if (length(missing_samples) > 0) {
    stop(sprintf("These sample_ids are missing from joint count header: %s", paste(missing_samples, collapse = ", ")))
  }

  map_assay <- function(x) {
    x <- tolower(trimws(x))
    x <- gsub("_", "-", x)
    out <- ifelse(x %in% c("rna", "rna-seq"), "RNA",
           ifelse(x %in% c("ribo", "ribo-seq"), "Ribo", NA))
    out
  }

  map_condition <- function(x) {
    x <- tolower(trimws(x))
    out <- ifelse(x %in% c("control", "ctrl"), "control",
           ifelse(x %in% c("stress", "treated"), "stress", NA))
    out
  }

  sub$assay2 <- map_assay(sub[[assay_col]])
  sub$condition2 <- map_condition(sub$condition)

  if (any(is.na(sub$assay2))) {
    bad <- unique(sub[[assay_col]][is.na(sub$assay2)])
    stop(sprintf("Unrecognized assay labels: %s", paste(bad, collapse = ", ")))
  }

  if (any(is.na(sub$condition2))) {
    bad <- unique(sub$condition[is.na(sub$condition2)])
    stop(sprintf("Unrecognized condition labels: %s", paste(bad, collapse = ", ")))
  }

  sub$assay2 <- factor(sub$assay2, levels = c("RNA", "Ribo"))
  sub$condition2 <- factor(sub$condition2, levels = c("control", "stress"))

  cell_tab <- table(sub$assay2, sub$condition2)
  if (!all(dim(cell_tab) == c(2, 2))) {
    stop("Contrast subset does not contain both assays and both conditions")
  }
  if (any(cell_tab == 0)) {
    stop("One or more assay-condition cells are empty")
  }

  sample_ids <- sub$sample_id
  counts <- joint_tab[, c("gene_id", sample_ids), drop = FALSE]

  if (anyDuplicated(counts$gene_id)) {
    dup_genes <- unique(counts$gene_id[duplicated(counts$gene_id)])
    stop(sprintf("Duplicated gene_id in joint counts, e.g. %s", paste(head(dup_genes, 5), collapse = ", ")))
  }

  rownames(counts) <- counts$gene_id
  count_mat <- as.matrix(counts[, -1, drop = FALSE])
  storage.mode(count_mat) <- "integer"

  keep <- rowSums(count_mat) > 0
  count_mat <- count_mat[keep, , drop = FALSE]

  if (nrow(count_mat) == 0) {
    stop("All genes are zero after filtering")
  }

  coldata <- sub
  rownames(coldata) <- coldata$sample_id
  coldata <- coldata[colnames(count_mat), , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(
    countData = count_mat,
    colData = coldata,
    design = ~ assay2 + condition2 + assay2:condition2
  )

  dds <- DESeq(dds, test = "Wald", sfType = "poscounts", quiet = TRUE)

  rn <- resultsNames(dds)

  interaction_name <- grep("^assay2.*condition2.*$", rn, value = TRUE)
  if (length(interaction_name) != 1) {
    stop(sprintf("Could not uniquely identify interaction term. resultsNames=%s", paste(rn, collapse = ", ")))
  }

  condition_name <- grep("^condition2.*stress.*control.*$", rn, value = TRUE)
  if (length(condition_name) != 1) {
    stop(sprintf("Could not uniquely identify condition term. resultsNames=%s", paste(rn, collapse = ", ")))
  }

  res_delta <- results(dds, name = interaction_name, independentFiltering = TRUE, alpha = 0.1)
  res_rna   <- results(dds, name = condition_name, independentFiltering = TRUE, alpha = 0.1)
  res_ribo  <- results(dds, contrast = list(c(condition_name, interaction_name)), independentFiltering = TRUE, alpha = 0.1)

  out <- data.frame(
    gene_id = rownames(dds),
    baseMean = res_delta$baseMean,
    log2FC_deltaTE = res_delta$log2FoldChange,
    lfcSE_deltaTE = res_delta$lfcSE,
    stat_deltaTE = res_delta$stat,
    pvalue_deltaTE = res_delta$pvalue,
    padj_deltaTE = res_delta$padj,
    log2FC_rna = res_rna$log2FoldChange,
    lfcSE_rna = res_rna$lfcSE,
    stat_rna = res_rna$stat,
    pvalue_rna = res_rna$pvalue,
    padj_rna = res_rna$padj,
    log2FC_ribo = res_ribo$log2FoldChange,
    lfcSE_ribo = res_ribo$lfcSE,
    stat_ribo = res_ribo$stat,
    pvalue_ribo = res_ribo$pvalue,
    padj_ribo = res_ribo$padj,
    stringsAsFactors = FALSE
  )

  model_info <- data.frame(
    batch = batch_id,
    contrast_id = contrast_id,
    coefficient_type = c("condition_main_effect", "interaction_deltaTE"),
    coefficient_name = c(condition_name, interaction_name),
    stringsAsFactors = FALSE
  )

  group_sizes <- as.data.frame(cell_tab)
  colnames(group_sizes) <- c("assay2", "condition2", "n")

  write.table(sub, file.path(outdir, "subset_sample_table.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(group_sizes, file.path(outdir, "group_sizes.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(model_info, file.path(outdir, "model_info.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(as.data.frame(rn), file.path(outdir, "results_names.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = "result_name")
  write.table(out, file.path(outdir, "deltaTE_results.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(dds, file.path(outdir, "dds_fit.rds"))

  cat(sprintf("batch=%s\n", batch_id))
  cat(sprintf("contrast_id=%s\n", contrast_id))
  cat(sprintf("n_samples=%d\n", ncol(dds)))
  cat(sprintf("n_genes=%d\n", nrow(dds)))
  cat(sprintf("interaction_name=%s\n", interaction_name))
  cat(sprintf("condition_name=%s\n", condition_name))
}

tryCatch(
  {
    main()
    writeLines("PASS", status_file)
  },
  error = function(e) {
    msg <- paste("FAIL", conditionMessage(e), sep = ": ")
    writeLines(msg, status_file)
    message(msg)
    quit(save = "no", status = 1)
  }
)
