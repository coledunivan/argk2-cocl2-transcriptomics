#!/usr/bin/env Rscript
# 01_DESeq2_model.R
# DESeq2 model on the 16 N2 and RB2060 libraries:
# ~ genotype * treatment + genotype:experiment + treatment:experiment
# Shrunk contrasts (apeglm, ashr) and per-gene effect classification.
# Input:  data/reference/RNAseq_to_TF_Targets.csv.gz, data/Sample_Metadata_Table.csv
# Output: outputs/DESeq2/
# Run:    Rscript scripts/01_DESeq2_model.R

library(DESeq2)
library(dplyr)

DESEQ_OUT <- "outputs/DESeq2"
if (!dir.exists(DESEQ_OUT)) dir.create(DESEQ_OUT, recursive = TRUE)

# Load data

cat("Loading data...\n")

resolve_tflink <- function() {
  for (p in c("data/reference/RNAseq_to_TF_Targets.csv",
              "data/reference/RNAseq_to_TF_Targets.csv.gz")) {
    if (file.exists(p)) return(p)
  }
  stop("Could not find data/reference/RNAseq_to_TF_Targets.csv[.gz]")
}

merged <- read.csv(resolve_tflink(),
                   stringsAsFactors = FALSE, check.names = FALSE)
colnames(merged) <- trimws(colnames(merged))
# Drop any nameless leading index column from Excel/pandas export
merged <- merged[, colnames(merged) != ""]

cat("  Merged file rows:", nrow(merged), "\n")
cat("  Merged file columns:", ncol(merged), "\n")

# Identify sample columns (A followed by digits)
sample_cols <- grep("^A[0-9]+$", colnames(merged), value = TRUE)
cat("  Sample columns found:", paste(sample_cols, collapse = ", "), "\n")

# Build the count matrix (deduplicated by Gene)

counts_dedup <- merged[!duplicated(merged$Gene), ]
count_mat_raw <- as.matrix(counts_dedup[, sample_cols])
rownames(count_mat_raw) <- counts_dedup$Gene
storage.mode(count_mat_raw) <- "double"

cat("  Unique genes in count matrix:", nrow(count_mat_raw), "\n")

name_map_df <- merged %>%
  filter(!is.na(Name.Target), Name.Target != "-", Name.Target != "") %>%
  distinct(Gene, Name.Target) %>%
  group_by(Gene) %>%
  dplyr::slice(1) %>%
  ungroup()
gene_symbols_lookup <- setNames(name_map_df$Name.Target, name_map_df$Gene)

gene_symbols <- rownames(count_mat_raw)

# Load metadata

meta <- read.csv("data/Sample_Metadata_Table.csv", stringsAsFactors = FALSE)
colnames(meta) <- trimws(colnames(meta))
meta$SampleLabel <- trimws(meta$SampleLabel)

# Prepare count matrix

meta_sub <- meta[meta$genotype %in% c("N2", "RB2060"), ]
meta_sub <- droplevels(meta_sub)
rownames(meta_sub) <- meta_sub$SampleLabel

# Verify count matrix columns match metadata
missing_in_counts <- setdiff(meta_sub$SampleLabel, colnames(count_mat_raw))
if (length(missing_in_counts) > 0) {
  cat("WARNING: These samples are in metadata but missing from count matrix:\n")
  cat(paste(missing_in_counts, collapse = ", "), "\n")
  cat("\nDiagnostic - sample columns actually present in counts:\n")
  cat(paste(colnames(count_mat_raw), collapse = ", "), "\n")
  meta_sub <- meta_sub[!meta_sub$SampleLabel %in% missing_in_counts, ]
}

count_mat <- count_mat_raw[, meta_sub$SampleLabel]
count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

# Set factor levels (N2 and untreated as reference)
meta_sub$genotype   <- factor(meta_sub$genotype,  levels = c("N2", "RB2060"))
meta_sub$treatment  <- factor(meta_sub$treatment, levels = c("untreated", "treated"))
meta_sub$experiment <- factor(meta_sub$experiment)

gene_symbols <- rownames(count_mat)

cat("\nDesign:\n")
print(with(meta_sub, table(genotype, treatment, experiment)))
cat("Total samples:", nrow(meta_sub), "\n")

# DESeq2

cat("\n--- Trying full model: ~ genotype * treatment + genotype:experiment + treatment:experiment ---\n")

model_used <- "full"
tryCatch({
  dds <- DESeqDataSetFromMatrix(
    countData = count_mat,
    colData   = meta_sub,
    design    = ~ genotype * treatment + genotype:experiment + treatment:experiment
  )
  dds <- DESeq(dds)
  cat("Full model converged.\n")
}, error = function(e) {
  cat("Full model failed:", conditionMessage(e), "\n")
  cat("--- Falling back: ~ experiment + genotype * treatment ---\n")
  model_used <<- "additive_batch"
  dds <<- DESeqDataSetFromMatrix(
    countData = count_mat,
    colData   = meta_sub,
    design    = ~ experiment + genotype * treatment
  )
  dds <<- DESeq(dds)
  cat("Additive batch model converged.\n")
})

cat("Model used:", model_used, "\n")
cat("Result names:", paste(resultsNames(dds), collapse = ", "), "\n\n")

# Extract contrasts with apeglm / ashr shrinkage

cat("Extracting contrasts with LFC shrinkage...\n")

have_apeglm <- requireNamespace("apeglm", quietly = TRUE)
have_ashr   <- requireNamespace("ashr",   quietly = TRUE)
if (!have_apeglm || !have_ashr) {
  stop("Required shrinkage packages missing: ",
       if (!have_apeglm) "apeglm " else "",
       if (!have_ashr)   "ashr"    else "",
       "\n  Falling back to unshrunk LFCs INFLATES effect_class=='GxE' counts ",
       "(e.g. 126 instead of the published 90) and silently breaks every ",
       "downstream figure that reads DESeq2_effect_classification.csv.\n",
       "  Install both before running this script:\n",
       "    BiocManager::install(c('apeglm','ashr'))")
}

shrink_or_unshrunk <- function(dds, coef_name = NULL, contrast_list = NULL,
                               type = "apeglm", alpha = 0.05) {
  pkg_ok <- (type == "apeglm" && have_apeglm) ||
    (type == "ashr"   && have_ashr)
  if (pkg_ok) {
    res <- tryCatch({
      if (!is.null(coef_name)) {
        lfcShrink(dds, coef = coef_name, type = type)
      } else {
        lfcShrink(dds, contrast = contrast_list, type = type)
      }
    }, error = function(e) {
      cat("  shrink failed (", type, "):", conditionMessage(e),
          "- using unshrunk\n")
      NULL
    })
    if (!is.null(res)) return(as.data.frame(res))
  }
  # Fallback to unshrunk
  if (!is.null(coef_name)) {
    return(as.data.frame(results(dds, name = coef_name, alpha = alpha)))
  } else {
    return(as.data.frame(results(dds, contrast = contrast_list, alpha = alpha)))
  }
}

res_treat_N2 <- shrink_or_unshrunk(dds,
                                   coef_name = "treatment_treated_vs_untreated",
                                   type = "apeglm")
res_treat_N2$gene_symbol <- gene_symbols

res_treat_RB <- shrink_or_unshrunk(
  dds,
  contrast_list = list(c("treatment_treated_vs_untreated",
                         "genotypeRB2060.treatmenttreated")),
  type = "ashr")
res_treat_RB$gene_symbol <- gene_symbols

# Genotype effect in untreated (reference treatment) - apeglm
res_geno_unt <- shrink_or_unshrunk(dds,
                                   coef_name = "genotype_RB2060_vs_N2",
                                   type = "apeglm")
res_geno_unt$gene_symbol <- gene_symbols

res_geno_trt <- shrink_or_unshrunk(
  dds,
  contrast_list = list(c("genotype_RB2060_vs_N2",
                         "genotypeRB2060.treatmenttreated")),
  type = "ashr")
res_geno_trt$gene_symbol <- gene_symbols

# G x E interaction term directly - apeglm
int_name <- grep("RB2060.*treated", resultsNames(dds), value = TRUE)[1]
res_interaction <- shrink_or_unshrunk(dds, coef_name = int_name, type = "apeglm")
res_interaction$gene_symbol <- gene_symbols

cat("\nLFC magnitude diagnostics (post-shrinkage):\n")
for (nm in c("res_treat_N2","res_treat_RB","res_geno_unt","res_geno_trt","res_interaction")) {
  obj <- get(nm)
  vals <- abs(obj$log2FoldChange)
  vals <- vals[!is.na(vals)]
  cat(sprintf("  %-18s  median=%.2f  90%%=%.2f  max=%.2f\n",
              nm, median(vals), quantile(vals, 0.9), max(vals)))
}

# Save contrast results

write.csv(res_treat_N2, file.path(DESEQ_OUT, "DESeq2_treatment_in_N2.csv"),     row.names = TRUE)
write.csv(res_treat_RB, file.path(DESEQ_OUT, "DESeq2_treatment_in_RB2060.csv"), row.names = TRUE)
write.csv(res_geno_unt, file.path(DESEQ_OUT, "DESeq2_genotype_untreated.csv"),  row.names = TRUE)
write.csv(res_geno_trt, file.path(DESEQ_OUT, "DESeq2_genotype_treated.csv"),    row.names = TRUE)
write.csv(res_interaction, file.path(DESEQ_OUT, "DESeq2_GxE_interaction.csv"),     row.names = TRUE)

# Effect classification

cat("Classifying genes...\n")

LFC_THRESH <- 1.0
PADJ_THRESH <- 0.05

classify <- data.frame(
  gene_symbol   = gene_symbols,
  lfc_treat_N2  = res_treat_N2$log2FoldChange,
  padj_treat_N2 = res_treat_N2$padj,
  lfc_treat_RB  = res_treat_RB$log2FoldChange,
  padj_treat_RB = res_treat_RB$padj,
  lfc_geno_unt  = res_geno_unt$log2FoldChange,
  padj_geno_unt = res_geno_unt$padj,
  lfc_geno_trt  = res_geno_trt$log2FoldChange,
  padj_geno_trt = res_geno_trt$padj,
  lfc_gxe       = res_interaction$log2FoldChange,
  padj_gxe      = res_interaction$padj,
  stringsAsFactors = FALSE
)

# Significance flags
sig_tn2 <- !is.na(classify$padj_treat_N2) & classify$padj_treat_N2 < PADJ_THRESH &
  abs(classify$lfc_treat_N2) > LFC_THRESH
sig_trb <- !is.na(classify$padj_treat_RB) & classify$padj_treat_RB < PADJ_THRESH &
  abs(classify$lfc_treat_RB) > LFC_THRESH
sig_gut <- !is.na(classify$padj_geno_unt) & classify$padj_geno_unt < PADJ_THRESH &
  abs(classify$lfc_geno_unt) > LFC_THRESH
sig_gtr <- !is.na(classify$padj_geno_trt) & classify$padj_geno_trt < PADJ_THRESH &
  abs(classify$lfc_geno_trt) > LFC_THRESH
sig_gxe <- !is.na(classify$padj_gxe) & classify$padj_gxe < PADJ_THRESH

sig_treat <- sig_tn2 | sig_trb
sig_geno  <- sig_gut | sig_gtr

# Assign effect class
classify$effect_class <- "NS"
classify$effect_class[sig_treat & !sig_geno]            <- "Treatment"
classify$effect_class[!sig_treat & sig_geno]            <- "Genotype"
classify$effect_class[sig_treat & sig_geno & sig_gxe]   <- "GxE"
classify$effect_class[sig_treat & sig_geno & !sig_gxe]  <- "Additive"

write.csv(classify, file.path(DESEQ_OUT, "DESeq2_effect_classification.csv"), row.names = FALSE)

cat("\nEffect classification (|log2FC| >", LFC_THRESH, ", padj <", PADJ_THRESH, "):\n")
print(table(classify$effect_class))

# Summary

cat("\n========== SUMMARY ==========\n")
cat("Model:", model_used, "\n")
cat("Thresholds: |log2FC| >", LFC_THRESH, ", padj <", PADJ_THRESH, "\n\n")

cat("DE genes per contrast:\n")
cat("  Treatment in N2:     ", sum(sig_tn2), "\n")
cat("  Treatment in RB2060: ", sum(sig_trb), "\n")
cat("  Genotype untreated:  ", sum(sig_gut), "\n")
cat("  Genotype treated:    ", sum(sig_gtr), "\n")
cat("  GxE interaction:     ", sum(sig_gxe), "\n\n")

cat("Effect classification:\n")
print(table(classify$effect_class))

cat("\n========== OUTPUT FILES ==========\n")
cat("  DESeq2_treatment_in_N2.csv\n")
cat("  DESeq2_treatment_in_RB2060.csv\n")
cat("  DESeq2_genotype_untreated.csv\n")
cat("  DESeq2_genotype_treated.csv\n")
cat("  DESeq2_GxE_interaction.csv\n")
cat("  DESeq2_effect_classification.csv  <- main file for figure rebuild\n")
# Save full dds object for 02_contrast_tables.R
save(dds, file = file.path(DESEQ_OUT, "DESeq2_dds_interaction_model.RData"))
cat("Wrote:", file.path(DESEQ_OUT, "DESeq2_dds_interaction_model.RData"), "
")
