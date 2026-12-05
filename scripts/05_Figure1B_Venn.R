#!/usr/bin/env Rscript
# 05_Figure1B_Venn.R
# Figure 1B: overlap of treatment DEGs in N2, argk-2 and argk-4.
# 24-library full-factorial model on the 13,536-gene matrix.
# N2: treatment coefficient (apeglm). Mutants: treatment + genotype:treatment (ashr).
# DEG: padj < 0.05 and |shrunk log2FC| > 1. Overlaps counted from the DEG table.
# Input:  data/reference/RNAseq_to_TF_Targets.csv.gz, data/Sample_Metadata_Table.csv
# Output: outputs/figures/Figure1/Venn/
# Run:    Rscript scripts/05_Figure1B_Venn.R

suppressPackageStartupMessages({ library(DESeq2); library(dplyr); library(readr); library(ggplot2) })

OUT <- "outputs/figures/Figure1/Venn"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PADJ_CUTOFF <- 0.05; LFC_CUTOFF <- 1

# counts (13,536 genes) and metadata (24 libraries)
tf_file <- if (file.exists("data/reference/RNAseq_to_TF_Targets.csv")) "data/reference/RNAseq_to_TF_Targets.csv" else
  "data/reference/RNAseq_to_TF_Targets.csv.gz"
merged <- read.csv(tf_file, stringsAsFactors = FALSE, check.names = FALSE)
colnames(merged) <- trimws(colnames(merged)); merged <- merged[, colnames(merged) != "", drop = FALSE]
merged <- merged[!duplicated(merged$Gene), , drop = FALSE]
meta <- read.csv("data/Sample_Metadata_Table.csv", stringsAsFactors = FALSE)
meta$SampleLabel <- trimws(meta$SampleLabel)
meta <- meta[meta$genotype %in% c("N2", "RB2060", "RB2598"), , drop = FALSE]; rownames(meta) <- meta$SampleLabel
cts <- round(as.matrix(merged[, meta$SampleLabel])); storage.mode(cts) <- "integer"; rownames(cts) <- merged$Gene
meta$genotype  <- factor(meta$genotype,  levels = c("N2", "RB2060", "RB2598"))
meta$treatment <- factor(meta$treatment, levels = c("untreated", "treated"))
meta$experiment <- factor(meta$experiment)
cat("genes", nrow(cts), "libraries", ncol(cts), "\n")

dds <- DESeq(DESeqDataSetFromMatrix(cts, meta, ~ genotype + treatment + experiment + genotype:treatment +
                                      genotype:experiment + treatment:experiment), quiet = TRUE)

ann_file <- "outputs/DESeq2/contrasts/N2treated_vs_N2untreated_ALL.csv"
ann <- if (file.exists(ann_file)) read.csv(ann_file)[, c("gene_symbol", "public_name", "wbgene", "short_description")] else
  data.frame(gene_symbol = rownames(cts), public_name = rownames(cts), wbgene = NA, short_description = NA)

one <- function(coef = NULL, contrast = NULL, name, genotype, label) {
  raw <- if (!is.null(coef)) results(dds, name = coef, alpha = PADJ_CUTOFF) else results(dds, contrast = contrast, alpha = PADJ_CUTOFF)
  shr <- if (!is.null(coef)) lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE) else
    lfcShrink(dds, contrast = contrast, type = "ashr", quiet = TRUE)
  d <- data.frame(gene_symbol = rownames(raw), baseMean = raw$baseMean, log2FoldChange = shr$log2FoldChange, lfcSE_shrunk = shr$lfcSE,
                  log2FoldChange_unshrunk = raw$log2FoldChange, lfcSE_unshrunk = raw$lfcSE, stat = raw$stat, pvalue = raw$pvalue, padj = raw$padj)
  d <- ann |> inner_join(d, by = "gene_symbol") |> arrange(padj)
  write.csv(d, file.path(OUT, sprintf("%s_24lib_ALL.csv", name)), row.names = FALSE)
  deg <- d |> filter(!is.na(padj), padj < PADJ_CUTOFF, abs(log2FoldChange) > LFC_CUTOFF)
  cat(name, nrow(deg), "DEGs\n")
  cbind(contrast = label, genotype = genotype, deg)
}
degs <- rbind(
  one(coef = "treatment_treated_vs_untreated", name = "N2treated_vs_N2untreated", genotype = "N2", label = "N2 treated vs N2untreated"),
  one(contrast = list(c("treatment_treated_vs_untreated", "genotypeRB2060.treatmenttreated")), name = "RB2060treated_vs_RB2060untreated",
      genotype = "RB2060 (argk-2)", label = "RB2060 treated vs RB2060untreated"),
  one(contrast = list(c("treatment_treated_vs_untreated", "genotypeRB2598.treatmenttreated")), name = "RB2598treated_vs_RB2598untreated",
      genotype = "RB2598 (argk-4)", label = "RB2598 treated vs RB2598untreated"))
write.csv(degs, file.path(OUT, "Venn_treatment_DEGs_24lib.csv"), row.names = FALSE)

# the seven regions, read from the DEG table
n2 <- degs$gene_symbol[degs$genotype == "N2"]; a2 <- degs$gene_symbol[degs$genotype == "RB2060 (argk-2)"]
a4 <- degs$gene_symbol[degs$genotype == "RB2598 (argk-4)"]
v <- c(N2_only = length(setdiff(n2, union(a2, a4))), N2_argk2_only = length(setdiff(intersect(n2, a2), a4)),
       all_three = length(Reduce(intersect, list(n2, a2, a4))), N2_argk4_only = length(setdiff(intersect(n2, a4), a2)),
       argk2_only = length(setdiff(a2, union(n2, a4))), argk2_argk4_only = length(setdiff(intersect(a2, a4), n2)),
       argk4_only = length(setdiff(a4, union(n2, a2))), N2_total = length(n2), argk2_total = length(a2), argk4_total = length(a4))
print(v); write.csv(data.frame(region = names(v), n = unname(v)), file.path(OUT, "Figure1B_Venn_counts.csv"), row.names = FALSE)

circ <- function(x0, y0, r = 1, id) { t <- seq(0, 2 * pi, length.out = 200); data.frame(x = x0 + r * cos(t), y = y0 + r * sin(t), id = id) }
cs <- rbind(circ(-0.6, 0.35, id = "N2"), circ(0.6, 0.35, id = "argk2"), circ(0, -0.65, id = "argk4"))
lab <- data.frame(x = c(-1.05, 0, 0, -0.62, 1.05, 0.62, 0), y = c(0.6, 0.75, 0, -0.3, 0.6, -0.3, -1.05),
                  n = v[c("N2_only", "N2_argk2_only", "all_three", "N2_argk4_only", "argk2_only", "argk2_argk4_only", "argk4_only")])
p <- ggplot() + geom_polygon(data = cs, aes(x, y, group = id), fill = NA, colour = "black", linewidth = 0.4) +
  geom_text(data = lab, aes(x, y, label = n), size = 2.8) +
  annotate("text", x = -1.0, y = 1.5, label = "N2", size = 2.8) +
  annotate("text", x = 1.0, y = 1.5, label = "italic('argk-2')^'-/-'", parse = TRUE, size = 2.8) +
  annotate("text", x = 0, y = -1.8, label = "italic('argk-4')^'-/-'", parse = TRUE, size = 2.8) +
  coord_equal(clip = "off") + theme_void() + labs(title = "Treatment DEGs") +
  theme(plot.title = element_text(size = 8, hjust = 0.5), plot.margin = margin(4, 4, 4, 4))
ggsave(file.path(OUT, "Figure1B_Venn.pdf"), p, width = 2.4, height = 2.4)
writeLines(c(R.version.string, paste("DESeq2", packageVersion("DESeq2")), paste("apeglm", packageVersion("apeglm")),
             paste("ashr", packageVersion("ashr"))), file.path(OUT, "sessionInfo_short.txt"))
