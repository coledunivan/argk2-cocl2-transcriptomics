#!/usr/bin/env Rscript
# 02_contrast_tables.R
# Pairwise contrast tables and the GxE interaction term from the saved 16-library model.
# apeglm for single coefficients, ashr for coefficient sums; padj from results(alpha = 0.05).
# DEG: padj < 0.05 and |shrunk log2FC| > 1.
# Input:  outputs/DESeq2/DESeq2_dds_interaction_model.RData, data/reference/wb/, data/CleanedCounts.csv
# Output: outputs/DESeq2/contrasts/ (<tag>_ALL.csv, <tag>_DEGs.csv, contrast_summary.csv)
# Run:    Rscript scripts/02_contrast_tables.R

suppressPackageStartupMessages({ library(DESeq2); library(dplyr); library(tibble); library(readr) })

OUT <- "outputs/DESeq2/contrasts"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PADJ_CUTOFF <- 0.05; LFC_CUTOFF <- 1

load("outputs/DESeq2/DESeq2_dds_interaction_model.RData")  # dds
rn <- resultsNames(dds)
G <- "genotype_RB2060_vs_N2"; Tt <- "treatment_treated_vs_untreated"; GxT <- "genotypeRB2060.treatmenttreated"
stopifnot(all(c(G, Tt, GxT) %in% rn))

# annotation
wb <- read.csv(gzfile("data/reference/wb/c_elegans.PRJNA13758.WS298.geneIDs.txt.gz"), header = FALSE,
               col.names = c("taxon","wbgene","public_name","sequence_name","status","biotype")) |>
  filter(sequence_name != "") |>
  mutate(public_name = ifelse(public_name == "", sequence_name, public_name)) |>
  distinct(sequence_name, .keep_all = TRUE)
cc <- read.csv("data/CleanedCounts.csv", check.names = FALSE) |>
  transmute(gene_symbol, wbgene_counts = WORMBASE, description = GENENAME) |>
  distinct(gene_symbol, .keep_all = TRUE)

annotate <- function(df) {
  df |>
    left_join(wb |> select(sequence_name, public_name, wbgene, biotype),
              by = c("gene_symbol" = "sequence_name")) |>
    left_join(cc, by = "gene_symbol") |>
    mutate(wbgene = coalesce(wbgene, wbgene_counts),
           public_name = coalesce(public_name, gene_symbol)) |>
    select(-wbgene_counts)
}

# contrasts
cv <- function(...) { v <- setNames(rep(0, length(rn)), rn); w <- c(...); v[names(w)] <- w; unname(v) }

contrasts <- list(
  RB2060treated_vs_RB2060untreated = list(label = "argk-2(-/-) treated vs argk-2(-/-) untreated", formula = "T + GxT", coef = NULL,
                                          num = cv(c(treatment_treated_vs_untreated = 1, genotypeRB2060.treatmenttreated = 1))),
  N2treated_vs_N2untreated         = list(label = "N2 treated vs N2 untreated", formula = "T", coef = Tt, num = NULL),
  RB2060untreated_vs_N2untreated   = list(label = "argk-2(-/-) untreated vs N2 untreated", formula = "G", coef = G, num = NULL),
  N2treated_vs_RB2060untreated     = list(label = "N2 treated vs argk-2(-/-) untreated", formula = "T - G", coef = NULL,
                                          num = cv(c(treatment_treated_vs_untreated = 1, genotype_RB2060_vs_N2 = -1))),
  RB2060treated_vs_N2untreated     = list(label = "argk-2(-/-) treated vs N2 untreated", formula = "G + T + GxT", coef = NULL,
                                          num = cv(c(genotype_RB2060_vs_N2 = 1, treatment_treated_vs_untreated = 1, genotypeRB2060.treatmenttreated = 1))),
  RB2060treated_vs_N2treated       = list(label = "argk-2(-/-) treated vs N2 treated", formula = "G + GxT", coef = NULL,
                                          num = cv(c(genotype_RB2060_vs_N2 = 1, genotypeRB2060.treatmenttreated = 1))),
  GxE_interaction_term             = list(label = "G x E interaction term (argk-2 CoCl2 response minus N2 CoCl2 response)", formula = "GxT", coef = GxT, num = NULL)
)

summary_rows <- list()
for (tag in names(contrasts)) {
  k <- contrasts[[tag]]
  cat(sprintf("\n== %s  [%s]\n", k$label, k$formula))
  if (!is.null(k$coef)) {
    raw <- results(dds, name = k$coef, alpha = PADJ_CUTOFF)
    shr <- lfcShrink(dds, coef = k$coef, type = "apeglm", quiet = TRUE); shrink_type <- "apeglm"
  } else {
    raw <- results(dds, contrast = k$num, alpha = PADJ_CUTOFF)
    shr <- lfcShrink(dds, contrast = k$num, type = "ashr", quiet = TRUE); shrink_type <- "ashr"
  }
  stopifnot(identical(rownames(raw), rownames(shr)))
  out <- as.data.frame(shr) |> rownames_to_column("gene_symbol") |>
    transmute(gene_symbol, baseMean,
              log2FoldChange = log2FoldChange, lfcSE_shrunk = lfcSE,
              log2FoldChange_unshrunk = raw$log2FoldChange, lfcSE_unshrunk = raw$lfcSE,
              stat = raw$stat, pvalue = raw$pvalue, padj = raw$padj) |>
    annotate() |>
    mutate(contrast = k$label, model_terms = k$formula, shrinkage = shrink_type,
           direction = case_when(is.na(padj) ~ NA_character_,
                                 padj < PADJ_CUTOFF & log2FoldChange >  LFC_CUTOFF ~ "Up",
                                 padj < PADJ_CUTOFF & log2FoldChange < -LFC_CUTOFF ~ "Down",
                                 TRUE ~ "ns")) |>
    arrange(padj, desc(abs(log2FoldChange))) |>
    select(gene_symbol, public_name, wbgene, description, biotype, baseMean,
           log2FoldChange, lfcSE_shrunk, log2FoldChange_unshrunk, lfcSE_unshrunk,
           stat, pvalue, padj, direction, contrast, model_terms, shrinkage)
  degs <- out |> filter(direction %in% c("Up", "Down"))
  write_csv(out,  file.path(OUT, paste0(tag, "_ALL.csv")))
  write_csv(degs, file.path(OUT, paste0(tag, "_DEGs.csv")))
  cat(sprintf("   DEGs %d (up %d, down %d); padj<0.05 only: %d; shrinkage: %s\n",
              nrow(degs), sum(degs$direction == "Up"), sum(degs$direction == "Down"),
              sum(out$padj < PADJ_CUTOFF, na.rm = TRUE), shrink_type))
  summary_rows[[tag]] <- tibble(tag, contrast = k$label, model_terms = k$formula, shrinkage = shrink_type,
                                n_tested = sum(!is.na(out$padj)),
                                n_padj05 = sum(out$padj < PADJ_CUTOFF, na.rm = TRUE),
                                n_DEG = nrow(degs), n_up = sum(degs$direction == "Up"), n_down = sum(degs$direction == "Down"))
}
summ <- bind_rows(summary_rows)
write_csv(summ, file.path(OUT, "contrast_summary.csv"))
print(as.data.frame(summ))
