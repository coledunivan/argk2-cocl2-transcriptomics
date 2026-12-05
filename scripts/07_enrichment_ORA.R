#!/usr/bin/env Rscript
# 07_enrichment_ORA.R
# GO / KEGG / TF-target over-representation (Figures 2 and 3).
# Gene sets: padj < 0.05, up and down pooled. Background: 13,536 modelled genes.
# GO 30-900 genes, FDR < 1e-4. KEGG 20-200, FDR < 1e-2. TF targets 100-9000, FDR < 1e-3.
# Redundancy: rrvgo (Rel, 0.7) on GO, then Jaccard > 0.7; flagged in column kept.
# Input:  outputs/DESeq2/contrasts/*_ALL.csv, data/reference/enrichment/
# Output: outputs/enrichment/
# Run:    Rscript scripts/07_enrichment_ORA.R [LFC_DEG] [outdir]

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(stringr)
  library(clusterProfiler); library(rrvgo) })
select <- dplyr::select; filter <- dplyr::filter
args <- commandArgs(trailingOnly = TRUE)
LFC_DEG <- if (length(args) >= 1) as.numeric(args[1]) else 0
OUT <- if (length(args) >= 2) args[2] else "outputs/enrichment"
REF <- "data/reference/enrichment"; IN <- "outputs/DESeq2/contrasts"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
PADJ_DEG <- 0.05; MIN_COUNT <- 2; RRVGO_T <- 0.7
SPEC <- list("GO:BP" = c(30, 900, 1e-4), "GO:MF" = c(30, 900, 1e-4), "GO:CC" = c(30, 900, 1e-4),
             "KEGG" = c(20, 200, 1e-2), "TF" = c(100, 9000, 1e-3))

t2g <- bind_rows(read_tsv(file.path(REF, "term2gene_all.tsv.gz"), show_col_types = FALSE),
                 read_tsv(file.path(REF, "tf_term2gene.tsv"), show_col_types = FALSE) |> mutate(source = "TF"))
t2n <- bind_rows(read_tsv(file.path(REF, "term2name_all.tsv"), show_col_types = FALSE, quote = ""),
                 t2g |> filter(source == "TF") |> distinct(source, term) |> mutate(name = term))

contr <- list(
  N2_treat = list(file = file.path(IN, "N2treated_vs_N2untreated_ALL.csv"),         label = "N2 treated vs untreated"),
  RB_treat = list(file = file.path(IN, "RB2060treated_vs_RB2060untreated_ALL.csv"), label = "argk-2 treated vs untreated"),
  geno_unt = list(file = file.path(IN, "RB2060untreated_vs_N2untreated_ALL.csv"),   label = "argk-2 vs N2, untreated"),
  GxE      = list(file = file.path(IN, "GxE_interaction_term_ALL.csv"),             label = "G x E interaction"))
sets <- list(); universe <- NULL
for (k in names(contr)) {
  d <- read_csv(contr[[k]]$file, show_col_types = FALSE)
  if (is.null(universe)) universe <- unique(d$gene_symbol) else stopifnot(setequal(universe, d$gene_symbol))
  sets[[k]] <- d$gene_symbol[!is.na(d$padj) & d$padj < PADJ_DEG & abs(d$log2FoldChange) > LFC_DEG]
}
cat("universe:", length(universe), "genes; LFC_DEG =", LFC_DEG, "\n")
cat(sprintf("%-10s %5d\n", names(sets), sapply(sets, length)), sep = "")

t2g_bg <- t2g |> filter(gene %in% universe)
sizes <- t2g_bg |> count(source, term, name = "term_size")
tested <- sizes |> rowwise() |> filter(term_size >= SPEC[[source]][1], term_size <= SPEC[[source]][2]) |> ungroup()
n_tested <- tested |> count(source, name = "terms_tested")
print(as.data.frame(n_tested), row.names = FALSE)

run_one <- function(genes, src) {
  tg <- t2g_bg |> semi_join(tested |> filter(source == src), by = c("source", "term")) |> select(term, gene)
  tn <- t2n |> filter(source == src) |> select(term, name)
  e <- enricher(genes, universe = universe, TERM2GENE = tg, TERM2NAME = tn, pAdjustMethod = "BH",
                pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 1, maxGSSize = 1e6)
  if (is.null(e) || nrow(e@result) == 0) return(NULL)
  as.data.frame(e) |>
    mutate(source = src,
           k = as.numeric(sub("/.*", "", GeneRatio)), n = as.numeric(sub(".*/", "", GeneRatio)),
           K = as.numeric(sub("/.*", "", BgRatio)),  N = as.numeric(sub(".*/", "", BgRatio)),
           FoldEnrichment = (k / n) / (K / N), log2FE = log2(FoldEnrichment)) |>
    select(source, ID, Description, Count = k, set_size = n, term_size = K, universe = N,
           FoldEnrichment, log2FE, pvalue, p.adjust, geneID)
}
res <- list()
for (s in names(sets)) for (src in names(SPEC)) {
  r <- run_one(sets[[s]], src)
  if (!is.null(r)) res[[length(res) + 1]] <- r |> mutate(comparison = s, .before = 1)
}
all <- bind_rows(res) |> mutate(label = unname(sapply(comparison, function(x) contr[[x]]$label)),
                                 fdr_threshold = sapply(source, function(x) SPEC[[x]][3]),
                                 significant = p.adjust < fdr_threshold & Count >= MIN_COUNT) |>
  left_join(n_tested, by = "source")
write_csv(all, file.path(OUT, "all_terms_tested.csv"))

sig <- all |> filter(significant)
reduce_go <- function(d, ont) {
  if (nrow(d) < 2) return(d |> mutate(cluster_rep = Description, kept = TRUE))
  sm <- tryCatch(calculateSimMatrix(d$ID, orgdb = "org.Ce.eg.db", ont = ont, method = "Rel"), error = function(e) NULL)
  if (is.null(sm) || nrow(sm) < 2) return(d |> mutate(cluster_rep = Description, kept = TRUE))
  sc <- setNames(-log10(d$p.adjust), d$ID)
  rd <- reduceSimMatrix(sm, scores = sc[rownames(sm)], threshold = RRVGO_T, orgdb = "org.Ce.eg.db")
  d |> left_join(rd |> select(go, parent, parentTerm), by = c("ID" = "go")) |>
    mutate(cluster_rep = coalesce(parentTerm, Description), kept = is.na(parent) | parent == ID)
}
reduce_jaccard <- function(d) {
  d <- d |> arrange(desc(kept), p.adjust, desc(FoldEnrichment)); gl <- strsplit(d$geneID, "/")
  d$jaccard_rep <- NA_character_; idx <- which(d$kept)
  if (length(idx) >= 2) for (a in 2:length(idx)) { i <- idx[a]
    for (b in seq_len(a - 1)) { j <- idx[b]; if (!d$kept[j]) next
      jac <- length(intersect(gl[[i]], gl[[j]])) / length(union(gl[[i]], gl[[j]]))
      if (jac > RRVGO_T) { d$kept[i] <- FALSE; d$jaccard_rep[i] <- d$Description[j]; break } } }
  d
}
red <- sig |> group_by(comparison, source) |> group_modify(function(d, g) {
  d <- switch(as.character(g$source), "GO:BP" = reduce_go(d, "BP"), "GO:MF" = reduce_go(d, "MF"),
              "GO:CC" = reduce_go(d, "CC"), d |> mutate(cluster_rep = Description, kept = TRUE))
  reduce_jaccard(d) }) |> ungroup() |> arrange(comparison, source, p.adjust)
write_csv(red, file.path(OUT, "significant_with_redundancy.csv"))
summ <- red |> group_by(comparison, label, source) |>
  summarise(n_DE_genes_in_collection = first(set_size), n_significant = n(), n_after_REVIGO_overlap = sum(kept), .groups = "drop") |>
  left_join(n_tested, by = "source")
write_csv(summ, file.path(OUT, "summary.csv")); print(as.data.frame(summ), row.names = FALSE)
writeLines(c(sprintf("universe %d modelled genes; DEG: padj < %g & |log2FC| > %g, pooled", length(universe), PADJ_DEG, LFC_DEG),
             "size windows (within background) and FDR: GO 30-900 / 1e-4; KEGG 20-200 / 1e-2; TF 100-9000 / 1e-3; Count >= 2",
             paste("terms tested:", paste(n_tested$source, n_tested$terms_tested, collapse = "; ")),
             sprintf("rrvgo %g Rel on GO (GO.db %s); Jaccard > %g all collections; clusterProfiler %s, rrvgo %s, %s",
                     RRVGO_T, as.character(packageVersion("GO.db")), RRVGO_T, packageVersion("clusterProfiler"), packageVersion("rrvgo"), R.version.string),
             readLines(file.path(REF, "annotation_provenance.txt"))), file.path(OUT, "provenance.txt"))
