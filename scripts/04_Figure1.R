#!/usr/bin/env Rscript
# 04_Figure1.R
# Figure 1A (PCA), 1C (knockout check), 1D (volcanoes). 24 libraries.
# PCA on VST counts after limma::removeBatchEffect (experiment).
# Volcanoes: within-treatment fits, ~ genotype; padj < 0.05 and |log2FC| > 1.
# Input:  data/RNASEQ61125.csv, data/Sample_Metadata_Table.csv
# Output: outputs/figures/Figure1/
# Run:    Rscript scripts/04_Figure1.R

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(stringr); library(purrr); library(ggplot2)
  library(DESeq2)
  library(limma)  # removeBatchEffect (for PCA only)
  library(ggrepel)
  library(grid)
  library(patchwork)
  library(scales)
})

set.seed(2025)

# Config
COUNTS_FILE   <- "data/RNASEQ61125.csv"
METADATA_FILE <- "data/Sample_Metadata_Table.csv"
OUT_DIR       <- "outputs/figures/Figure1"
DEG_DIR       <- file.path(OUT_DIR, "DEGs")

PADJ_CUTOFF   <- 0.05
LFC_CUTOFF    <- 1
MIN_COUNT_SUM <- 10

EXCLUDE_STRAINS  <- c("MAH205")

ANNOT_COLS       <- c("ENTREZID", "ENSEMBL", "WORMBASE")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(DEG_DIR, showWarnings = FALSE, recursive = TRUE)

# Style

COL_UP   <- "#cb181d"
COL_DOWN <- "#2171b5"
COL_NS   <- "grey70"
COL_NA   <- "grey85"

COL_UNTR <- c(low = "#f7fbff", high = "#2171b5")
COL_TR   <- c(low = "#fff5f0", high = "#cb181d")

GROUP_COLORS <- c(
  "N2_untreated"     = "#3CB39C",
  "N2_treated"       = "#97C04F",
  "RB2060_untreated" = "#6FAEDB",
  "RB2060_treated"   = "#3FC5D8",
  "RB2598_untreated" = "#F2A6BC",
  "RB2598_treated"   = "#E66FA8"
)

GROUP_LABEL_EXPRS <- c(
  "N2_untreated"     = "'reference untreated'",
  "N2_treated"       = "'reference treated'",
  "RB2060_untreated" = "italic('argk-2')^'-/-'*' untreated'",
  "RB2060_treated"   = "italic('argk-2')^'-/-'*' treated'",
  "RB2598_untreated" = "italic('argk-4')^'-/-'*' untreated'",
  "RB2598_treated"   = "italic('argk-4')^'-/-'*' treated'"
)

GROUP_LEVELS <- c("N2_untreated",     "N2_treated",
                  "RB2060_untreated", "RB2060_treated",
                  "RB2598_untreated", "RB2598_treated")

GENOTYPE_LABELS <- c(
  "N2"     = "N2",
  "RB2060" = "argk-2(-/-)",
  "RB2598" = "argk-4(-/-)"
)

KO_TARGETS <- tibble(
  strain     = c("RB2060",       "RB2598"),
  gene_label = c("argk-2",       "argk-4"),
  gene_id    = c("CELE_W10C8.5", "CELE_F46H5.3")
)

# Load and align data

# Source the utils file from one of these standard locations
for (utils_path in c("scripts/_utils.R", "_utils.R", "../scripts/_utils.R")) {
  if (file.exists(utils_path)) { source(utils_path); break }
}
if (!exists("read_csv_robust")) {
  stop("Could not source scripts/_utils.R. Run this script from the repo root.")
}

raw_counts <- read_csv_robust(COUNTS_FILE, check.names = FALSE,
                              stringsAsFactors = FALSE)

stopifnot("gene" %in% colnames(raw_counts))

raw_counts <- raw_counts %>%
  filter(!is.na(gene),
         !duplicated(gene))

sample_cols <- setdiff(colnames(raw_counts), c("gene", ANNOT_COLS))
for (cc in sample_cols) {
  raw_counts[[cc]] <- as.numeric(as.character(raw_counts[[cc]]))
}

cat("Genes loaded: ", nrow(raw_counts), "\n", sep = "")
cat("(Note: biotype filter not applied -- no GENENAME column in new counts file.)\n")

counts <- raw_counts %>%
  column_to_rownames("gene") %>%
  select(-any_of(ANNOT_COLS))

coldata <- read_csv_robust(METADATA_FILE)
id_col_fig1 <- intersect(c("SampleLabel", "library_name", "Sample", "sample"),
                         colnames(coldata))[1]
if (is.na(id_col_fig1)) id_col_fig1 <- colnames(coldata)[1]
rownames(coldata) <- trimws(coldata[[id_col_fig1]])
coldata <- coldata[!coldata$genotype %in% EXCLUDE_STRAINS, , drop = FALSE]

counts_mat_temp <- as.matrix(counts)
counts_mat_temp <- harmonize_sample_names(counts_mat_temp, coldata,
                                          target_col = id_col_fig1,
                                          alt_col = setdiff(c("SampleLabel", "GEO_library_name"),
                                                            id_col_fig1)[1])
counts <- as.data.frame(counts_mat_temp, check.names = FALSE)

shared_samples <- intersect(colnames(counts), rownames(coldata))
if (length(shared_samples) == 0L) {
  stop("No overlapping sample names between counts and metadata.")
}
counts  <- counts[, shared_samples]
coldata <- coldata[shared_samples, , drop = FALSE]

counts <- as.matrix(counts)
mode(counts) <- "integer"

coldata$genotype   <- relevel(factor(coldata$genotype),   ref = "N2")
coldata$treatment  <- relevel(factor(coldata$treatment),  ref = "untreated")
coldata$experiment <- factor(coldata$experiment)

stopifnot(all(colnames(counts) == rownames(coldata)))

cat("\nLoaded ", nrow(counts), " genes x ", ncol(counts), " samples.\n", sep = "")
cat("Sample breakdown:\n")
print(table(coldata$genotype, coldata$treatment))

# DESeq2 models

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = coldata,
  design    = ~ genotype + treatment + experiment +
    genotype:treatment +
    genotype:experiment +
    treatment:experiment
)
dds <- dds[rowSums(counts(dds)) >= MIN_COUNT_SUM, ]
dds <- DESeq(dds)

make_within_dds <- function(tr_label) {
  cd <- coldata[coldata$treatment == tr_label, , drop = FALSE]
  cd$genotype <- relevel(droplevels(cd$genotype), ref = "N2")
  cc <- counts[, rownames(cd)]
  d  <- DESeqDataSetFromMatrix(countData = cc, colData = cd, design = ~ genotype)
  d  <- d[rowSums(counts(d)) >= MIN_COUNT_SUM, ]
  DESeq(d)
}
dds_un <- make_within_dds("untreated")
dds_tr <- make_within_dds("treated")

# Panel A - PCA

vsd <- vst(dds, blind = FALSE)

# Batch correction for the PCA only
mat <- assay(vsd)
mm  <- model.matrix(~ genotype * treatment,
                    data = as.data.frame(colData(vsd)))

assay(vsd) <- limma::removeBatchEffect(
  mat,
  batch  = colData(vsd)$experiment,
  design = mm
)

pcaData <- plotPCA(
  vsd,
  intgroup = c("genotype", "treatment", "experiment"),
  returnData = TRUE
)

percentVar <- round(100 * attr(pcaData, "percentVar"))

pcaData$PC2 <- -pcaData$PC2

cat("\nANOVA on principal components (after batch correction):\n")
cat("  PC1:\n")
print(
  summary(
    aov(PC1 ~ genotype * treatment + experiment, pcaData)
  )[[1]]
)

cat("  PC2:\n")
print(
  summary(
    aov(PC2 ~ genotype * treatment + experiment, pcaData)
  )[[1]]
)

pcaData <- pcaData %>%
  mutate(
    group = factor(
      paste(genotype, treatment, sep = "_"),
      levels = GROUP_LEVELS
    )
  )

panelA <- ggplot(
  pcaData,
  aes(
    x = PC1,
    y = PC2,
    colour = group
  )
) +
  geom_point(
    size = 3,
    alpha = 0.95
  ) +
  scale_colour_manual(
    name   = NULL,
    values = GROUP_COLORS,
    labels = parse(text = GROUP_LABEL_EXPRS[GROUP_LEVELS]),
    breaks = GROUP_LEVELS
  ) +
  guides(
    colour = guide_legend(
      ncol = 2,
      byrow = TRUE
    )
  ) +
  labs(
    x = sprintf(
      "PC1: %d%% variance",
      percentVar[1]
    ),
    y = sprintf(
      "PC2: %d%% variance",
      percentVar[2]
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.4, colour = "black"),
    axis.text = element_text(colour = "black", size = 9.5),
    axis.title = element_text(colour = "black", size = 10.5),
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.key.size = unit(0.4, "cm"),
    legend.text = element_text(size = 9.5)
  )

ggsave(
  file.path(
    OUT_DIR,
    "Figure1A_PCA.pdf"
  ),
  panelA,
  width = 7.5,
  height = 5.5
)

# Panel C -- Knockout validation

ko_rows <- list()
row_i <- 1L

for (target_i in seq_len(nrow(KO_TARGETS))) {
  gene_id    <- KO_TARGETS$gene_id[target_i]
  gene_label <- KO_TARGETS$gene_label[target_i]

  for (strain in c("RB2060", "RB2598")) {
    res <- as.data.frame(
      results(
        dds_un,
        contrast = c("genotype", strain, "N2"),
        alpha = PADJ_CUTOFF
      )
    )

    if (!gene_id %in% rownames(res)) {
      warning(sprintf("Target %s not found in dds_un results for %s.", gene_id, strain))
      next
    }

    ko_rows[[row_i]] <- tibble(
      target_gene = gene_label,
      strain      = strain,
      log2FC      = res[gene_id, "log2FoldChange"],
      padj        = res[gene_id, "padj"]
    )
    row_i <- row_i + 1L
  }
}

ko_lfc <- bind_rows(ko_rows)
if (nrow(ko_lfc) == 0L) {
  stop(
    "Knockout validation: no target genes found. ",
    "Check KO_TARGETS$gene_id against rownames(counts)."
  )
}

ko_lfc <- ko_lfc %>%
  mutate(
    mutant = recode(
      strain,
      "RB2060" = "argk-2",
      "RB2598" = "argk-4"
    ),
    target_title = recode(
      target_gene,
      "argk-2" = "italic('argk-2')~mRNA",
      "argk-4" = "italic('argk-4')~mRNA"
    ),
    stars = case_when(
      is.na(padj)  ~ NA_character_,
      padj < 1e-4  ~ "***",
      padj < 1e-3  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ NA_character_
    ),
    star_y = ifelse(!is.na(stars) & log2FC < 0, log2FC - 0.16, log2FC + 0.16)
  )

cat("\nKnockout validation (all target x mutant comparisons):\n")
print(ko_lfc, n = Inf)

ko_ymin <- min(c(ko_lfc$log2FC, ko_lfc$star_y), na.rm = TRUE) - 0.12
ko_ymax <- max(0.12, max(ko_lfc$log2FC, na.rm = TRUE) + 0.12)

panelB <- ggplot(
  ko_lfc,
  aes(x = mutant, y = log2FC, fill = mutant)
) +
  geom_col(
    width = 0.56,
    colour = "black",
    linewidth = 0.4
  ) +
  geom_hline(
    yintercept = 0,
    colour = "black",
    linewidth = 0.4
  ) +
  geom_text(
    aes(label = stars, y = star_y),
    size = 4.1,
    fontface = "bold",
    na.rm = TRUE
  ) +
  facet_wrap(
    ~ target_title,
    nrow = 1,
    labeller = label_parsed
  ) +
  scale_fill_manual(
    values = c(
      "argk-2" = GROUP_COLORS[["RB2060_untreated"]],
      "argk-4" = GROUP_COLORS[["RB2598_untreated"]]
    ),
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c(
      "argk-2" = expression(italic("argk-2")^"-/-"),
      "argk-4" = expression(italic("argk-4")^"-/-")
    )
  ) +
  coord_cartesian(ylim = c(ko_ymin, ko_ymax), clip = "off") +
  labs(
    x = NULL,
    y = expression(Log[2]~FC)
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 11, colour = "black"),
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.35),
    axis.text.x = element_text(size = 9.5, colour = "black"),
    axis.text.y = element_text(size = 9.5, colour = "black"),
    axis.title.y = element_text(size = 11, colour = "black"),
    panel.spacing.x = unit(0.55, "cm"),
    plot.margin = margin(5, 6, 5, 6)
  )

ggsave(
  file.path(OUT_DIR, "Figure1C_KO_validation.pdf"),
  panelB,
  width = 5.2,
  height = 3.3
)

# Panel D -- Volcano plots

contrast_grid <- expand.grid(
  strain    = c("RB2060", "RB2598"),
  treatment = c("untreated", "treated"),
  stringsAsFactors = FALSE
) %>%
  mutate(
    pretty_strain = unname(GENOTYPE_LABELS[strain]),
    label    = paste0(pretty_strain, " vs N2 (", treatment, ")"),
    file_tag = paste0(strain, "_vs_N2_", treatment)
  )

X_LIM <- c(-8, 8); Y_LIM <- c(0, 44)
COL_UP <- "#F15F55"; COL_DOWN <- "#5B9BD5"

make_volcano <- function(res, line1, line2, y_lab = TRUE) {
  df <- as.data.frame(res) %>%
    rownames_to_column("Gene") %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    mutate(
      y = -log10(padj),
      sig = case_when(
        padj < PADJ_CUTOFF & log2FoldChange >  LFC_CUTOFF ~ "Up",
        padj < PADJ_CUTOFF & log2FoldChange < -LFC_CUTOFF ~ "Down",
        TRUE ~ "ns"),
      sig = factor(sig, levels = c("Up", "Down", "ns")),
      out = !is.finite(y) | y > Y_LIM[2] | abs(log2FoldChange) > X_LIM[2],
      x_plot = pmin(pmax(log2FoldChange, X_LIM[1]), X_LIM[2]),
      y_plot = ifelse(is.finite(y), pmin(y, Y_LIM[2]), Y_LIM[2]))
  n_out <- sum(df$out)
  ggplot(df, aes(x_plot, y_plot, colour = sig)) +
    geom_point(data = ~ filter(.x, !out & sig == "ns"), size = 1.1, alpha = 0.75, stroke = 0) +
    geom_point(data = ~ filter(.x, !out & sig != "ns"), size = 1.4, alpha = 0.7, stroke = 0) +
    geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", linewidth = 0.3) +
    scale_colour_manual(values = c(Up = COL_UP, Down = COL_DOWN, ns = "black"),
                        breaks = c("Up", "Down"), labels = c("UP", "DN"), name = NULL) +
    scale_x_continuous(limits = X_LIM, breaks = seq(-8, 8, 4), expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = Y_LIM, breaks = seq(0, 40, 10), expand = expansion(mult = 0.01)) +
    coord_cartesian(clip = "off") +
    labs(title = line1, subtitle = parse(text = line2)[[1]],
         x = expression(Log[2]*FC),
         y = if (y_lab) expression(-Log[10]~"(adj. p-value)") else NULL) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "grey40", linewidth = 0.5),
      plot.title = element_text(size = 9, hjust = 0.5, colour = "black", margin = margin(b = 0)),
      plot.subtitle = element_text(size = 9, hjust = 0.5, colour = "black", margin = margin(b = 1)),
      axis.title = element_text(size = 8.5, colour = "black"),
      axis.title.x = element_text(margin = margin(t = 2)),
      axis.title.y = element_text(margin = margin(r = 2)),
      axis.text = element_text(size = 7.5, colour = "black"),
      axis.ticks = element_line(linewidth = 0.4, colour = "black"),
      legend.position = "inside", legend.position.inside = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_rect(fill = "white", colour = "black", linewidth = 0.3),
      legend.margin = margin(0, 2, 0, 2), legend.key.size = unit(0.22, "cm"),
      legend.key = element_blank(), legend.text = element_text(size = 7),
      plot.margin = margin(1, 2, 1, 1)) +
    guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1)))
}

contrast_grid <- contrast_grid[c(1, 3, 2, 4), ] %>%
  mutate(line1 = ifelse(treatment == "untreated", "Untreated", "Treated"),
         line2 = ifelse(strain == "RB2060", "italic('argk-2')^'-/-'~'vs. N2'", "italic('argk-4')^'-/-'~'vs. N2'"))

volcano_plots <- vector("list", nrow(contrast_grid))
for (i in seq_len(nrow(contrast_grid))) {
  row      <- contrast_grid[i, ]
  this_dds <- if (row$treatment == "untreated") dds_un else dds_tr
  res <- results(this_dds,
                 contrast = c("genotype", row$strain, "N2"),
                 alpha    = PADJ_CUTOFF)

  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene_symbol")
  write.csv(res_df,
            file = file.path(DEG_DIR,
                             paste0(row$strain, "_vs_N2_",
                                    row$treatment, "_DEGs.csv")),
            row.names = FALSE)

  p <- make_volcano(res, row$line1, row$line2, y_lab = (i == 1))
  volcano_plots[[i]] <- p
  ggsave(file.path(OUT_DIR,
                   paste0("Figure1D_volcano_", row$file_tag, ".pdf")),
         p, width = 3.4, height = 3.4)
}

panelC <- wrap_plots(volcano_plots, ncol = 4) & theme(plot.margin = margin(1, 2, 1, 1))

# the four volcanoes in one row (shared axes)
ggsave(file.path(OUT_DIR, "Figure1D_volcanoes.pdf"),  panelC, width = 7.2, height = 2.3, bg = "white")
ggsave(file.path(OUT_DIR, "Figure1D_volcanoes.png"),  panelC, width = 7.2, height = 2.3, dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR, "Figure1D_volcanoes.tiff"), panelC, width = 7.2, height = 2.3, dpi = 600, bg = "white", compression = "lzw")

message("Done. Figure 1 panels A, C and D written to: ", normalizePath(OUT_DIR))
