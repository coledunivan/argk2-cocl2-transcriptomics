#!/usr/bin/env Rscript
# 08_Figure2_Figure3_panels.R
# Bar panels for Figure 2 (GO, KEGG) and Figure 3 (TF targets). All kept terms, no top-N.
# Figure 2: A geno_unt, B N2_treat, C RB_treat, D GxE. Figure 3: same order.
# Input:  outputs/enrichment/significant_with_redundancy.csv
# Output: outputs/figures/Figure2/, outputs/figures/Figure3/ (panel PDF, PNG, source data CSV)
# Run:    Rscript scripts/08_Figure2_Figure3_panels.R [indir] [outdir]

suppressPackageStartupMessages({ library(dplyr); library(readr); library(stringr); library(ggplot2); library(ragg) })
select <- dplyr::select; filter <- dplyr::filter
args <- commandArgs(trailingOnly = TRUE)
IN <- if (length(args) >= 1) args[1] else "outputs/enrichment"
OUTBASE <- if (length(args) >= 2) args[2] else "outputs/figures"
OUT2 <- file.path(OUTBASE, "Figure2"); OUT3 <- file.path(OUTBASE, "Figure3")
for (d in c(OUT2, OUT3)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
W <- 3.5; WRAP <- 34; FONT <- "Liberation Sans"
titles <- c(N2_treat = "N2: CoCl₂ Treated vs. Untreated", RB_treat = "argk-2: CoCl₂ Treated vs. Untreated",
            geno_unt = "argk-2 vs. N2, Untreated", GxE = "G × E Interaction DEGs")
cat_levels <- c("GO:MF", "KEGG", "GO:BP", "GO:CC", "TF"); cat_labels <- c("Molecular Functions", "KEGG", "Biological Processes", "Cellular Compartments", "TF targets")
cat_pal <- setNames(c("#F2A7C6", "#A8E6D3", "#74C4EE", "#C8B9EF", "#F6D28B"), cat_labels)
tidy_name <- function(x) x |> str_replace("^biological process involved in interspecies interaction between organisms$", "interspecies interaction") |>
  str_replace("^Longevity regulating pathway - multiple species$", "Longevity regulating pathway (multi-species)") |>
  str_replace("^Longevity regulating pathway - worm$", "Longevity regulating pathway (worm)")
thm <- theme_classic(base_size = 6, base_family = FONT) +
  theme(text = element_text(colour = "black"), plot.title = element_text(size = 7, face = "bold", hjust = 0.5, margin = margin(b = 4)),
        plot.subtitle = element_text(size = 5.5, hjust = 0.5, margin = margin(b = 3)),
        axis.text.y = element_text(size = 5.5, face = "bold", colour = "black", lineheight = 0.78, margin = margin(r = 1)),
        axis.text.x = element_text(size = 5.5, face = "bold", colour = "black"), axis.title.x = element_text(size = 6.5, colour = "black", margin = margin(t = 2)),
        axis.line = element_line(linewidth = 0.4, colour = "black"), axis.ticks = element_line(linewidth = 0.4, colour = "black"), axis.ticks.length = unit(0.07, "cm"),
        axis.ticks.length.y = unit(0.1, "cm"), axis.line.y = element_blank(),
        legend.title = element_blank(), legend.text = element_text(size = 5.5), legend.key.size = unit(0.25, "cm"), legend.key.spacing.y = unit(0.02, "cm"),
        legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0), legend.position = "bottom", legend.box.spacing = unit(0.05, "cm"),
        plot.margin = margin(3, 6, 2, 2))
prep <- function(d) d |> mutate(cat = factor(source, cat_levels, cat_labels), name = str_wrap(tidy_name(Description), WRAP)) |>
  arrange(cat, desc(FoldEnrichment)) |> mutate(name = factor(name, levels = rev(unique(name))))
height_for <- function(n) 3.5 + 0.17 * max(0, n - 10)
panel <- function(d, title, subtitle, legend = TRUE, xlab = expression(log[2]~"fold enrichment")) {
  pad <- max(0, 10 - nlevels(d$name)) / 2 + 0.7
  p <- ggplot(d, aes(log2FE, name)) + geom_col(aes(fill = cat), width = 0.62, colour = "black", linewidth = 0.3) +
    scale_fill_manual(values = cat_pal, drop = TRUE) +
    guides(fill = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(colour = "black", linewidth = 0.3))) +
    geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
    scale_x_continuous(limits = c(0, max(d$log2FE) * 1.08), expand = expansion(0)) + scale_y_discrete(expand = expansion(add = pad)) +
    labs(x = xlab, y = NULL, title = title, subtitle = subtitle) + thm
  if (!legend) p <- p + theme(legend.position = "none")
  p
}
save_pdf <- function(p, stem, n, OUT) { h <- height_for(n)
  ggsave(file.path(OUT, paste0(stem, ".pdf")), p, width = W, height = h, device = cairo_pdf)
  ggsave(file.path(OUT, paste0(stem, ".png")), p, width = W, height = h, dpi = 400, device = agg_png, bg = "white") }

red <- read_csv(file.path(IN, "significant_with_redundancy.csv"), show_col_types = FALSE) |> filter(kept)
cols <- c("comparison", "source", "ID", "Description", "Count", "term_size", "FoldEnrichment", "log2FE", "pvalue", "p.adjust", "geneID")
for (k in names(titles)) {
  g <- red |> filter(comparison == k, source != "TF") |> prep()
  if (nrow(g)) { save_pdf(panel(g, titles[[k]], "GO 30–900 genes, FDR < 1e-4 · KEGG 20–200, FDR < 1e-2\nall terms after REVIGO reduction"), paste0("GO_KEGG_", k), nrow(g), OUT2)
    write_csv(g |> select(all_of(cols)), file.path(OUT2, paste0("GO_KEGG_", k, "_source_data.csv"))) }
  t <- red |> filter(comparison == k, source == "TF") |> prep()
  if (nrow(t)) { save_pdf(panel(t, titles[[k]], "TFLink targets, 100–9000 per TF, FDR < 1e-3\nall significant TFs", legend = FALSE,
                                xlab = expression(log[2]~"fold enrichment of TF targets")), paste0("TF_", k), nrow(t), OUT3)
    write_csv(t |> select(all_of(cols)), file.path(OUT3, paste0("TF_", k, "_source_data.csv"))) }
  cat(k, "GO/KEGG bars:", nrow(g), " TF bars:", nrow(t), "\n")
}
