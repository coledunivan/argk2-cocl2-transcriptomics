# ARGK-2 sets a transcriptional stress response baseline in *Caenorhabditis elegans*

Analysis code and processed data for Dunivan & Fausett.
Full-factorial bulk RNA-seq of *C. elegans* N2 (wild type), *argk-2(ok2723)* (RB2060) and
*argk-4(ok3602)* (RB2598) under acute CoCl₂ oxidative stress, with qPCR validation.

| Resource | Location |
|---|---|
| Raw sequencing reads | NCBI GEO [GSE333535](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE333535) |
| Code + processed data | This repository |
| Archived snapshot | Zenodo, 10.5281/zenodo.21613293 |

## Quick start

```bash
git clone https://github.com/coledunivan/argk2-cocl2-transcriptomics.git
cd argk2-cocl2-transcriptomics

Rscript environment/install_R_packages.R       # CRAN + Bioconductor
pip install -r environment/requirements.txt    # Python

# run in order, always from the repository root
Rscript scripts/01_DESeq2_model.R
Rscript scripts/02_contrast_tables.R
python  scripts/03_contrast_descriptions.py
# ... see the table below
```

All scripts are launched from the repository root. `outputs/` is committed, so every table
and panel can be inspected without re-running anything.

## Pipeline

Scripts are numbered in dependency order.

| # | Script | Produces | Manuscript |
|---|---|---|---|
| 00 | `00_QC_report.R` | `outputs/QC/`: PCA, sample-distance heatmap, dispersion estimates | Supp. Figure 5 |
| 01 | `01_DESeq2_model.R` | `outputs/DESeq2/`: 16-library model (N2, RB2060), shrunk contrast tables, effect classification, `dds` object | Methods |
| 02 | `02_contrast_tables.R` | `outputs/DESeq2/contrasts/`: six pairwise contrasts and the G×E interaction term, `_ALL` and `_DEGs` tables | Supplementary Data (DEG tables) |
| 03 | `03_contrast_descriptions.py` | adds the WormBase one-line description to the tables from `02` | |
| 04 | `04_Figure1.R` | `outputs/figures/Figure1/`: PCA, knockout check, volcanoes | **Figure 1A, C, D** |
| 05 | `05_Figure1B_Venn.R` | `outputs/figures/Figure1/Venn/`: 24-library treatment DEG tables and overlap counts | **Figure 1B** |
| 06 | `06_build_enrichment_annotation.py` | `data/reference/enrichment/`: GO, KEGG and TFLink term-to-gene tables (committed; run only to rebuild) | Methods |
| 07 | `07_enrichment_ORA.R` | `outputs/enrichment/`: GO / KEGG / TF-target over-representation, all terms tested, redundancy flags | Supplementary Data (enrichment tables) |
| 08 | `08_Figure2_Figure3_panels.R` | `outputs/figures/Figure2/`, `outputs/figures/Figure3/`: one panel and one source-data CSV per contrast | **Figure 2A–D, Figure 3A–D** |
| 09 | `09_Figure4_GxE.py` | `outputs/figures/Figure4/`: G×E scatter, TF target proportions, G×E heatmap | **Figure 4A, C, D** |
| 10 | `10_Figure4B_TF_immune_enrichment.py` | `outputs/figures/Figure4/Figure4B/`: immune-gene enrichment of TFLink target sets | **Figure 4B** |
| 11 | `11_qPCR_fit_efficiencies.py` | `outputs/qPCR/primer_efficiencies.csv`, standard-curve panel | Supp. Figure 2 |
| 12 | `12_qPCR_apply_pfaffl.py` | `outputs/qPCR/`: efficiency-corrected ΔΔCq tables, qPCR panel | Supp. Figure 1 |
| 13 | `13_qPCR_figure.py` | re-renders the qPCR panel from the saved CSVs | |
| 14 | `14_Supp_additive_specificity.py` | `outputs/supplementary/Figure_S_additive_vs_gxe.*` | Supp. Figure 4 |
| 15 | `15_Supp_GxE_heatmap.py` | `outputs/supplementary/Figure_S3_GxE_heatmap.*` | Supp. Figure 3 |
| 16 | `16_Supp_table_GxE_ZIP2.py` | `outputs/supplementary/GxE90_ZIP2_table.csv` | Supplementary Data (G×E genes and ZIP-2 targets) |

Dependencies: `01` → `02` → `03` → `05`, `07`, `09`, `16`. `07` → `08`. `01` → `14`, `15`. `11` → `12` → `13`.
`04`, `10` and `00` run on their own.

Shared helpers: `scripts/_utils.R` and `scripts/qpcr/`.

### Figure map

| Figure | Panel | Script | Source data |
|---|---|---|---|
| 1 | A PCA | `04` | `outputs/figures/Figure1/Figure1A_PCA.pdf` |
| 1 | B treatment DEG overlap | `05` | `Figure1/Venn/Figure1B_Venn_counts.csv`, `Venn_treatment_DEGs_24lib.csv` |
| 1 | C knockout check | `04` | `Figure1/Figure1C_KO_validation.pdf` |
| 1 | D volcanoes | `04` | `Figure1/DEGs/*.csv` |
| 2 | A *argk-2* vs N2, untreated | `07`, `08` | `Figure2/GO_KEGG_geno_unt_source_data.csv` |
| 2 | B N2 treated vs untreated | `07`, `08` | `Figure2/GO_KEGG_N2_treat_source_data.csv` |
| 2 | C *argk-2* treated vs untreated | `07`, `08` | `Figure2/GO_KEGG_RB_treat_source_data.csv` |
| 2 | D interaction | `07`, `08` | `Figure2/GO_KEGG_GxE_source_data.csv` |
| 3 | A–D TF targets, same four contrasts | `07`, `08` | `Figure3/TF_*_source_data.csv` |
| 4 | A G×E scatter | `09` | `Figure4/Figure4_effect_table_used.csv` |
| 4 | B TF immune-target enrichment | `10` | `Figure4/Figure4B/enrichment_results.csv` |
| 4 | C TF target proportions | `09` | `Figure4/Figure4C_TF_target_proportions.csv` |
| 4 | D G×E heatmap | `09` | `Figure4/Figure4D_selected_genes.csv` |

The manuscript figures were assembled in Adobe Illustrator from these panels (greyscale fills,
shortened term names, panel lettering). The scripts reproduce the data in every panel, not the
final layout.

## Analysis settings

| Step | Setting | Where |
|---|---|---|
| Model (everything except Figure 1) | 16 libraries, N2 and RB2060; `~ genotype * treatment + genotype:experiment + treatment:experiment`; 13,536 genes | `01` |
| Shrinkage | apeglm for single coefficients, ashr for coefficient sums | `01`, `02`, `05` |
| DEG tables | BH padj < 0.05 and \|shrunk log₂FC\| > 1 | `02` |
| Figure 1A, C | 24 libraries (N2, RB2060, RB2598), unfiltered featureCounts table; PCA after `limma::removeBatchEffect` | `04` |
| Figure 1D | within-treatment fits, `~ genotype`; padj < 0.05 and \|log₂FC\| > 1 | `04` |
| Figure 1B | 24-library full-factorial model on the 13,536-gene matrix; padj < 0.05 and \|shrunk log₂FC\| > 1 | `05` |
| Over-representation input | padj < 0.05, no fold-change cut, up and down pooled; background = 13,536 modelled genes | `07` |
| GO (BP, MF, CC) | 30–900 genes, FDR < 1e-4 | `07` |
| KEGG | 20–200 genes, FDR < 1e-2 | `07` |
| TF targets (TFLink) | 100–9,000 targets, FDR < 1e-3 | `07` |
| Redundancy | rrvgo (Rel, 0.7) on GO, then Jaccard > 0.7 on all collections; flagged, not removed from the tables | `07` |
| G×E class | DE in a treatment and a genotype contrast, interaction padj < 0.05; 90 genes | `01` |
| Figure 4B | occupancy-stratified exact test, TFs with ≥ 50 targets, BH q < 0.05 and fold > 1 | `10` |
| qPCR | efficiency-corrected ΔΔCq (Pfaffl), reference *tba-1* | `11`, `12` |

## Repository layout

```
argk2-cocl2-transcriptomics/
├── data/                               inputs (see data/README.md)
│   ├── RNASEQ61125.csv                 raw gene × sample count matrix
│   ├── CleanedCounts.csv               annotated counts
│   ├── Sample_Metadata_Table.csv       genotype × treatment × experiment × replicate
│   ├── reference/                      KEGG, TFLink join, WormBase WS298, enrichment term tables
│   └── qPCR/                           Bio-Rad CFX exports: runs and efficiency curves
├── scripts/                            numbered pipeline (table above)
│   ├── _utils.R
│   └── qpcr/
├── outputs/
│   ├── DESeq2/                         model tables, effect classification, dds object
│   │   └── contrasts/                  pairwise contrast and interaction tables
│   ├── enrichment/                     GO / KEGG / TF over-representation tables
│   ├── figures/Figure1..4/             panels and source data
│   ├── qPCR/                           efficiency and ΔΔCq tables
│   ├── supplementary/                  supplementary figures and tables
│   └── QC/
├── environment/                        dependency manifests, versions
├── docs/                               qPCR methods report
├── LICENSE                             MIT (code)
└── LICENSE-DATA                        CC BY 4.0 (data and figures)
```

## Notes on the committed outputs

- The tables in `outputs/` are the ones the manuscript figures were drawn from. Re-running the
  scripts under the versions in `environment/versions.md` reproduces every significance call,
  DEG list, Venn count and enrichment result. Shrunk log₂ fold changes can differ in the third
  decimal between DESeq2, apeglm and ashr versions.
- `data/reference/RNAseq_to_TF_Targets.csv.gz` is ~79 MB uncompressed. R and pandas read the
  `.gz` directly; scripts use an uncompressed copy if one is present.
- `06` downloads `go-basic.obo` (32 MB) and `10` downloads TFLink v1.0 and WormBase WS298
  files on first run. These are not committed. `10` takes the immune GO term list from QuickGO
  at run time.
- `12` reads `outputs/qPCR/qPCR_per_run_ddcq_classic.csv` as an input; raw Cq files for the
  seven earlier plates were not retained (see `data/README.md`).

## Requirements

**R 4.4** with Bioconductor 3.20: `DESeq2`, `apeglm`, `ashr`, `limma`, `clusterProfiler`,
`rrvgo`, `GOSemSim`, `org.Ce.eg.db`, `GO.db`, `dplyr`, `tidyr`, `readr`, `tibble`, `stringr`,
`purrr`, `ggplot2`, `patchwork`, `ggrepel`, `pheatmap`, `RColorBrewer`, `scales`, `ragg`

**Python ≥ 3.10:** `pandas`, `numpy`, `scipy`, `statsmodels`, `matplotlib`, `adjustText`, `requests`

Exact versions: `environment/versions.md`.

## Citation

Please cite the manuscript and the Zenodo archive. See `CITATION.cff`.

## License

Code (`scripts/`, `environment/`) is MIT, see `LICENSE`.
Data and figures (`data/`, `outputs/`) are CC BY 4.0, see `LICENSE-DATA`.

## Contact

Sarah Fausett, Department of Biology and Marine Biology, University of North Carolina Wilmington
fausetts@uncw.edu
