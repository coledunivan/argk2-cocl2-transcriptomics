# ARGK-2 sets a transcriptional stress response baseline in *Caenorhabditis elegans*

Code and processed data for Dunivan & Fausett.

Bulk RNA-seq analysis stress atlas of N2, *argk-2(ok2723)* (RB2060) and *argk-4(ok3602)* (RB2598) with and
without acute CoCl₂  exposure.

## Data

- Raw reads: NCBI GEO [GSE333535](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE333535)
- Archived copy of this repository: Zenodo, https://doi.org/10.5281/zenodo.24870359
- `data/`: count matrix, sample metadata, annotation tables, qPCR plate exports
- `outputs/`: the tables and panels behind each figure

## Requirements

R 4.4 (Bioconductor 3.20) and Python 3.10 or later. Package versions are listed in
`environment/versions.md`.

```bash
Rscript environment/install_R_packages.R
pip install -r environment/requirements.txt
```

## Scripts

Run from the repository root, in order.

| Script | Output |
|---|---|
| `00_QC_report.R` | QC plots (Supplementary Figure 5) |
| `01_DESeq2_model.R` | DESeq2 model and effect classes |
| `02_contrast_tables.R`, `03_contrast_descriptions.py` | DEG tables |
| `04_Figure1.R` | Figure 1A, C, D |
| `05_Figure1B_Venn.R` | Figure 1B |
| `06_build_enrichment_annotation.py` | GO, KEGG and TF target gene sets |
| `07_enrichment_ORA.R`, `08_Figure2_Figure3_panels.R` | Figures 2 and 3 |
| `09_Figure4_GxE.py` | Figure 4A, C, D |
| `10_Figure4B_TF_immune_enrichment.py` | Figure 4B |
| `11_qPCR_fit_efficiencies.py` | Supplementary Figure 2 |
| `12_qPCR_apply_pfaffl.py`, `13_qPCR_figure.py` | Supplementary Figure 1 |
| `14_Supp_additive_specificity.py` | Supplementary Figure 4 |
| `15_Supp_GxE_heatmap.py` | Supplementary Figure 3 |
| `16_Supp_table_GxE_ZIP2.py` | G×E gene table |

Figure panels were assembled in Adobe Illustrator.

## License

Code: MIT (`LICENSE`). Data and figures: CC BY 4.0 (`LICENSE-DATA`).

## Contact

Sarah Fausett, University of North Carolina Wilmington, fausetts@uncw.edu
