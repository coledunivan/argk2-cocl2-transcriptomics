# Data

Processed and reference data for the ARGK-2 / CoCl₂ RNA-seq study.
**Raw sequencing reads are not here** - they are deposited at NCBI GEO under
accession [GSE333535](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE333535).

## Count matrices and metadata

| File | Description |
|---|---|
| `RNASEQ61125.csv` | Primary gene × sample count matrix. Rows are WormBase sequence names; columns are GEO library names (`<strain>_<treatment>_EXP<n>_R<n>`). Input to `00` and `04` (Figure 1A, C, D). |
| `CleanedCounts.csv` | Annotated counts carrying `gene_symbol`, `ENTREZID`, `ENSEMBL`, `WORMBASE` and `GENENAME` alongside sample columns `A1`–`A32`. Retained for provenance and ID mapping. |
| `Sample_Metadata_Table.csv` | Sample sheet: `SampleLabel` (A1–A32), `genotype`, `treatment`, `experiment`, `replicate`, `GEO_library_name`. The `GEO_library_name` column is the join key between the two count matrices and the GEO submission. |

**Design.** 3 genotypes (N2, RB2060 = *argk-2(ok2723)*, RB2598 = *argk-4(ok3602)*)
× 2 treatments (untreated, 16 mM CoCl₂ for 3 h) × 2 independent experiments
× 2 biological replicates. Sample labels A27 and A28 are absent - those libraries
did not pass QC. `argk-1` (MAH205) was excluded from all analyses because the raw
counts showed incomplete knockdown.

## `reference/` (annotation resources)

| File | Source | Used by |
|---|---|---|
| `RNAseq_to_TF_Targets.csv.gz` | [TFLink](https://tflink.net) TF to target pairs, joined to the count matrix (13,536 genes). One row per TF to target edge, so genes repeat; scripts de-duplicate on `Gene`. Gzipped (~6 MB; ~79 MB uncompressed). `Name.TF` contains `1-Jun` (Excel date mangling of *jun-1*) and `-` (no TF name); see `06`. | `01`, `05`, `06`, `09`, `14`, `15` |
| `kegg_cel_pathway_to_gene.csv`, `kegg_cel_pathway_names.csv` | KEGG `cel` pathways (`clusterProfiler::download_KEGG("cel")`) | `06` |
| `org_Ce_eg_GO_map.csv` | GO term to gene map exported from `org.Ce.eg.db` | `_utils.R` |
| `wb/c_elegans.PRJNA13758.WS298.geneIDs.txt.gz` | WormBase WS298 gene IDs (public name, WBGene ID, biotype) | `02` |
| `wb/c_elegans.PRJNA13758.WS298.functional_descriptions.txt.gz` | WormBase WS298 functional descriptions | `03` |
| `enrichment/goa_worm.gaf.gz` | EBI GOA *C. elegans* annotations, generated 2026-11-04 | `06` |
| `enrichment/term2gene_all.tsv.gz`, `term2name_all.tsv` | GO BP / MF / CC (go-basic.obo release 2026-07-26, propagated to ancestors) and KEGG term tables, built by `06` | `07` |
| `enrichment/tf_term2gene.tsv` | TFLink TF to target sets, built by `06` | `07`, `16` |
| `enrichment/annotation_provenance.txt` | versions and counts for the tables above | `07` |

These are committed so the enrichment analyses reproduce exactly and do not depend on
live KEGG / GO services, which change between releases.

> The `.gz` files are read directly by R and pandas. Scripts use an uncompressed
> `RNAseq_to_TF_Targets.csv` if one exists locally (it is gitignored).

## `qPCR/` - Bio-Rad CFX exports

| Directory | Contents |
|---|---|
| `runs/ColeD_41726/` | One qPCR plate (all four genotype × treatment conditions): Quantification Cq Results, Melt Curve Summary, Melt Curve Peak Results, Run Information. |
| `efficiency_curves/Primer_Eff_022326-2/` | Standard curves: ugt-29, fbxa-79, fbxa-128, fbxc-58 (D0–D5) |
| `efficiency_curves/Primer_Efficiency_251104-2/` | Standard curves: ugt-31, t22f3.11, cest-34, fbxa-79 (D1–D6) |
| `efficiency_curves/Primer_Efficiency_NEW_-_tba-1__oac-7__ceh-74__zip-2-2/` | Standard curves: tba-1, oac-7, ceh-74, zip-2 (D0–D5) |

Raw Cq files for the seven earlier plates were not retained. Their per-plate ΔΔCq
values are preserved in `outputs/qPCR/qPCR_per_run_ddcq.csv`, and
`12_qPCR_apply_pfaffl.py` recomputes the aggregate across all eight plates from
that table plus the new run - see `docs/qPCR_integration_report.md` for the
consequences of this for exact reproducibility.

## License

Data in this directory are CC BY 4.0 (see `../LICENSE-DATA`). Redistributed
third-party resources retain their original terms, listed in that file.
