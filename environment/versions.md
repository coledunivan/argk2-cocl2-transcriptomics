# Software versions

Versions under which the pipeline was run end to end and checked against the committed outputs.

## R 4.4.3 (Bioconductor 3.20)

| Package | Version | Role |
|---|---|---|
| DESeq2 | 1.46.0 | Differential expression, variance-stabilizing transformation |
| apeglm | 1.28.0 | LFC shrinkage, single coefficients |
| ashr | 2.2-63 | LFC shrinkage, coefficient sums |
| limma | 3.62.1 | Batch-effect removal for the PCA only |
| clusterProfiler | 4.14.0 | GO, KEGG and TF-target over-representation (`enricher`) |
| rrvgo | 1.18.0 | GO redundancy reduction (REVIGO algorithm) |
| GOSemSim | 2.32.0 | Rel semantic similarity |
| org.Ce.eg.db | 3.20.0 | *C. elegans* annotation for rrvgo |
| GO.db | 3.20.0 | Gene Ontology |
| ggplot2 | 4.0.x | Plotting |
| patchwork, ggrepel, pheatmap, RColorBrewer, scales, ragg | current | Plot layout and devices |
| tidyverse | 2.0.0 | dplyr, tidyr, readr, tibble, purrr, stringr |

## Python 3.10+

| Package | Role |
|---|---|
| pandas, numpy | Tables |
| scipy, statsmodels | Statistics (qPCR, Figure 4B) |
| matplotlib, adjustText | Figure 4, qPCR and supplementary figures |
| requests | Downloads in `10_Figure4B_TF_immune_enrichment.py` |

## Annotation releases

| Resource | Release |
|---|---|
| Gene Ontology | go-basic.obo releases/2026-07-26 |
| GO annotations | EBI GOA *C. elegans*, generated 2026-11-04 |
| KEGG | `cel` pathways as committed in `data/reference/` |
| TFLink | *C. elegans* interactions, v1.0 |
| WormBase | WS298 |

## Earlier environment

The committed `outputs/DESeq2/` tables and `dds` object were first generated under
DESeq2 1.42. Re-fitting under DESeq2 1.46.0 gives the same significance calls, DEG
lists and effect classes; shrunk log2 fold changes agree to about 0.01.

To record the versions on your machine:

```bash
Rscript -e 'sessionInfo()'
pip freeze
```
