#!/usr/bin/env python3
"""
16_Supp_table_GxE_ZIP2.py
Table of the 90 GxE genes with ZIP-2 target status.
class: sub-additive if argk-2 response <= N2 response. retained_fraction = argk-2 response / N2 response.
Input:  outputs/DESeq2/DESeq2_effect_classification.csv, outputs/DESeq2/contrasts/, data/reference/enrichment/tf_term2gene.tsv
Output: outputs/supplementary/GxE90_ZIP2_table.csv
Run:    python scripts/16_Supp_table_GxE_ZIP2.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DESEQ = ROOT / "outputs/DESeq2"
OUT = ROOT / "outputs/supplementary/GxE90_ZIP2_table.csv"

effects = pd.read_csv(DESEQ / "DESeq2_effect_classification.csv")
gxe = effects[effects["effect_class"] == "GxE"].set_index("gene_symbol")

geno_unt = pd.read_csv(DESEQ / "contrasts/RB2060untreated_vs_N2untreated_ALL.csv").set_index("gene_symbol")
geno_trt = pd.read_csv(DESEQ / "contrasts/RB2060treated_vs_N2treated_ALL.csv").set_index("gene_symbol")

tf = pd.read_csv(ROOT / "data/reference/enrichment/tf_term2gene.tsv", sep="\t")
zip2_targets = set(tf.loc[tf["term"] == "zip-2", "gene"])

table = pd.DataFrame({
    "gene_symbol": gxe.index,
    "gene": geno_trt.loc[gxe.index, "public_name"].values,
    "ZIP2_target": gxe.index.isin(zip2_targets),
    "N2_resp": gxe["lfc_treat_N2"].values,
    "argk2_resp": gxe["lfc_treat_RB"].values,
    "GxT": gxe["lfc_gxe"].values,
    "baseline": gxe["lfc_geno_unt"].values,
    "baseline_padj": geno_unt.loc[gxe.index, "padj"].values,
    "treated_state": geno_trt.loc[gxe.index, "log2FoldChange"].values,
    "treated_padj": geno_trt.loc[gxe.index, "padj"].values,
})
table["class"] = np.where(table["argk2_resp"] <= table["N2_resp"], "sub-additive", "supra-additive")
table["treated_state_call"] = np.where(
    table["treated_padj"] >= 0.05, "level with N2 (ns)",
    np.where(table["treated_state"] < 0, "below N2 (sig)", "above N2 (sig)"),
)
table["retained_fraction"] = table["argk2_resp"] / table["N2_resp"]

table["_not_zip2"] = ~table["ZIP2_target"]
table = table.sort_values(["_not_zip2", "GxT"], kind="stable").drop(columns="_not_zip2")
table = table.round(3)

OUT.parent.mkdir(parents=True, exist_ok=True)
table.to_csv(OUT, index=False)
print(f"{len(table)} GxE genes; {int(table['ZIP2_target'].sum())} ZIP-2 targets; "
      f"{(table['class'] == 'sub-additive').sum()} sub-additive, "
      f"{(table['class'] == 'supra-additive').sum()} supra-additive")
print("wrote", OUT)
