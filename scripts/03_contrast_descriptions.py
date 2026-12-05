#!/usr/bin/env python3
"""
03_contrast_descriptions.py
Adds a one-line WormBase WS298 description (short_description) to the contrast tables.
Input:  outputs/DESeq2/contrasts/*.csv, data/reference/wb/
Output: same tables, edited in place
Run:    python scripts/03_contrast_descriptions.py
"""
import gzip, re, glob
import pandas as pd

path = glob.glob("data/reference/wb/*functional_descriptions*.gz")[0]
blocks = gzip.open(path, "rt").read().split("\n=\n")
desc = {}
for b in blocks:
    lines = [l for l in b.strip().split("\n") if l and not l.startswith("#")]
    if not lines or not lines[0].startswith("WBGene"): continue
    wb = lines[0].split("\t")[0]
    text = " ".join(lines[1:])
    def field(name):
        m = re.search(name + r": (.*?)(?= (?:Concise|Automated|Gene class) description:|$)", text)
        return m.group(1).strip() if m else ""
    def first_sentence(s):
        s = re.sub(r"\s+", " ", s)
        p = re.sub(r"\b([A-Z])\. ", r"\1<DOT> ", s)
        p = re.sub(r"\b(e\.g|i\.e|sp|spp|et al|approx|ca|vs)\. ", r"\1<DOT> ", p)
        m = re.match(r"(.+?[.;])(\s|$)", p)
        out = (m.group(1) if m else p).rstrip(".;")
        return out.replace("<DOT>", ".")
    con, auto, gc = field("Concise description"), field("Automated description"), field("Gene class description")
    if con and not con.lower().startswith("none available"):
        d, src = first_sentence(con), "WormBase concise"
    elif auto and not auto.lower().startswith("none available"):
        d, src = first_sentence(auto), "WormBase automated"
    elif gc:
        d, src = gc.rstrip("."), "WormBase gene class"
    else:
        d, src = "", ""
    if len(d) > 160:
        cut = d[:157]; cut = cut[:cut.rfind(" ")] if " " in cut else cut
        d = cut + "…"
    desc[wb] = (d, src)

for f in sorted(glob.glob("outputs/DESeq2/contrasts/*_ALL.csv") + glob.glob("outputs/DESeq2/contrasts/*_DEGs.csv")):
    df = pd.read_csv(f)
    sd = df.wbgene.map(lambda w: desc.get(w, ("", ""))[0] if isinstance(w, str) else "")
    src = df.wbgene.map(lambda w: desc.get(w, ("", ""))[1] if isinstance(w, str) else "")
    fallback = df.description.fillna("").astype(str).str.replace(r"\s+", " ", regex=True).str.strip()
    use_fb = (sd == "") & (fallback != "") & (fallback != "NA")
    sd = sd.where(~use_fb, fallback); src = src.where(~use_fb, "counts annotation (GENENAME)")
    df["short_description"] = sd; df["description_source"] = src
    cols = list(df.columns);
    for c in ("short_description", "description_source"): cols.remove(c)
    i = cols.index("description") + 1
    df = df[cols[:i] + ["short_description", "description_source"] + cols[i:]]
    df.to_csv(f, index=False)
    print(f, "described:", (df.short_description != "").sum(), "/", len(df))
