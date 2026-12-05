#!/usr/bin/env python3
"""
06_build_enrichment_annotation.py
Builds the term-to-gene tables for 07_enrichment_ORA.R: GO (BP, MF, CC), KEGG, TFLink TF targets.
GO annotations propagated to is_a / part_of ancestors; NOT-qualified and obsolete terms removed.
The built tables are committed; run only to rebuild.
Input:  data/reference/enrichment/goa_worm.gaf.gz, go-basic.obo (downloaded), data/reference/kegg_cel_*.csv,
        data/reference/RNAseq_to_TF_Targets.csv.gz
Output: data/reference/enrichment/
Run:    python scripts/06_build_enrichment_annotation.py
"""
import gzip, re, collections, datetime, csv, os, urllib.request
import pandas as pd
D = "data/reference/enrichment"
K = "data/reference"
OBO_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"
if not os.path.exists(f"{D}/go-basic.obo"):
    print("downloading", OBO_URL)
    req = urllib.request.Request(OBO_URL, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req) as r, open(f"{D}/go-basic.obo", "wb") as o: o.write(r.read())
obo = open(f"{D}/go-basic.obo", encoding="utf8").read()
data_version = re.search(r"^data-version: (.*)$", obo, re.M).group(1)
if data_version != "releases/2026-07-26":
    print(f"WARNING: go-basic.obo is {data_version}; the committed tables were built from releases/2026-07-26")
name, ns, parents, obsolete = {}, {}, collections.defaultdict(set), set()
for blk in obo.split("\n[Term]\n")[1:]:
    gid = re.search(r"^id: (GO:\d+)", blk, re.M).group(1)
    name[gid] = re.search(r"^name: (.*)$", blk, re.M).group(1)
    ns[gid] = re.search(r"^namespace: (.*)$", blk, re.M).group(1)
    if re.search(r"^is_obsolete: true", blk, re.M): obsolete.add(gid)
    for m in re.finditer(r"^is_a: (GO:\d+)", blk, re.M): parents[gid].add(m.group(1))
    for m in re.finditer(r"^relationship: part_of (GO:\d+)", blk, re.M): parents[gid].add(m.group(1))
anc_cache = {}
def ancestors(g):
    if g in anc_cache: return anc_cache[g]
    out, stack = set(), list(parents.get(g, ()))
    while stack:
        p = stack.pop()
        if p in out: continue
        out.add(p); stack.extend(parents.get(p, ()))
    anc_cache[g] = out; return out
ASPECT = {"P": ("biological_process", "GO:BP"), "F": ("molecular_function", "GO:MF"), "C": ("cellular_component", "GO:CC")}
gene_terms = {k: collections.defaultdict(set) for k in ASPECT}
stats = collections.Counter(); gaf_date = gaf_go = ""
with gzip.open(f"{D}/goa_worm.gaf.gz", "rt", encoding="utf8") as fh:
    for line in fh:
        if line.startswith("!"):
            if "date-generated" in line: gaf_date = line.split(":", 1)[1].strip()
            if "go-version" in line: gaf_go = line.split(":", 1)[1].strip()
            continue
        f = line.rstrip("\n").split("\t")
        asp = f[8]
        if asp not in ASPECT: continue
        stats[asp + "_rows"] += 1
        if "NOT" in f[3].split("|"): stats[asp + "_not"] += 1; continue
        gid = f[4]
        if gid not in name: stats[asp + "_missing"] += 1; continue
        if gid in obsolete: stats[asp + "_obsolete"] += 1; continue
        syms = [f[2]] + f[10].split("|")
        seqs = {re.sub(r"^CELE_", "", s) for s in syms if re.match(r"^(CELE_)?[A-Z0-9]+\.[0-9]+[a-z]?$", s)} or {f[2]}
        nsname = ASPECT[asp][0]
        terms = {gid} | {a for a in ancestors(gid) if ns.get(a) == nsname and a not in obsolete}
        for s in seqs: gene_terms[asp][s] |= terms
rows, names = [], []
for asp, (nsname, src) in ASPECT.items():
    t2g = collections.defaultdict(set)
    for g, ts in gene_terms[asp].items():
        for t in ts: t2g[t].add(g)
    for t in sorted(t2g):
        names.append((t, name[t], src))
        for g in sorted(t2g[t]): rows.append((t, g, src))
    stats[src + "_genes"] = len(gene_terms[asp]); stats[src + "_terms"] = len(t2g)
# KEGG
kn = {r["from"]: r["to"] for r in csv.DictReader(open(f"{K}/kegg_cel_pathway_names.csv"))}
kt = collections.defaultdict(set)
for r in csv.DictReader(open(f"{K}/kegg_cel_pathway_to_gene.csv")):
    kt[r["from"]].add(re.sub(r"^CELE_", "", r["to"]))
for t in sorted(kt):
    nm = re.sub(r" - Caenorhabditis elegans \(nematode\)$", "", kn.get(t, t))
    names.append((t, nm, "KEGG"))
    for g in sorted(kt[t]): rows.append((t, g, "KEGG"))
stats["KEGG_terms"] = len(kt); stats["KEGG_genes"] = len({g for s in kt.values() for g in s})
with gzip.open(f"{D}/term2gene_all.tsv.gz", "wt") as o:
    o.write("term\tgene\tsource\n"); o.writelines(f"{a}\t{b}\t{c}\n" for a, b, c in rows)
with open(f"{D}/term2name_all.tsv", "w") as o:
    o.write("term\tname\tsource\n"); o.writelines(f"{a}\t{b}\t{c}\n" for a, b, c in names)
# TFLink TF -> target sets
tf_file = f"{K}/RNAseq_to_TF_Targets.csv" if os.path.exists(f"{K}/RNAseq_to_TF_Targets.csv") else f"{K}/RNAseq_to_TF_Targets.csv.gz"
tfl = pd.read_csv(tf_file, usecols=["Gene", "Name.TF"], low_memory=False).dropna()
tfl["term"] = tfl["Name.TF"].astype(str).str.strip().replace({"1-Jun": "jun-1"})
tfl["gene"] = tfl["Gene"].astype(str).str.strip()
tfl = tfl[tfl.term != ""][["term", "gene"]].drop_duplicates().sort_values(["term", "gene"])
tfl.to_csv(f"{D}/tf_term2gene.tsv", sep="\t", index=False)
stats["TF_terms"] = tfl.term.nunique(); stats["TF_genes"] = tfl.gene.nunique()
prov = [f"built {datetime.date.today()}",
        f"GO ontology: go-basic.obo data-version {data_version} (is_a + part_of propagation within aspect)",
        f"GO annotations: goa_worm.gaf.gz (EBI GOA C. elegans) date-generated {gaf_date}; go-version {gaf_go}",
        "KEGG: repo data/reference/kegg_cel_pathway_to_gene.csv / kegg_cel_pathway_names.csv (clusterProfiler::download_KEGG('cel'))",
        *[f"{k}: {v}" for k, v in sorted(stats.items())]]
open(f"{D}/annotation_provenance.txt", "w").write("\n".join(prov) + "\n"); print("\n".join(prov))
