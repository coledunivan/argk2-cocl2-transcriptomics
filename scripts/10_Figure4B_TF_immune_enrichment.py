#!/usr/bin/env python3
"""
10_Figure4B_TF_immune_enrichment.py
Figure 4B: immune-gene enrichment of TFLink TF target sets against an occupancy-matched null.
Immune genes: GO immune system process and defense response, with descendants.
Null: exact, stratified by promoter occupancy (number of TFs targeting a gene).
Input:  TFLink v1.0 and WormBase WS298, downloaded into --cache; GO terms from QuickGO
Output: outputs/figures/Figure4/Figure4B/
Run:    python scripts/10_Figure4B_TF_immune_enrichment.py
"""
import argparse, csv, gzip, io, os, sys, collections
import numpy as np, pandas as pd, requests
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

# config
WS = "https://ftp.ebi.ac.uk/pub/databases/wormbase/releases/WS298/species/c_elegans/PRJNA13758"
URLS = {
    "tflink": "https://cdn.netbiol.org/tflink/download_files/"
              "TFLink_Caenorhabditis_elegans_interactions_All_simpleFormat_v1.0.tsv",
    "xrefs":  f"{WS}/annotation/c_elegans.PRJNA13758.WS298.xrefs.txt.gz",
    "geneids": f"{WS}/annotation/c_elegans.PRJNA13758.WS298.geneIDs.txt.gz",
    "gaf":    f"{WS}/annotation/c_elegans.PRJNA13758.WS298.gene_association.wb.gz",
}
QUICKGO = "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/{}/descendants"
IMMUNE_ROOTS = ["GO:0002376",  # immune system process
                "GO:0006952"]  # defense response
MIN_TARGETS = 50
N_STRATA    = 10  # occupancy strata
ALPHA       = 0.05  # BH-adjusted significance threshold
FOCAL, GREY = "#1f4e79", "#8c8c8c"

# helpers
def _intact(path):
    """True if `path` exists, is non-empty, and (if gzipped) decompresses cleanly."""
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return False
    if not path.endswith(".gz"):
        return True
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(1 << 22):
                pass
        return True
    except (OSError, EOFError, gzip.BadGzipFile):
        return False

def fetch(key, cache, attempts=3):
    """Download a source file once into `cache` and return its local path."""
    os.makedirs(cache, exist_ok=True)
    path = os.path.join(cache, os.path.basename(URLS[key]))
    if _intact(path):
        return path
    if os.path.exists(path):
        print(f"  cached {os.path.basename(path)} is incomplete - re-downloading", flush=True)
        os.remove(path)
    part = path + ".part"
    for attempt in range(1, attempts + 1):
        try:
            with requests.get(URLS[key], stream=True, timeout=1800) as r:
                r.raise_for_status()
                expected = int(r.headers.get("Content-Length") or 0)
                with open(part, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
            got = os.path.getsize(part)
            if expected and got != expected:
                raise IOError(f"size mismatch: got {got:,} of {expected:,} bytes")
            os.replace(part, path)
            if not _intact(path):
                os.remove(path)
                raise IOError("downloaded file failed its integrity check")
            return path
        except Exception as exc:
            if os.path.exists(part):
                os.remove(part)
            if attempt == attempts:
                raise RuntimeError(
                    f"could not download {URLS[key]} after {attempts} attempts: {exc}"
                ) from exc
            print(f"  attempt {attempt} for {os.path.basename(path)} failed ({exc}); retrying",
                  flush=True)
    return path

def load_gene_table(path):
    """WS298 geneIDs: taxon, WBGene, CGC symbol, sequence name, status, biotype."""
    genes = {}
    with gzip.open(path, "rt") as fh:
        for row in csv.reader(fh):
            if len(row) >= 6:
                genes[row[1]] = dict(symbol=row[2], seqname=row[3],
                                     status=row[4], biotype=row[5])
    return genes

def load_uniprot_map(path):
    """WS298 xrefs: col 2 = WBGene, col 9 = UniProt accession."""
    up2wb = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("//"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 9 and p[8] not in (".", ""):
                up2wb[p[8]] = p[1]
    return up2wb

def immune_go_terms():
    """Immune/defence GO terms = roots plus is_a / part_of descendants (QuickGO)."""
    r = requests.get(QUICKGO.format(",".join(IMMUNE_ROOTS)),
                     params={"relations": "is_a,part_of"},
                     headers={"Accept": "application/json"}, timeout=120)
    r.raise_for_status()
    terms = set()
    for res in r.json()["results"]:
        terms.add(res["id"])
        terms.update(res.get("descendants") or [])
    return terms

def strat_test(target_idx, stratum_of, stratum_n, stratum_immune, is_immune):
    """Exact occupancy-matched test."""
    obs = int(is_immune[target_idx].sum())
    counts = collections.Counter(stratum_of[target_idx])
    dist, expected = np.array([1.0]), 0.0
    for d, k_d in counts.items():
        n_d, m_d = stratum_n[d], stratum_immune[d]
        support = np.arange(0, min(m_d, k_d) + 1)
        dist = np.convolve(dist, hypergeom.pmf(support, n_d, m_d, k_d))
        expected += k_d * m_d / n_d
    p = float(dist[obs:].sum()) if obs < len(dist) else 0.0
    return obs, expected, p

# main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="outputs/figures/Figure4/Figure4B")
    ap.add_argument("--cache", default="data/reference/tflink_cache", help="where source downloads are kept (not committed)")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    out = lambda n: os.path.join(args.outdir, n)

    # sources
    print("fetching sources ...", flush=True)
    tfl = pd.read_csv(fetch("tflink", args.cache), sep="\t", low_memory=False)
    genes  = load_gene_table(fetch("geneids", args.cache))
    up2wb  = load_uniprot_map(fetch("xrefs", args.cache))
    gaf_path = fetch("gaf", args.cache)
    print(f"  TFLink: {len(tfl):,} interactions, {tfl['Name.TF'].nunique()} factors")

    # map targets to WBGene
    sym = {(v["symbol"] or "").lower(): k for k, v in genes.items() if v["symbol"]}
    seq = {(v["seqname"] or "").lower(): k for k, v in genes.items() if v["seqname"]}
    def to_wb(uniprot, name):
        g = up2wb.get(uniprot)
        if g is None:
            k = str(name).lower()
            g = sym.get(k) or seq.get(k)
        return g
    live_pc = {g for g, v in genes.items()
               if v["status"] == "Live" and v["biotype"] == "protein_coding_gene"}

    edges = set()
    for tf, up, nm in zip(tfl["Name.TF"].astype(str),
                          tfl["UniprotID.Target"].astype(str),
                          tfl["Name.Target"].astype(str)):
        if tf == "-":
            continue
        g = to_wb(up, nm)
        if g in live_pc:
            edges.add((tf, g))
    edges = pd.DataFrame(sorted(edges), columns=["TF", "wbgene"])
    universe = sorted(set(edges.wbgene))
    print(f"  mapped {len(edges):,} TF-gene edges over {len(universe):,} genes")

    # immune gene set
    terms = immune_go_terms()
    ann, ev = collections.defaultdict(set), collections.defaultdict(set)
    with gzip.open(gaf_path, "rt") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10 or "NOT" in p[3]:
                continue
            if p[4] in terms:
                ann[p[1]].add(p[4]); ev[p[1]].add(p[6])
    immune = set(ann)
    print(f"  immune/defence GO terms: {len(terms)}; annotated genes: {len(immune)}")

    # occupancy strata
    occ = edges.groupby("wbgene").TF.nunique()
    occ = occ.reindex(universe).fillna(0).astype(int)
    stratum = pd.qcut(occ, N_STRATA, labels=False, duplicates="drop")
    pos = {g: i for i, g in enumerate(universe)}
    stratum_of = stratum.values
    is_immune  = np.array([g in immune for g in universe])
    stratum_n      = {d: int((stratum_of == d).sum()) for d in np.unique(stratum_of)}
    stratum_immune = {d: int(is_immune[stratum_of == d].sum()) for d in stratum_n}
    n_imm = int(is_immune.sum())
    print(f"  universe {len(universe):,} genes; immune in universe {n_imm}; "
          f"{len(stratum_n)} occupancy strata")

    # test every factor
    rows = []
    for tf, sub in edges.groupby("TF"):
        idx = np.array([pos[g] for g in sub.wbgene])
        if len(idx) < MIN_TARGETS:
            continue
        obs, expected, p = strat_test(idx, stratum_of, stratum_n, stratum_immune, is_immune)
        rows.append(dict(TF=tf, n_targets=len(idx), k_immune=obs,
                         expected=expected, fold=obs / expected if expected else np.nan,
                         p=p))
    res = pd.DataFrame(rows)
    res["q"] = multipletests(res.p, method="fdr_bh")[1]
    res["significant"] = (res.q < ALPHA) & (res.fold > 1)
    res["low_support_k_lt_10"] = res.k_immune < 10
    res = res.sort_values("p").reset_index(drop=True)
    print(f"  tested {len(res)} factors; {int(res.significant.sum())} significant "
          f"(BH q < {ALPHA} and fold > 1)")

    # write tables
    edges.to_csv(out("tf_gene_edges.csv.gz"), index=False, compression="gzip")
    pd.DataFrame([dict(wbgene=g, symbol=genes[g]["symbol"],
                       sequence_name=genes[g]["seqname"],
                       immune_GO=";".join(sorted(ann[g])),
                       evidence=";".join(sorted(ev[g])),
                       in_universe=g in pos)
                  for g in sorted(immune)]).to_csv(out("immune_gene_set.csv"), index=False)
    pd.DataFrame(dict(wbgene=universe, occupancy=occ.values,
                      stratum=stratum_of,
                      immune=is_immune)).to_csv(out("gene_occupancy.csv"), index=False)
    res.to_csv(out("enrichment_results.csv"), index=False)

    # figure
    mpl.rcParams.update({"figure.dpi": 150, "savefig.dpi": 300,
                         "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    sig, nonsig = res[res.significant], res[~res.significant]
    fig, ax = plt.subplots(figsize=(7.0, 4.4))
    ax.axhline(1.0, color=GREY, lw=0.9, ls=":")
    ax.scatter(nonsig.n_targets, nonsig.fold, s=13, facecolor="none",
               edgecolor=GREY, lw=0.6, zorder=1)
    ax.scatter(sig.n_targets, sig.fold, s=36, color=FOCAL, zorder=3,
               label=f"BH q < {ALPHA} and fold > 1")
    crowd = sig[sig.n_targets >= 2200].sort_values("fold", ascending=False).reset_index(drop=True)
    loose = sig[sig.n_targets < 2200].sort_values("n_targets")
    for i, r in crowd.iterrows():
        ax.annotate(r.TF, (r.n_targets, r.fold), xytext=(11500, np.linspace(1.75, 0.85, len(crowd))[i]),
                    textcoords="data", ha="left", va="center", color=FOCAL, fontsize=6.4, zorder=4,
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=FOCAL, shrinkA=0, shrinkB=3))
    for i, (_, r) in enumerate(loose.iterrows()):
        ax.annotate(r.TF, (r.n_targets, r.fold), textcoords="offset points",
                    xytext=(0, 10 if i % 2 == 0 else -14), ha="center", color=FOCAL,
                    fontsize=6.4, zorder=4,
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=FOCAL, shrinkA=0, shrinkB=2))
    ax.set_xscale("log"); ax.set_xlim(38, 42000)
    ax.set_xlabel("TFLink target-set size (genes)")
    ax.set_ylabel("immune-gene fold enrichment (occupancy-matched)")
    ax.set_title(f"{int(res.significant.sum())} of {len(res)} "
                 r"$\it{C.\ elegans}$" + " transcription factors are enriched\n"
                 "for immune-annotated genes after matching on promoter occupancy")
    ax.legend(frameon=False, loc="lower right", fontsize=7)
    fig.tight_layout()
    fig.savefig(out("immune_enrichment.pdf"))
    fig.savefig(out("immune_enrichment.png"))
    print("wrote outputs to", args.outdir)

if __name__ == "__main__":
    main()
