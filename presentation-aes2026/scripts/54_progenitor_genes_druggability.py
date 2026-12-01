"""Genes near fine-mapped neutrophil-count variants that lie in progenitor-only chromatin, with drug-gene interactions."""
import pandas as pd, numpy as np, pathlib
ROOT = pathlib.Path("/path/to/project"); W = pathlib.Path("/path/to/scratch/finemap53"); OUT = ROOT / "outputs/immune_prs"; DG = pathlib.Path("/path/to/reference/dgidb_2026-11-26")
log = open(OUT / "54_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
f = pd.read_csv("/path/to/reference/finemap/vuckovic2020/CS.ukid.ukbb_v2.PP0.001.bed.gz", sep="\t"); f = f[f.trait == "neut"].sort_values("PP", ascending=False).drop_duplicates("UKID"); f["chr"] = f.chr.astype(str); f = f[f.chr.isin([str(i) for i in range(1, 23)])]; f = f[~((f.chr == "6") & (f.start >= 25e6) & (f.start <= 34e6))]
ip = set(open(W / "in_PROG.txt").read().split()); inn = set(open(W / "in_NEUT.txt").read().split()); v = f[f.UKID.isin(ip) & ~f.UKID.isin(inn)].copy(); L(f"=== 54: progenitor-only fine-mapped variants {len(v)}; summed PP {v.PP.sum():.1f}; with PP > 0.5: {(v.PP > .5).sum()}; > 0.1: {(v.PP > .1).sum()}")
vt = pd.read_csv(W / "variants.tsv", sep="\t"); bmap = dict(zip(vt.UKID, np.where(True, vt.beta, 0))); eamap = dict(zip(vt.UKID, vt.ea))
g = pd.read_csv("/path/to/reference/magma/NCBI37.3/NCBI37.3.gene.loc", sep="\t", header=None, names=["entrez", "chr", "start", "stop", "strand", "symbol"], dtype={"chr": str}); gid = pd.read_csv(ROOT / "outputs/magma_gge/setup/gene_id_table.tsv", sep="\t", dtype={"entrez": str}); pc = set(gid[gid.protein_coding == True].entrez); g = g[g.entrez.astype(str).isin(pc) & g.chr.isin([str(i) for i in range(1, 23)])].copy()
g["ws"] = np.where(g.strand == "+", g.start - 35000, g.start - 10000); g["we"] = np.where(g.strand == "+", g.stop + 10000, g.stop + 35000); rows = []
for c, vv in v.groupby("chr"):
    gg = g[g.chr == c]; s_, e_, ws, we = gg.start.values, gg.stop.values, gg.ws.values, gg.we.values; sym = gg.symbol.values
    for r in vv.itertuples():
        d = np.where(r.start < s_, s_ - r.start, np.where(r.start > e_, r.start - e_, 0)); near = sym[d.argmin()]; inw = sym[(r.start >= ws) & (r.start <= we)]
        for s2 in set(inw) | {near}: rows.append(dict(gene=s2, UKID=r.UKID, rsid=r.rsid, chr=c, pos19=r.start, PP=r.PP, window=s2 in inw, nearest=s2 == near, dist_kb=round(d[sym == s2].min() / 1000, 1), beta=bmap.get(r.UKID, np.nan), ea=eamap.get(r.UKID, "")))
m = pd.DataFrame(rows); top = m.sort_values("PP", ascending=False).drop_duplicates("gene").set_index("gene")
G_ = m.groupby("gene").agg(chr=("chr", "first"), n_variants=("UKID", "nunique"), PP_sum=("PP", "sum"), PP_nearest=("PP", lambda x: 0.0), any_window=("window", "max")).reset_index(); G_["PP_nearest"] = G_.gene.map(m[m.nearest].groupby("gene").PP.sum()).fillna(0.0)
G_["top_variant"] = G_.gene.map(top.rsid); G_["top_PP"] = G_.gene.map(top.PP); G_["top_dist_kb"] = G_.gene.map(top.dist_kb); G_["top_effect"] = G_.gene.map(lambda x: ("raises count" if top.beta[x] > 0 else "lowers count") + f" ({top.ea[x]})" if pd.notna(top.beta[x]) else "not in genotype set")
it = pd.read_csv(DG / "interactions.tsv", sep="\t", dtype=str); it = it[it.gene_name.notna() & it.drug_name.notna()]; it["score"] = pd.to_numeric(it.interaction_score, errors="coerce"); ap = it[it.approved.str.upper() == "TRUE"]
nd = it.groupby("gene_name").drug_name.nunique(); na = ap.groupby("gene_name").drug_name.nunique(); topd = ap.sort_values("score", ascending=False).drop_duplicates(["gene_name", "drug_name"]).groupby("gene_name").drug_name.apply(lambda x: "; ".join(list(x)[:5])); ty = ap[ap.interaction_type.notna() & (ap.interaction_type != "NULL")].groupby("gene_name").interaction_type.apply(lambda x: "; ".join(sorted(set(x))[:4]))
ca = pd.read_csv(DG / "categories.tsv", sep="\t", dtype=str); ca.columns = ["gene", "category", "src", "ver"]; cat = ca.groupby("gene").category.apply(lambda x: "; ".join(sorted(set(x))[:5]))
G_["dgidb_drugs_any"] = G_.gene.map(nd).fillna(0).astype(int); G_["dgidb_drugs_approved"] = G_.gene.map(na).fillna(0).astype(int); G_["approved_examples"] = G_.gene.map(topd).fillna(""); G_["interaction_types"] = G_.gene.map(ty).fillna(""); G_["categories"] = G_.gene.map(cat).fillna("")
G_ = G_.sort_values("PP_sum", ascending=False); G_.round(3).to_csv(OUT / "54_progenitor_genes.csv", index=False)
L(f"genes with at least one progenitor-only fine-mapped variant in the window or as nearest gene: {len(G_)}; with summed PP >= 0.5: {(G_.PP_sum >= .5).sum()}; >= 0.1: {(G_.PP_sum >= .1).sum()}; with an approved-drug interaction in DGIdb: {(G_.dgidb_drugs_approved > 0).sum()}")
pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 70); pd.set_option("display.max_rows", 200)
L("\n-- genes with summed PP >= 0.25, ranked (all)"); L(G_[G_.PP_sum >= .25][["gene", "chr", "n_variants", "PP_sum", "PP_nearest", "top_variant", "top_PP", "top_dist_kb", "top_effect", "dgidb_drugs_approved"]].round(2).to_string(index=False))
L("\n-- of those, genes with an approved-drug interaction (DGIdb)"); L(G_[(G_.PP_sum >= .25) & (G_.dgidb_drugs_approved > 0)][["gene", "PP_sum", "top_effect", "dgidb_drugs_approved", "approved_examples", "interaction_types"]].round(2).to_string(index=False))
log.close()
