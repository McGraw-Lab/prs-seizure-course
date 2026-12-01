"""Per-SNP AlphaGenome effect measures for the neutrophil-count PRS universe."""
import glob, pathlib, numpy as np, pandas as pd
G = pathlib.Path("/path/to/project/genetic_data/derived/immune_prs/alphagenome"); out = open("/path/to/project/outputs/immune_prs/38b_effects_summary.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
CELLS = {"neutrophil": "neut", "common myeloid progenitor, CD34-positive": "cmp", "CD14-positive monocyte": "mono", "B cell": "bcell", "CD4-positive, alpha-beta T cell": "cd4", "K562": "k562", "hepatocyte": "hep"}
MARKS = ["H3K27ac", "H3K4me1", "H3K4me3"]; parts = []
files = sorted(glob.glob(str(G / "chunks/chunk_*.parquet"))); L(f"=== 38b: {len(files)} chunk files")
for f in files:
    d = pd.read_parquet(f); d["aq"] = d.quantile_score.abs(); res = {}
    h = d[(d.output_type == "CHIP_HISTONE") & d.biosample_name.isin(CELLS)].copy(); h["mark"] = h.track.str.split("|").str[-1]; h = h[h.mark.isin(MARKS)]; h["cell"] = h.biosample_name.map(CELLS)
    for c, x in h.groupby("cell"): res[f"E_hist_{c}"] = x.groupby("snp_idx").aq.max()
    hn = h[h.cell.isin(["neut", "cmp"])]
    for (c, m), x in hn.groupby(["cell", "mark"]): res[f"q_{m}_{c}"] = x.groupby("snp_idx").quantile_score.first(); res[f"raw_{m}_{c}"] = x.groupby("snp_idx").raw_score.first()
    cg = d[d.output_type == "CAGE"]
    for b, nm in [("neutrophil", "neut"), ("myelocyte", "myelo")]: res[f"E_cage_{nm}"] = cg[cg.biosample_name == b].groupby("snp_idx").aq.max()
    dn = d[d.output_type == "DNASE"]
    for b, nm in [("common myeloid progenitor, CD34-positive", "cmp"), ("hematopoietic multipotent progenitor cell", "mpp"), ("CD14-positive monocyte", "mono"), ("HL-60", "hl60")]: res[f"E_dnase_{nm}"] = dn[dn.biosample_name == b].groupby("snp_idx").aq.max()
    a = d[d.output_type.str.startswith("ALLMAX_")]
    for ot, x in a.groupby("output_type"): res[ot] = x.groupby("snp_idx").quantile_score.max()
    parts.append(pd.DataFrame(res))
E = pd.concat(parts).reset_index().rename(columns={"index": "snp_idx"}); u = pd.read_csv(G / "universe.tsv", sep="\t"); E = u.merge(E, on="snp_idx", how="inner")
E["E_all_neut"] = E[["E_hist_neut", "E_cage_neut"]].max(axis=1); E["E_all_prog"] = E[["E_hist_cmp", "E_dnase_cmp", "E_dnase_mpp"]].max(axis=1); E["E_hist_lymph"] = E[["E_hist_bcell", "E_hist_cd4"]].max(axis=1)
E["E_generic"] = E[[c for c in E.columns if c in ("ALLMAX_CHIP_HISTONE", "ALLMAX_DNASE", "ALLMAX_CAGE")]].max(axis=1)
E.to_csv(G / "snp_effects.tsv", sep="\t", index=False); L(f"universe {len(u)}; scored {len(E)}; missing any matched-assay measure: {int(E[[c for c in E.columns if c.startswith('E_hist_')]].isna().any(axis=1).sum())}")
ec = [c for c in E.columns if c.startswith("E_")]; L("\nquantiles of the effect measures (max |quantile score|):"); L(E[ec].quantile([.1, .25, .5, .75, .9, .99]).round(3).T.to_string())
L("\nSpearman correlation between cell types (matched-assay effect):"); L(E[[c for c in ec if c.startswith("E_hist_")]].corr(method="spearman").round(2).to_string())
t = lambda c: E[c] >= E[c].quantile(.75); L("\ntop-quartile activity, neutrophil x CMP (matched assays):"); L(pd.crosstab(t("E_hist_neut").map({True: "neut active", False: "neut not"}), t("E_hist_cmp").map({True: "CMP active", False: "CMP not"})).to_string())
out.close()
