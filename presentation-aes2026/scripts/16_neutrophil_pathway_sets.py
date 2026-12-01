"""Gene-set partition of the neutrophil-count LDpred2-auto PRS ('pathway PRS' for the 09/13 lead)."""
import json, pathlib, pickle, gzip, re
import numpy as np, pandas as pd
ROOT = pathlib.Path("/path/to/project"); G = ROOT / "genetic_data"; DER = G / "derived/immune_prs"; OUT = ROOT / "outputs/immune_prs"; PW = DER / "pathway"; PW.mkdir(exist_ok=True)
log = open(OUT / "16_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
MHC = ("6", 28510120, 33480577); UP, DOWN = 35000, 10000
L("=== 16: neutrophil-count PRS gene-set partition: sets, windows, SNP assignment ===")
# --- SNPs carrying weights, with GRCh38 positions from the target BIM (BIM row index kept for the genotype FBM in 16b)
bim = pd.read_csv(DER / "target/target_hm3plus.bim", sep="\t", header=None, names=["chr", "rsid", "cm", "pos", "a1", "a2"], dtype={"chr": str}); bim["bim_idx"] = np.arange(len(bim)) + 1
w = pd.read_csv(DER / "weights/neutrophil_count.ldpred2_auto.txt", sep="\t"); snps = bim.merge(w, on="rsid", suffixes=("_bim", "_w")); snps = snps.sort_values("bim_idx").reset_index(drop=True); snps["snp_idx"] = np.arange(len(snps))
snps["mhc"] = (snps.chr == MHC[0]) & (snps.pos >= MHC[1]) & (snps.pos <= MHC[2])
L(f"weight SNPs {len(w)}; in target BIM {len(snps)}; in extended MHC {int(snps.mhc.sum())}")
snps[["snp_idx", "bim_idx", "rsid", "chr", "pos", "a1_bim", "a2", "a0", "a1_w", "beta", "mhc"]].to_csv(PW / "weight_snps.tsv", sep="\t", index=False)
# --- genes: protein-coding, GRCh38 windows
gid = pd.read_csv(ROOT / "outputs/magma_gge/setup/gene_id_table.tsv", sep="\t", dtype={"entrez": str}); gid = gid[gid.protein_coding == True]
loc = pd.read_csv("/path/to/reference/magma/NCBI38/NCBI38.gene.loc", sep="\t", header=None, names=["entrez", "chr", "start", "stop", "strand", "symbol"], dtype={"entrez": str, "chr": str})
loc = loc[loc.entrez.isin(gid.entrez) & loc.chr.isin([str(i) for i in range(1, 23)])].copy(); loc["lo"] = np.where(loc.strand == "+", loc.start - UP, loc.start - DOWN); loc["hi"] = np.where(loc.strand == "+", loc.stop + DOWN, loc.stop + UP)
loc["in_mhc"] = (loc.chr == MHC[0]) & (loc.stop >= MHC[1]) & (loc.start <= MHC[2]); e2s = dict(zip(loc.entrez, loc.symbol)); s2e = dict(zip(loc.symbol, loc.entrez))
gene_snps = {}
for ch, gl in loc.groupby("chr"):
    sc = snps[(snps.chr == ch) & (~snps.mhc)]; pos = sc.pos.values; idx = sc.snp_idx.values
    for r in gl.itertuples():
        a, b = np.searchsorted(pos, r.lo, "left"), np.searchsorted(pos, r.hi, "right")
        if b > a: gene_snps[r.entrez] = idx[a:b]
L(f"protein-coding autosomal genes {len(loc)}; with >= 1 weighted non-MHC SNP in the 35/10 kb window {len(gene_snps)} (universe for gene-matched random sets)")
# --- sets
m5 = pickle.load(open("/path/to/reference/derived_magma/stage2_corrected/m5_sets.pkl", "rb")); ge = m5["gene_entrez"]
def m5set(t): return sorted({str(int(ge[g])) for g in m5["sets"][t]["genes"]})
curated = {
  "Innate_275": "IL1A IL1B IL1R1 IL1R2 IL1RN IL1RAP IL18 IL18R1 IL18RAP IL33 IL1RL1 TNF TNFRSF1A TNFRSF1B IL6 IL6R IL6ST LIF OSM NLRP3 PYCARD CASP1 NLRP1 NLRC4 AIM2 TLR2 TLR4 MYD88 IRAK1 IRAK4 TRAF6 NFKB1 NFKB2 RELA RELB NFKBIA IKBKB CHUK HMGB1 S100B CCL2 CXCL8 IL10 TGFB1 PTGS2 NOS2".split(),
  "MicrogliaComplement_275": "C1QA C1QB C1QC C1R C1S C2 C3 C4A C4B C5 C3AR1 C5AR1 CR1 CR2 ITGAM ITGB2 CFH CFB CFD CD55 CD59 CD46 CSMD1 TREM2 TYROBP CX3CR1 CX3CL1 P2RY12 CSF1R CSF1 IL34 AIF1 TMEM119 SALL1 HEXB GPR34 SPI1 IRF8 CD68 CD33".split(),
  "BBB_275": "CLDN5 OCLN TJP1 TJP2 CDH5 PECAM1 ICAM1 VCAM1 SELE SELP SELL ITGAL ITGA4 MMP2 MMP9 TIMP1 VEGFA KDR FLT1 ANGPT1 ANGPT2 TEK PDGFRB PLVAP ABCB1 SLC2A1 AQP4 MFSD2A CXCL12 CXCR4 CCR2".split()}
PRIMARY = [("Granulopoiesis", "GOBP_MYELOID_LEUKOCYTE_DIFFERENTIATION"), ("NeutrophilMigration", "GOBP_NEUTROPHIL_MIGRATION"), ("NeutrophilDegranulation", "REACTOME_NEUTROPHIL_DEGRANULATION"),
           ("IL1_Inflammasome", "REACTOME_INTERLEUKIN_1_FAMILY_SIGNALING"), ("TLR_cascades", "REACTOME_TOLL_LIKE_RECEPTOR_CASCADES"), ("Complement", "REACTOME_COMPLEMENT_CASCADE"),
           ("LeukocyteTransendothelial", "KEGG_LEUKOCYTE_TRANSENDOTHELIAL_MIGRATION"), ("ROS_biosynthesis", "GOBP_REACTIVE_OXYGEN_SPECIES_BIOSYNTHETIC_PROCESS"), ("MicrogliaComplement_275", None)]
SECONDARY = [("Innate_275", None), ("BBB_275", None), ("HSC_differentiation", "GOBP_HEMATOPOIETIC_STEM_CELL_DIFFERENTIATION"), ("GranulocyteChemotaxis", "GOBP_GRANULOCYTE_CHEMOTAXIS"), ("IL6_production", "GOBP_INTERLEUKIN_6_PRODUCTION"), ("TNF_signaling", "REACTOME_TNF_SIGNALING")]
sets, rows, grows = {}, [], []
for nm, src in PRIMARY + SECONDARY:
    ents = m5set(src) if src else [s2e[s] for s in curated[nm] if s in s2e]; ents = [e for e in ents if e in e2s]; kept = [e for e in ents if not loc.set_index("entrez").in_mhc.get(e, False)]
    with_snps = [e for e in kept if e in gene_snps]; idx = np.unique(np.concatenate([gene_snps[e] for e in with_snps])) if with_snps else np.array([], int); sets[nm] = idx
    rows.append(dict(set=nm, family="primary" if (nm, src) in PRIMARY else "secondary", source=src or "275 curated", genes_protein_coding=len(ents), genes_dropped_mhc=len(ents) - len(kept), genes_with_snps=len(with_snps), n_snps=len(idx)))
    for e in kept: grows.append(dict(set=nm, entrez=e, symbol=e2s[e], n_snps=len(gene_snps.get(e, []))))
    L(f"  {nm:28s} {rows[-1]['family']:9s} genes {len(ents):4d} (MHC-dropped {len(ents) - len(kept):2d}, with SNPs {len(with_snps):4d})  SNPs {len(idx):6d}")
# --- tissue partition from GTEx v8 median TPM: brain-expressed (median TPM >= 1 in any brain tissue) vs blood-only (whole blood >= 1, no brain tissue >= 1)
g = pd.read_csv("/path/to/reference/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz", sep="\t", skiprows=2); g["ens"] = g.Name.str.split(".").str[0]
brain_cols = [c for c in g.columns if c.startswith("Brain")]; g["brain"] = g[brain_cols].max(axis=1) >= 1; g["blood"] = g["Whole Blood"] >= 1
ens2e = dict(zip(gid.ensembl, gid.entrez)); brain_e = {ens2e[e] for e in g[g.brain].ens if e in ens2e}; bloodonly_e = {ens2e[e] for e in g[g.blood & ~g.brain].ens if e in ens2e}
for nm, es in [("Tissue_brainExpressed", brain_e), ("Tissue_bloodOnly", bloodonly_e)]:
    ws = [e for e in es if e in gene_snps]; idx = np.unique(np.concatenate([gene_snps[e] for e in ws])); sets[nm] = idx; rows.append(dict(set=nm, family="tissue", source="GTEx v8 median TPM", genes_protein_coding=len(es), genes_dropped_mhc=0, genes_with_snps=len(ws), n_snps=len(idx))); L(f"  {nm:28s} tissue    genes {len(es):5d} with SNPs {len(ws):5d}  SNPs {len(idx):6d}")
sets["MHC_block"] = snps.snp_idx[snps.mhc].values; rows.append(dict(set="MHC_block", family="block", source="chr6:28.5-33.5 Mb GRCh38", genes_protein_coding=0, genes_dropped_mhc=0, genes_with_snps=0, n_snps=len(sets["MHC_block"])))
allgenic = np.unique(np.concatenate(list(gene_snps.values()))); L(f"genic non-MHC SNPs (any protein-coding window) {len(allgenic)} of {len(snps)}")
pd.DataFrame(rows).to_csv(OUT / "16_sets_summary.tsv", sep="\t", index=False); pd.DataFrame(grows).to_csv(OUT / "16_sets_genes.tsv", sep="\t", index=False)
json.dump({k: [int(i) for i in v] for k, v in sets.items()}, open(PW / "neutrophil_set_snps.json", "w"))
pickle.dump({"gene_snps": {k: v.astype(np.int32) for k, v in gene_snps.items()}, "universe": sorted(gene_snps), "n_snps": len(snps)}, open(PW / "gene_snp_index.pkl", "wb")); L("done")
