"""Sharper partitions of the neutrophil-count PRS."""
import json, pathlib, pickle, numpy as np, pandas as pd
ROOT = pathlib.Path("/path/to/project"); G = ROOT / "genetic_data"; DER = G / "derived/immune_prs"; OUT = ROOT / "outputs/immune_prs"; PW = DER / "pathway"
log = open(OUT / "17b_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
L("=== 17b: sharper sets for the neutrophil PRS partition ===")
gi = pickle.load(open(PW / "gene_snp_index.pkl", "rb")); gene_snps = gi["gene_snps"]; snps = pd.read_csv(PW / "weight_snps.tsv", sep="\t", dtype={"chr": str}); n_snps = len(snps)
gid = pd.read_csv(ROOT / "outputs/magma_gge/setup/gene_id_table.tsv", sep="\t", dtype={"entrez": str}); gid = gid[gid.protein_coding == True]; ens2e = dict(zip(gid.ensembl, gid.entrez)); sym2e = dict(zip(gid.symbol, gid.entrez)); e2s = dict(zip(gid.entrez, gid.symbol))
sets, rows = {}, []
def register(nm, ents, family, source, mapping=gene_snps, store=sets, table=rows):
    ws = [e for e in ents if e in mapping]; idx = np.unique(np.concatenate([np.asarray(mapping[e]) for e in ws])) if ws else np.array([], int); store[nm] = idx
    table.append(dict(set=nm, family=family, source=source, genes_protein_coding=len(ents), genes_dropped_mhc=0, genes_with_snps=len(ws), n_snps=len(idx))); L(f"  {nm:30s} {family:10s} genes {len(ents):5d} with SNPs {len(ws):5d}  SNPs {len(idx):6d} ({100 * len(idx) / n_snps:.1f}%)")
# ---- (A) GTEx tissue specificity -----------------------------------------------------------------------------------------------------
g = pd.read_csv("/path/to/reference/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz", sep="\t", skiprows=2); g["ens"] = g.Name.str.split(".").str[0]; g["entrez"] = g.ens.map(ens2e); g = g[g.entrez.notna()]
tissues = [c for c in g.columns if c not in ("Name", "Description", "ens", "entrez")]; brain = [c for c in tissues if c.startswith("Brain")]; nonbrain = [c for c in tissues if not c.startswith("Brain") and c not in ("Cells - Cultured fibroblasts", "Cells - EBV-transformed lymphocytes", "Testis")]
bmax = g[brain].max(axis=1); nb_mean = g[nonbrain].mean(axis=1); nb_max = g[nonbrain].max(axis=1)
enh = g[(bmax >= 1) & (bmax >= 4 * nb_mean)].entrez.tolist(); strict = g[(bmax >= 1) & (bmax >= 4 * nb_max)].entrez.tolist()
blood = g["Whole Blood"]; other = [c for c in tissues if c != "Whole Blood" and c not in ("Cells - EBV-transformed lymphocytes", "Spleen")]; benh = g[(blood >= 1) & (blood >= 4 * g[other].mean(axis=1))].entrez.tolist()
register("Brain_enhanced_4xMeanNonBrain", enh, "primary", "GTEx v8: max brain >= 4x mean non-brain (testis/cell lines excluded)"); register("Brain_enriched_strict_4xMaxNonBrain", strict, "secondary", "GTEx v8: max brain >= 4x max non-brain"); register("Blood_enhanced_4xMeanOther", benh, "secondary", "GTEx v8: whole blood >= 4x mean of other tissues")
# ---- (B) Siletti cell-type-specific sets (17) --------------------------------------------------------------------------------------------
cs = pd.read_csv(OUT / "17_celltype_specific_sets.tsv", sep="\t"); cs["entrez"] = cs.symbol.map(sym2e); L("cell-type sets: symbols mapped to Entrez", int(cs.entrez.notna().sum()), "/", len(cs))
CT = {"Microglia": "CellType_Microglia", "CNS macrophage": "CellType_CNSmacrophage", "Astrocyte": "CellType_Astrocyte", "Oligodendrocyte": "CellType_Oligodendrocyte", "Oligodendrocyte precursor": "CellType_OPC", "Vascular": "CellType_Vascular", "Neuron excitatory": "CellType_NeuronExcitatory", "Neuron inhibitory": "CellType_NeuronInhibitory"}
for grp, nm in CT.items(): register(nm, cs[(cs.group == grp) & cs.entrez.notna()].entrez.unique().tolist(), "primary" if grp not in ("CNS macrophage",) else "secondary", f"Siletti 2023 top-decile specificity, {grp}")
pd.DataFrame(rows).to_csv(OUT / "17b_sets_summary_positional.tsv", sep="\t", index=False); json.dump({k: [int(i) for i in v] for k, v in sets.items()}, open(PW / "sharper_positional.json", "w"))
# ---- (C) H-MAGMA adult brain mapping ------------------------------------------------------------------------------------------------------
rs2idx = dict(zip(snps.rsid, snps.snp_idx)); mhc_rs = set(snps.rsid[snps.mhc]); hm = {}
for line in open("/path/to/reference/hmagma/Adult_brain.genes.annot"):
    f = line.rstrip("\n").split("\t"); ens = f[0]; e = ens2e.get(ens)
    if e is None: continue
    idx = [rs2idx[r] for r in f[2:] if r in rs2idx and r not in mhc_rs]
    if idx: hm[e] = np.array(sorted(set(idx)), dtype=np.int32)
L(f"H-MAGMA adult brain: {len(hm)} protein-coding genes with >= 1 weighted non-MHC SNP; union {len(np.unique(np.concatenate(list(hm.values()))))} SNPs")
json.dump({k: [int(i) for i in v] for k, v in hm.items()}, open(PW / "gene_snp_index_hmagma.json", "w"))
hsets, hrows = {}, []; genes16 = pd.read_csv(OUT / "16_sets_genes.tsv", sep="\t", dtype={"entrez": str})
for nm in ["Granulopoiesis", "NeutrophilMigration", "NeutrophilDegranulation", "IL1_Inflammasome", "TLR_cascades", "Complement", "LeukocyteTransendothelial", "ROS_biosynthesis", "MicrogliaComplement_275"]:
    register("HMAGMA_" + nm, genes16[genes16.set == nm].entrez.tolist(), "primary", "H-MAGMA adult brain mapping of the 16 set", mapping=hm, store=hsets, table=hrows)
register("HMAGMA_CellType_Microglia", cs[(cs.group == "Microglia") & cs.entrez.notna()].entrez.unique().tolist(), "primary", "H-MAGMA adult brain, Siletti microglia-specific", mapping=hm, store=hsets, table=hrows)
register("HMAGMA_Brain_enhanced", enh, "primary", "H-MAGMA adult brain, GTEx brain-enhanced", mapping=hm, store=hsets, table=hrows)
pd.DataFrame(hrows).to_csv(OUT / "17b_sets_summary_hmagma.tsv", sep="\t", index=False); json.dump({k: [int(i) for i in v] for k, v in hsets.items()}, open(PW / "sharper_hmagma.json", "w")); L("done")
