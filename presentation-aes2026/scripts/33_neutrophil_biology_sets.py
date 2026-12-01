"""Neutrophil-biology partition of the neutrophil-count LDpred2-auto PRS."""
import json, pathlib, pickle
import numpy as np, pandas as pd
ROOT = pathlib.Path("/path/to/project"); DER = ROOT / "genetic_data/derived/immune_prs"; PW = DER / "pathway"; OUT = ROOT / "outputs/immune_prs"; REF = pathlib.Path("/path/to/reference/genesets/neutrophil_2026-11-24")
log = open(OUT / "33_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
CUR = {
 "Lineage_transcription": ("SPI1 CEBPA CEBPB CEBPD CEBPE CEBPG GFI1 RUNX1 CBFB LEF1 IRF8 KLF2 KLF5 MYB MYC GATA1 GATA2 IKZF1 ETV6 TAL1 LMO2 RARA STAT3 STAT5A STAT5B HOXA9 MEIS1 FLI1 ERG ZEB2 EGR1 EGR2 NAB2 CUX1 SMARCD2 HLX TRIB1 MECOM ID1 ID2 NFE2 DDIT3",
    ["REACTOME_TRANSCRIPTIONAL_REGULATION_OF_GRANULOPOIESIS", "GOBP_GRANULOCYTE_DIFFERENTIATION", "GOBP_REGULATION_OF_GRANULOCYTE_DIFFERENTIATION"]),
 "GrowthFactor_proliferation": ("CSF3 CSF3R CSF2 CSF2RA CSF2RB IL3 IL3RA KITLG KIT FLT3 FLT3LG IL6 IL6R IL6ST IL17A IL17F IL17RA IL17RC IL23A IL23R IL12B JAK1 JAK2 TYK2 STAT3 STAT5A STAT5B SOCS1 SOCS3 CISH SH2B3 PTPN11 GRB2 GAB2 SHC1 LYN HCK SYK PIK3CD PIK3CG AKT1 MTOR MAPK1 MAPK3 CDK4 CDK6 CCND3 CDKN1B MYC",
    ["REACTOME_SIGNALING_BY_CSF3_G_CSF", "REACTOME_INACTIVATION_OF_CSF3_G_CSF_SIGNALING", "REACTOME_INTERLEUKIN_3_INTERLEUKIN_5_AND_GM_CSF_SIGNALING"]),
 "Marrow_release_trafficking": ("CXCR4 CXCL12 CXCR2 CXCR1 CXCL1 CXCL2 CXCL3 CXCL5 CXCL6 CXCL8 PPBP ACKR1 ACKR3 GRK2 GRK6 ARRB2 VCAM1 ITGA4 SELL SELP SELE SELPLG ITGAL ITGAM ITGB2 ICAM1 ICAM2 JAM3 PECAM1 CD99 CD47 CD177 CD44 FUT4 FUT7 ST3GAL4 SLC35C1 FERMT3 TLN1 RAP1A RAP1B RASGRP2 MMP9 ELANE ADRB2 BMAL1",
    ["GOBP_REGULATION_OF_NEUTROPHIL_MIGRATION"]),
 "Survival_clearance": ("MCL1 BCL2A1 BCL2 BCL2L1 BAX BAK1 BID BCL2L11 BAD PMAIP1 FAS FASLG FADD CASP3 CASP8 CASP9 CFLAR XIAP BIRC2 BIRC3 TNFSF10 TNFRSF10A TNFRSF10B PCNA HAX1 G6PC3 SLC37A4 JAGN1 VPS45 CLPB TAFAZZIN AK2 MERTK AXL TYRO3 GAS6 PROS1 MFGE8 TIMD4 CD300LF STAB1 STAB2 ADGRB1 ELMO1 DOCK2 RAC1 NR1H3 NR1H2 PPARG ANXA1 CD47 SIRPA",
    ["GOBP_MYELOID_CELL_APOPTOTIC_PROCESS", "GOBP_REGULATION_OF_MYELOID_CELL_APOPTOTIC_PROCESS", "GOBP_NEUTROPHIL_HOMEOSTASIS"]),
 "Activation_priming": ("FPR1 FPR2 FPR3 C5AR1 C5AR2 C3AR1 LTB4R LTB4R2 PTAFR CXCR1 CXCR2 TLR1 TLR2 TLR4 TLR5 TLR6 TLR8 TLR9 CD14 MYD88 IRAK4 IRAK1 TRAF6 NFKB1 RELA FCGR2A FCGR3B FCGR3A FCGR1A FCER1G TYROBP TREM1 CLEC7A CLEC4E CLEC5A CARD9 SYK LYN HCK FGR BTK PLCG2 VAV1 VAV3 PIK3CG PIK3CD PIK3R5 PIK3R6 PREX1 RAC2 CDC42 DOCK2 PRKCD PRKCB TNF TNFRSF1A TNFRSF1B IL1B IL1R1 IL18 IL18R1 CSF2RB IFNG IFNGR1 IFNGR2 P2RY2 P2RX7 ITGAM ITGB2 S100A8 S100A9 S100A12 NLRP3 PYCARD CASP1 ALOX5 ALOX5AP LTA4H",
    ["GOBP_GRANULOCYTE_ACTIVATION", "GOBP_NEUTROPHIL_ACTIVATION_INVOLVED_IN_IMMUNE_RESPONSE"]),
 "Suppression_inhibitory": ("SIRPA PTPN6 INPP5D PTEN LILRB1 LILRB2 LILRB3 LILRB4 SIGLEC5 SIGLEC7 SIGLEC9 SIGLEC10 CD33 CD300A LAIR1 PILRA PECAM1 CEACAM1 CLEC12A CD200R1 ADORA2A ADORA2B ENTPD1 NT5E PTGER2 PTGER4 ANXA1 FPR2 ALOX15 CMKLR1 GPR32 IL10 IL10RA IL10RB TGFB1 TGFBR1 TGFBR2 IL1RN IL1R2 SOCS1 SOCS3 TNFAIP3 TNIP1 NFKBIA ZFP36 DUSP1 NR3C1 TSC22D3 CD55 SERPINA1 SERPINB1 SLPI PI3 DOK1 DOK2 DOK3 CSK PTPRC PTPRJ PTPN22 GRK2 GRK5 ARRB1 ARRB2 RGS1 RGS2 RGS18", []),
 "Granule_effector": ("ELANE PRTN3 CTSG AZU1 MPO DEFA1 DEFA3 DEFA4 BPI CAMP LTF LCN2 LYZ MMP8 MMP9 OLFM4 CHI3L1 CEACAM8 CD63 CD177 ARG1 HP ORM1 PGLYRP1 TCN1 CRISP3 SLPI SERPINB1 CTSC SRGN RAB27A UNC13D STX11 STXBP2 VAMP7 VAMP8 SNAP23 STX3 STX4 SYTL1 LYST AP3B1",
    ["GOBP_NEUTROPHIL_DEGRANULATION", "GOBP_NEUTROPHIL_MEDIATED_CYTOTOXICITY"]),
 "Oxidative_burst": ("CYBB CYBA NCF1 NCF2 NCF4 RAC2 RAC1 CYBC1 MPO G6PD SOD1 SOD2 CAT GPX1 NOS2 HVCN1 PRKCD",
    ["GOBP_RESPIRATORY_BURST", "GOBP_REGULATION_OF_RESPIRATORY_BURST", "REACTOME_ROS_AND_RNS_PRODUCTION_IN_PHAGOCYTES"]),
 "NET_formation": ("PADI4 ELANE MPO GSDMD CTSG PRTN3 AZU1 HMGB1 CYBB NCF1 NCF2 NCF4 RAC2 PRKCA PRKCB MAPK1 MAPK3 MAP2K1 RAF1 AKT1 MTOR ATG5 ATG7 BECN1 CLEC7A TLR2 TLR4 TLR7 TLR8 TLR9 FCGR2A FCGR3B ITGAM ITGB2 C5AR1 C3 SELPLG SELP CXCL8 CXCR2 IL17A IL1B TNF CAMP DNASE1 DNASE1L3 TREX1 SERPINB1 CDK4 CDK6 RIPK1 RIPK3 MLKL CASP4 CASP1 NLRP3", [])}
MHC = ("6", 28510120, 33480577)
idx = pickle.load(open(PW / "gene_snp_index.pkl", "rb")); gene_snps = idx["gene_snps"]
gid = pd.read_csv(ROOT / "outputs/magma_gge/setup/gene_id_table.tsv", sep="\t", dtype={"entrez": str}); gid = gid[gid.protein_coding == True]
loc = pd.read_csv("/path/to/reference/magma/NCBI38/NCBI38.gene.loc", sep="\t", header=None, names=["entrez", "chr", "start", "stop", "strand", "symbol"], dtype={"entrez": str, "chr": str})
allsym = dict(zip(loc.symbol, loc.entrez)); loc = loc[loc.entrez.isin(gid.entrez) & loc.chr.isin([str(i) for i in range(1, 23)])].copy(); loc["in_mhc"] = (loc.chr == MHC[0]) & (loc.stop >= MHC[1]) & (loc.start <= MHC[2])
s2e = dict(zip(loc.symbol, loc.entrez)); e2s = dict(zip(loc.entrez, loc.symbol))
for new, old in {"GRK2": "ADRBK1", "BMAL1": "ARNTL", "CYBC1": "C17orf62", "EFL1": "EFTUD1", "TAFAZZIN": "TAZ"}.items():   # current HGNC symbol -> symbol in NCBI38.gene.loc
    if old in s2e: s2e[new] = s2e[old]
mhc_e = set(loc.entrez[loc.in_mhc]); ens2e = dict(zip(gid.ensembl, gid.entrez))
m5 = pickle.load(open("/path/to/reference/derived_magma/stage2_corrected/m5_sets.pkl", "rb")); ge = m5["gene_entrez"]
def m5set(t): return {str(int(ge[g])) for g in m5["sets"][t]["genes"]}
members = {}   # set -> {entrez: source string}
def add(setname, ents, src):
    d = members.setdefault(setname, {})
    for e in ents:
        if e in e2s and e not in mhc_e: d[e] = (d[e] + ";" + src) if e in d else src
L("=== 33: neutrophil-biology gene sets for the neutrophil-count PRS partition ===")
for nm, (genes, lib) in CUR.items():
    g = genes.split(); miss = [s for s in g if s not in s2e]; add(nm, [s2e[s] for s in g if s in s2e], "curated")
    for t in lib: add(nm, m5set(t), t)
    L(f"  {nm}: curated symbols {len(g)}, not autosomal protein-coding / not found: {' '.join(miss) if miss else 'none'}")
pa = pd.read_csv(REF / "panelapp_neutrophil_green.tsv", sep="\t"); add("Monogenic_disorders", [s2e[s] for s in pa.symbol if s in s2e], "PanelApp"); L(f"  Monogenic_disorders: PanelApp genes {len(pa)}, not autosomal protein-coding / not found: {' '.join(s for s in pa.symbol if s not in s2e)}")
h = pd.read_csv(REF / "rna_immune_cell.tsv", sep="\t"); h = h[h["Immune cell"] != "total PBMC"]; w = h.pivot_table(index="Gene", columns="Immune cell", values="nTPM", aggfunc="max"); other = w.drop(columns="neutrophil").max(axis=1)
enr = w.index[(w.neutrophil >= 1) & (w.neutrophil >= 4 * other)]; add("HPA_neutrophil_enriched", [ens2e[e] for e in enr if e in ens2e], "HPA"); L(f"  HPA_neutrophil_enriched: Ensembl genes meeting the rule {len(enr)}")
PRIM = list(CUR); 
for nm in PRIM: add("Union_curated_categories", members[nm].keys(), nm)
for nm in PRIM + ["Monogenic_disorders", "HPA_neutrophil_enriched"]: add("Union_all_neutrophil", members[nm].keys(), nm)
fam = {**{n: "primary" for n in PRIM + ["Union_curated_categories"]}, "Monogenic_disorders": "secondary", "HPA_neutrophil_enriched": "secondary", "Union_all_neutrophil": "secondary"}
sets, rows, grows = {}, [], []
for nm in PRIM + ["Union_curated_categories", "Monogenic_disorders", "HPA_neutrophil_enriched", "Union_all_neutrophil"]:
    ents = sorted(members[nm]); ws = [e for e in ents if e in gene_snps]; ix = np.unique(np.concatenate([gene_snps[e] for e in ws])); sets[nm] = ix
    rows.append(dict(set=nm, family=fam[nm], genes_protein_coding=len(ents), genes_with_snps=len(ws), n_snps=len(ix)))
    for e in ents: grows.append(dict(set=nm, entrez=e, symbol=e2s[e], source=members[nm][e], n_snps=len(gene_snps.get(e, []))))
    L(f"  {nm:28s} {fam[nm]:9s} genes {len(ents):4d} (with SNPs {len(ws):4d})  SNPs {len(ix):6d}")
# locus split
snps = pd.read_csv(PW / "weight_snps.tsv", sep="\t", dtype={"chr": str}); gws = set(pd.read_csv(PW / "neutrophil_gws_rsids.tsv", sep="\t").rsid); sig = snps[snps.rsid.isin(gws) & ~snps.mhc]
for kb in (500, 250):
    keep = np.zeros(len(snps), bool)
    for ch, s in sig.groupby("chr"):
        m = (snps.chr == ch).values; pos = snps.pos.values[m]; sp = np.sort(s.pos.values); j = np.searchsorted(sp, pos); d = np.minimum(np.abs(pos - sp[np.clip(j, 0, len(sp) - 1)]), np.abs(pos - sp[np.clip(j - 1, 0, len(sp) - 1)])); keep[np.where(m)[0][d <= kb * 1000]] = True
    keep &= ~snps.mhc.values; nm = f"GWAS_loci_{kb}kb"; sets[nm] = snps.snp_idx.values[keep]; rows.append(dict(set=nm, family="locus", genes_protein_coding=0, genes_with_snps=0, n_snps=int(keep.sum())))
    L(f"  {nm:28s} locus     significant non-MHC weighted SNPs {len(sig)}; SNPs within {kb} kb {int(keep.sum())} ({100 * keep.sum() / len(snps):.1f}% of weighted SNPs)")
pd.DataFrame(rows).to_csv(OUT / "33_sets_summary.tsv", sep="\t", index=False); pd.DataFrame(grows).to_csv(OUT / "33_sets_genes.tsv", sep="\t", index=False)
json.dump({k: [int(i) for i in v] for k, v in sets.items()}, open(PW / "neutrophil_biology_set_snps.json", "w")); L("done")
