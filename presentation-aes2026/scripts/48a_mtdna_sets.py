"""Variant sets for the partition of the adjusted mtDNA copy-number score."""
import pickle, pathlib, pandas as pd
ROOT = pathlib.Path("/path/to/project"); PW = ROOT / "genetic_data/derived/immune_prs/pathway"; OUT = ROOT / "outputs/immune_prs"; MS = pathlib.Path("/path/to/reference/genesets/msigdb_2026.1.Hs")
log = open(OUT / "48a_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
CUR = "POLG POLG2 TWNK TFAM TFB1M TFB2M POLRMT TEFM MGME1 DNA2 RNASEH1 SSBP1 TOP1MT TOP3A LIG3 EXOG PRIMPOL MTERF1 TK2 DGUOK RRM1 RRM2 RRM2B SAMHD1 TYMP SUCLA2 SUCLG1 ABAT SLC25A4 MPV17 AGK FBXL4 OPA1 MFN1 MFN2 LONP1 CLPX SLC25A33 SLC25A36 NME4 ATAD3A".split()
idx = pickle.load(open(PW / "gene_snp_index.pkl", "rb")); gs = idx["gene_snps"]; ws = pd.read_csv(PW / "weight_snps.tsv", sep="\t"); uni = dict(zip(ws.snp_idx, ws.rsid))   # indices refer to the neutrophil-weight variant table (HapMap3+, non-MHC); matched to the mtDNA weights by rsID
gid = pd.read_csv(ROOT / "outputs/magma_gge/setup/gene_id_table.tsv", sep="\t", dtype={"entrez": str}); gid = gid[gid.protein_coding == True]
loc = pd.read_csv("/path/to/reference/magma/NCBI38/NCBI38.gene.loc", sep="\t", header=None, names=["entrez", "chr", "start", "stop", "strand", "symbol"], dtype={"entrez": str, "chr": str}); loc = loc[loc.entrez.isin(gid.entrez) & loc.chr.isin([str(i) for i in range(1, 23)])]
s2e = dict(zip(loc.symbol, loc.entrez)); e2s = dict(zip(loc.entrez, loc.symbol))
for new, old in {"TWNK": "C10orf2", "PRIMPOL": "CCDC111", "MTERF1": "MTERF"}.items():
    if new not in s2e and old in s2e: s2e[new] = s2e[old]
def gmt(f, names):
    o = set()
    for l in open(MS / f):
        p = l.rstrip().split("\t")
        if p[0] in names: o |= set(p[2:])
    return o
A1 = gmt("c5.go.bp.v2026.1.Hs.entrez.gmt", {"GOBP_MITOCHONDRIAL_DNA_METABOLIC_PROCESS", "GOBP_MITOCHONDRIAL_DNA_REPLICATION"}) | gmt("c2.cp.reactome.v2026.1.Hs.entrez.gmt", {"REACTOME_STRAND_ASYNCHRONOUS_MITOCHONDRIAL_DNA_REPLICATION"}); miss = [s for s in CUR if s not in s2e]; A1 |= {s2e[s] for s in CUR if s in s2e}
A2 = gmt("c5.go.cc.v2026.1.Hs.entrez.gmt", {"GOCC_MITOCHONDRION"})
L("=== 48a: variant sets for the adjusted mtDNA copy-number score; indexed variants:", len(uni), "; genes with variants:", len(gs)); L("curated symbols not found among autosomal protein-coding genes:", " ".join(miss) if miss else "none")
for nm, S in [("A1", A1), ("A2", A2)]:
    g = [e for e in S if e in gs and e in e2s]; ix = sorted({int(i) for e in g for i in gs[e]}); rs = [str(uni[i]) for i in ix]
    open(PW / f"mtdna_set_rsids_{nm}.txt", "w").write("\n".join(rs) + "\n"); L(f"{nm}: genes in the source sets {len(S)}, mapped with variants {len(g)}, variants {len(rs)}")
    if nm == "A1": L("   A1 genes:", " ".join(sorted(e2s[e] for e in g)))
log.close()
