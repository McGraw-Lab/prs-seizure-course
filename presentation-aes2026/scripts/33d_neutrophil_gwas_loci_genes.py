"""Describe the neutrophil-count GWAS loci used in the locus split of script 33."""
import pathlib, pickle, numpy as np, pandas as pd
ROOT = pathlib.Path("/path/to/project"); PW = ROOT / "genetic_data/derived/immune_prs/pathway"; OUT = ROOT / "outputs/immune_prs"
log = open(OUT / "33d_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
snps = pd.read_csv(PW / "weight_snps.tsv", sep="\t", dtype={"chr": str}); g = pd.read_csv(PW / "neutrophil_gws_rsids.tsv", sep="\t")
sig = snps.merge(g, on="rsid"); sig = sig[~sig.mhc].copy(); sig["chrn"] = sig.chr.astype(int); sig = sig.sort_values(["chrn", "pos"])
gene_snps = pickle.load(open(PW / "gene_snp_index.pkl", "rb"))["gene_snps"]
loc = pd.read_csv("/path/to/reference/magma/NCBI38/NCBI38.gene.loc", sep="\t", header=None, names=["entrez", "chr", "start", "stop", "strand", "symbol"], dtype={"entrez": str}); e2s = dict(zip(loc.entrez, loc.symbol))
N = len(snps); owner = [[] for _ in range(N)]
for e, ix in gene_snps.items():
    for i in ix: owner[i].append(e)
has = np.array([len(o) > 0 for o in owner]); hasidx = np.where(has)[0]; chr_arr = snps.chr.values
sets = pd.read_csv(OUT / "33_sets_genes.tsv", sep="\t", dtype={"entrez": str}); neut = sets[~sets.set.str.startswith("Union")].groupby("entrez").set.apply(lambda s: sorted(set(s))).to_dict()
def run(kb):
    W = kb * 1000; rows = []
    for c, d in sig.groupby("chrn"):
        cur = None
        for r in d.itertuples():
            if cur is None or r.pos - W > cur["hi"]:
                if cur: rows.append(cur)
                cur = dict(chr=c, lo=r.pos - W, hi=r.pos + W, first=r.pos, last=r.pos, n_sig=0, lead=r.rsid, lead_pos=r.pos, lead_p=r.p, lead_idx=r.snp_idx)
            cur["hi"] = r.pos + W; cur["last"] = r.pos; cur["n_sig"] += 1
            if r.p < cur["lead_p"]: cur.update(lead=r.rsid, lead_pos=r.pos, lead_p=r.p, lead_idx=r.snp_idx)
        rows.append(cur)
    out = []
    for q in rows:
        inl = snps[(snps.chr == str(q["chr"])) & (snps.pos >= q["lo"]) & (snps.pos <= q["hi"]) & ~snps.mhc].snp_idx.values
        ge = owner[q["lead_idx"]]; how = "window"
        if not ge:
            cand = hasidx[chr_arr[hasidx] == str(q["chr"])]; j = cand[np.argmin(np.abs(cand - q["lead_idx"]))]; ge = owner[j]; how = "nearest"
        ins = set(e for i in inl for e in owner[i]); nb = sorted(e2s.get(e, e) for e in ins if e in neut)
        out.append(dict(chr=q["chr"], start_hg19=max(q["lo"], 0), end_hg19=q["hi"], span_mb=round((q["last"] - q["first"] + 2 * W) / 1e6, 2), n_sig=q["n_sig"], n_weighted_snps=len(inl), lead_rsid=q["lead"], lead_pos_hg19=q["lead_pos"], lead_p=q["lead_p"],
                        lead_genes=";".join(sorted(e2s.get(e, e) for e in ge)), lead_gene_rule=how, n_genes_in_locus=len(ins), neutrophil_set_genes=";".join(nb)))
    return pd.DataFrame(out)
for kb in (500, 250):
    T = run(kb); L(f"\n=== +/-{kb} kb: {len(T)} merged loci on {T.chr.nunique()} chromosomes; {int(T.n_sig.sum())} significant variants; total span {T.span_mb.sum():.0f} Mb; median span {T.span_mb.median():.2f} Mb; "
               f"loci with >=1 neutrophil-set gene {int((T.neutrophil_set_genes != '').sum())}; lead variant inside a gene window {int((T.lead_gene_rule == 'window').sum())}")
    L(f"    lead P < 1e-20: {int((T.lead_p < 1e-20).sum())}; < 1e-50: {int((T.lead_p < 1e-50).sum())}; single-variant loci: {int((T.n_sig == 1).sum())}")
    if kb == 500:
        T.to_csv(OUT / "33d_gwas_loci.tsv", sep="\t", index=False)
        L("\nTop 40 loci by lead P (500 kb):"); pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
        L(T.sort_values("lead_p").head(40)[["chr", "lead_pos_hg19", "span_mb", "n_sig", "lead_rsid", "lead_p", "lead_genes", "neutrophil_set_genes"]].to_string(index=False))
        allnb = sorted(set(x for s in T.neutrophil_set_genes for x in s.split(";") if x)); L(f"\nNeutrophil-set genes inside any 500 kb locus: {len(allnb)} of {len(neut)}"); L(" ".join(allnb))
