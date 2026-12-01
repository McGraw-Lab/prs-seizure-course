"""Fine-mapped neutrophil-count variants (Vuckovic 2020, FINEMAP posterior probabilities > 0.001), their chromatin class by own position, their marginal GWAS effect, and genotype dosages for the analysis set."""
import subprocess, gzip, pathlib, pandas as pd, numpy as np
ROOT = pathlib.Path("/path/to/project"); G = ROOT / "genetic_data"; W = pathlib.Path("/path/to/scratch/finemap53"); BED = pathlib.Path("/path/to/scratch/immune_prs_loco/chrom35/bed"); OUT = ROOT / "outputs/immune_prs"
log = open(OUT / "53a_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n")
def sh(c): subprocess.run(c, shell=True, check=True, executable="/bin/bash")
f = pd.read_csv("/path/to/reference/finemap/vuckovic2020/CS.ukid.ukbb_v2.PP0.001.bed.gz", sep="\t"); f = f[f.trait == "neut"].copy(); L(f"=== 53a: neutrophil-count fine-mapping rows {len(f)}; unique variants {f.UKID.nunique()}")
f = f.sort_values("PP", ascending=False).drop_duplicates("UKID"); f["chr"] = f.chr.astype(str); f = f[f.chr.isin([str(i) for i in range(1, 23)])]; mhc = (f.chr == "6") & (f.start >= 25e6) & (f.start <= 34e6); L(f"autosomal {len(f)}; in extended MHC (excluded) {int(mhc.sum())}"); f = f[~mhc]
f[["chr", "start"]].assign(c="chr" + f.chr, s=f.start - 1, e=f.start, id=f.UKID)[["c", "s", "e", "id"]].to_csv(W / "v.bed", sep="\t", header=False, index=False)
for nm in ("PROG", "NEUT"): sh(f"sort -k1,1 -k2,2n {W}/v.bed | bedtools intersect -u -a - -b {BED}/{nm}.bed | cut -f4 > {W}/in_{nm}.txt")
ip = set(open(W / "in_PROG.txt").read().split()); inn = set(open(W / "in_NEUT.txt").read().split()); f["cls"] = np.where(f.UKID.isin(ip) & f.UKID.isin(inn), "Both", np.where(f.UKID.isin(ip), "Prog_only", np.where(f.UKID.isin(inn), "Neut_only", "Neither")))
L("variants and summed posterior probability by class (own position, hg19):"); L(f.groupby("cls").agg(variants=("PP", "size"), PP_sum=("PP", "sum"), PP_over_0_5=("PP", lambda x: int((x > .5).sum()))).round(1).to_string())
# marginal effects
want = set(f.rsid); rows = []
with gzip.open("/path/to/reference/gwas_sumstats/GCST90002398/32888494-GCST90002398-EFO_0004833.h.tsv.gz", "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t"); ix = {k: h.index(k) for k in ["hm_rsid", "hm_chrom", "hm_pos", "hm_other_allele", "hm_effect_allele", "hm_beta", "p_value"]}
    for ln in fh:
        p = ln.split("\t", 20)
        if p[ix["hm_rsid"]] in want: rows.append([p[ix[k]] for k in ix])
ss = pd.DataFrame(rows, columns=["rsid", "chr38", "pos38", "oa", "ea", "beta", "p"]).drop_duplicates("rsid"); ss["beta"] = pd.to_numeric(ss.beta, errors="coerce"); f = f.merge(ss, on="rsid", how="left"); L(f"with a marginal effect in the harmonised summary statistics: {int(f.beta.notna().sum())} of {len(f)}")
f = f[f.beta.notna()].copy(); al = lambda r: {r.Allele1, r.Allele2} == {r.oa, r.ea}; ok = f.apply(al, axis=1); L(f"alleles agree between fine-mapping and summary statistics: {int(ok.sum())}"); f = f[ok]
# genotype IDs: bim IDs are rsID_n at GRCh38 positions
f["key"] = f.chr38.astype(str) + ":" + f.pos38.astype(str); f[["key"]].drop_duplicates().to_csv(W / "keys.txt", header=False, index=False)
sh(f"awk 'NR==FNR{{k[$1]=1; next}} (($1\":\"$4) in k)' {W}/keys.txt '{G}/target_data/rsid_output_sum.bim' > {W}/hits.bim")
b = pd.read_csv(W / "hits.bim", sep="\t", header=None, names=["c", "id", "cm", "pos", "a1", "a2"], dtype=str); b["key"] = b.c + ":" + b.pos; b["rs"] = b.id.str.replace(r"_\d+$", "", regex=True); m = f.merge(b, on="key"); m = m[(m.rs == m.rsid) & m.apply(lambda r: {r.a1, r.a2} == {r.oa, r.ea}, axis=1)].drop_duplicates("UKID")
L(f"present in the imputed genotypes with matching rsID and alleles: {len(m)} of {len(f)}; summed posterior probability retained {m.PP.sum():.1f} of {f.PP.sum():.1f}")
L("by class after matching:"); L(m.groupby("cls").agg(variants=("PP", "size"), PP_sum=("PP", "sum")).round(1).to_string())
m[["id"]].to_csv(W / "extract.txt", header=False, index=False); sc = pd.read_csv(G / "derived/immune_prs/scores_matrix.csv", dtype=str, usecols=["record_id"]); key = pd.read_csv(G / "derived/stage2_corrected/g3/cohort_key.tsv", sep="\t", dtype=str); fam = pd.read_csv(G / "target_data/rsid_output_sum.fam", sep=r"\s+", header=None, dtype=str)
keep = fam[fam[1].isin(key[key.record_id.isin(sc.record_id)].iid)][[0, 1]]; keep.to_csv(W / "keep.txt", sep="\t", header=False, index=False); L(f"analysis-set samples found in the imputed genotype file: {len(keep)}")
sh(f"plink2 --bfile '{G}/target_data/rsid_output_sum' --keep {W}/keep.txt --extract {W}/extract.txt --export A --out {W}/dosages --threads 8 --memory 90000 > {W}/plink.log 2>&1")
m[["UKID", "rsid", "chr", "start", "PP", "cls", "beta", "ea", "oa", "id", "a1", "a2"]].to_csv(W / "variants.tsv", sep="\t", index=False); L("done"); log.close()
