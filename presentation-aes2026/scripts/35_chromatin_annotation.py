"""Chromatin annotation of the weighted SNPs of the neutrophil-count PRS (no outcome data)."""
import json, pathlib, subprocess, glob, numpy as np, pandas as pd
ROOT = pathlib.Path("/path/to/project"); PW = ROOT / "genetic_data/derived/immune_prs/pathway"; OUT = ROOT / "outputs/immune_prs"
REF = pathlib.Path("/path/to/reference/chromatin_heme_2026-11-24"); T = pathlib.Path("/path/to/scratch/immune_prs_loco/chrom35"); B = T / "bed"; B.mkdir(exist_ok=True)
log = open(OUT / "35_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
def sh(c): subprocess.run(c, shell=True, check=True, executable="/bin/bash")
def size(f): d = pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2]); return len(d), (d[2] - d[1]).sum() / 1e6
AUTO = "grep -E '^chr([0-9]+)\\b'"
# ---- ATAC unions
def atac(name, cts):
    fs = " ".join(str(REF / f"ulirsch2019/narrowpeaks/{c}_peaks.narrowPeak.gz") for c in cts)
    sh(f"zcat {fs} | cut -f1-3 | {AUTO} | sort -k1,1 -k2,2n | bedtools merge -i - > {B}/{name}.bed"); n, mb = size(B / f"{name}.bed"); L(f"  {name:6s} ATAC union of {','.join(cts)}: {n} regions, {mb:.1f} Mb")
atac("PROG", ["HSC", "MPP", "LMPP", "CMP", "GMP-A", "GMP-B", "GMP-C"]); atac("LYMPH", ["B", "CD4", "CD8", "NK"]); atac("ERY", ["Ery", "MEP", "Mega"])
# ---- BLUEPRINT H3K27ac
fl = pd.read_csv(REF / "blueprint/h3k27ac_files.tsv", sep="\t", dtype=str); fl = fl[fl.FILE.str.endswith(".bed.gz")].copy(); fl["base"] = fl.FILE.str.split("/").str[-1]; fl["treated"] = fl.TREATMENT.fillna("").str.contains("G-CSF")
L("BLUEPRINT H3K27ac peak files:"); L(fl.groupby(["CELL_TYPE", "treated"]).agg(files=("base", "size"), donors=("DONOR_ID", "nunique")).to_string())
def lift(base):
    o = B / (base.replace(".bed.gz", ".hg19.bed"))
    if not o.exists(): sh(f"zcat {REF}/blueprint/h3k27ac/{base} | cut -f1-3 | liftOver /dev/stdin {REF}/chain/hg38ToHg19.over.chain.gz /dev/stdout /dev/null 2>/dev/null | {AUTO} | sort -k1,1 -k2,2n | bedtools merge -i - > {o}")
    return str(o)
def consensus(name, cts, k=2):
    fs = [lift(b) for b in fl[fl.CELL_TYPE.isin(cts) & ~fl.treated].base]
    sh(f"bedtools multiinter -i {' '.join(fs)} | awk '$4 >= {k}' | cut -f1-3 | bedtools merge -i - > {B}/{name}.bed"); n, mb = size(B / f"{name}.bed"); L(f"  {name:10s} H3K27ac, covered in >= {k} of {len(fs)} samples ({'; '.join(cts)}): {n} regions, {mb:.1f} Mb")
consensus("PREC", ["neutrophilic myelocyte", "neutrophilic metamyelocyte"]); consensus("LATE_BM", ["band form neutrophil", "segmented neutrophil of bone marrow"]); consensus("LATE_PB", ["mature neutrophil"])
sh(f"cat {B}/LATE_BM.bed {B}/LATE_PB.bed | sort -k1,1 -k2,2n | bedtools merge -i - > {B}/LATE.bed"); sh(f"cat {B}/PREC.bed {B}/LATE.bed | sort -k1,1 -k2,2n | bedtools merge -i - > {B}/NEUT.bed")
for nm in ("LATE", "NEUT"): n, mb = size(B / f"{nm}.bed"); L(f"  {nm:10s} {n} regions, {mb:.1f} Mb")
SETS = ["PROG", "PREC", "LATE", "NEUT", "LYMPH", "ERY"]
def ovl(a, b): return float(subprocess.check_output("bedtools intersect -a %s/%s.bed -b %s/%s.bed | awk '{s+=$3-$2} END{print s/1e6}'" % (B, a, B, b), shell=True))
for b in ("NEUT", "PREC", "LATE"): L(f"  overlap PROG and {b}: {ovl('PROG', b):.1f} Mb")
# ---- variants: weighted SNPs and their proxies, hg19
ws = pd.read_csv(PW / "weight_snps.tsv", sep="\t", dtype={"chr": str}); N = len(ws); idx = dict(zip(ws.rsid, ws.snp_idx))
bim = pd.read_csv("/path/to/reference/magma/g1000_eur/g1000_eur.bim", sep="\t", header=None, usecols=[0, 1, 3], names=["chr", "rsid", "pos"], dtype={"chr": str}); bim = bim[bim.rsid.isin(idx)]
own = ws[["snp_idx", "rsid", "chr"]].merge(bim[["rsid", "pos"]], on="rsid", how="left"); miss = own.pos.isna(); L(f"weighted SNPs {N}; with hg19 position from 1000G {int((~miss).sum())}; absent from 1000G {int(miss.sum())} (lifted over, no proxies)")
if miss.any():
    m = ws[ws.snp_idx.isin(own.snp_idx[miss])]; (T / "miss38.bed").write_text("".join(f"chr{c}\t{p - 1}\t{p}\t{i}\n" for c, p, i in zip(m.chr, m.pos, m.snp_idx))); sh(f"liftOver {T}/miss38.bed <(zcat {REF}/chain/hg38ToHg19.over.chain.gz) {T}/miss19.bed {T}/miss.unmapped 2>/dev/null")
    l = pd.read_csv(T / "miss19.bed", sep="\t", header=None, names=["c", "s", "e", "snp_idx"]); own = own.merge(l[["snp_idx", "e"]], on="snp_idx", how="left"); own["pos"] = own.pos.fillna(own.e); L(f"  lifted {len(l)}; still unplaced {int(own.pos.isna().sum())}")
v = pd.read_csv(T / "proxies.vcor", sep="\t", usecols=[2, 3, 4], names=["rsid", "chr", "pos"], header=0, dtype={"chr": str}); v["snp_idx"] = v.rsid.map(idx)
npx = v.groupby("snp_idx").size().reindex(range(N), fill_value=0); L(f"proxy pairs (r2 >= 0.8, 250 kb) {len(v)}; proxies per weighted SNP: median {npx.median():.0f}, mean {npx.mean():.1f}, with none {int((npx == 0).sum())}")
allv = pd.concat([own.dropna(subset=["pos"])[["snp_idx", "chr", "pos"]], v[["snp_idx", "chr", "pos"]]]); allv["pos"] = allv.pos.astype(int)
u = allv[["chr", "pos"]].drop_duplicates().sort_values(["chr", "pos"]); (T / "variants.bed").write_text(""); u.assign(c="chr" + u.chr, s=u.pos - 1)[["c", "s", "pos"]].to_csv(T / "variants.bed", sep="\t", header=False, index=False); sh(f"sort -k1,1 -k2,2n {T}/variants.bed -o {T}/variants.bed")
flag = {}
for s in SETS:
    h = pd.read_csv(pd.io.common.StringIO(subprocess.check_output(f"bedtools intersect -u -sorted -a {T}/variants.bed -b {B}/{s}.bed", shell=True, text=True)), sep="\t", header=None, names=["c", "s", "pos"]); h["chr"] = h.c.str[3:]
    k = allv.merge(h[["chr", "pos"]].assign(hit=True), on=["chr", "pos"], how="left"); f = np.zeros(N, bool); f[k.snp_idx[k.hit == True].unique()] = True; flag[s] = f
    d = own.dropna(subset=["pos"]).assign(pos=lambda x: x.pos.astype(int)).merge(h[["chr", "pos"]].assign(hit=True), on=["chr", "pos"], how="left"); L(f"  {s:6s} weighted SNPs directly in a peak {int((d.hit == True).sum())} ({100 * (d.hit == True).mean():.1f}%); SNP or proxy in a peak {int(f.sum())} ({100 * f.mean():.1f}%)")
mhc = ws.mhc.values.astype(bool); P, Nt, Pc, Lt, Ly, Er = [flag[s] & ~mhc for s in ["PROG", "NEUT", "PREC", "LATE", "LYMPH", "ERY"]]
parts = {"Prog_only": (P & ~Nt, "primary"), "Neut_only": (Nt & ~P, "primary"), "Both_prog_and_neut": (P & Nt, "primary"), "Neither": (~P & ~Nt & ~mhc, "reference"),
         "Neut_only_precursor_stage": (Nt & ~P & Pc, "secondary"), "Neut_only_late_only": (Nt & ~P & Lt & ~Pc, "secondary"), "Lymphoid_only": (Ly & ~P & ~Nt, "control"), "Erythroid_only": (Er & ~P & ~Nt, "control")}
rows = []; out = {}
for nm, (m, fam) in parts.items(): out[nm] = [int(i) for i in np.where(m)[0]]; rows.append(dict(set=nm, family=fam, n_snps=int(m.sum()), pct_snps=round(100 * m.mean(), 2))); L(f"  {nm:28s} {fam:9s} SNPs {int(m.sum()):8d} ({100 * m.mean():.1f}% of weighted SNPs)")
json.dump(out, open(PW / "chromatin_set_snps.json", "w")); pd.DataFrame(rows).to_csv(OUT / "35_sets_summary.tsv", sep="\t", index=False); L("done")
