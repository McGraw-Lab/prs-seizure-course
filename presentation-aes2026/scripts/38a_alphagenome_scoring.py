"""AlphaGenome (Avsec et al 2025) variant scoring of the neutrophil-count PRS."""
import sys, time, pathlib, re, numpy as np, pandas as pd, pyfaidx
from alphagenome.data import genome
from alphagenome.models import dna_client as dc, variant_scorers as vs
G = pathlib.Path("/path/to/project/genetic_data/derived/immune_prs"); OUT = G / "alphagenome"; CH = OUT / "chunks"; CH.mkdir(parents=True, exist_ok=True)
N_UNIV = 50000; CHUNK = 400; WORKERS = 8
log = open("/path/to/project/outputs/immune_prs/38a_log.txt", "a")
def L(*a): s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()
w = pd.read_csv(G / "pathway/weight_snps.tsv", sep="\t", dtype={"rsid": str, "chr": str, "a1_bim": str, "a2": str, "a0": str, "a1_w": str})
sv = pd.read_csv("/path/to/scratch/ag38/snp_var.tsv", sep="\t"); w = w.merge(sv, on="snp_idx"); w = w[~w.mhc].sort_values("v", ascending=False).head(N_UNIV).sort_values("snp_idx").reset_index(drop=True)
fa = pyfaidx.Fasta("/path/to/reference/genome/GRCh38.primary_assembly.genome.fa", as_raw=True)
ref = np.array([fa["chr" + c][p - 1:p].upper() for c, p in zip(w.chr, w.pos)]); w["ref"] = ref
w["alt"] = np.where(w.a0 == ref, w.a1_w, np.where(w.a1_w == ref, w.a0, "")); ok = (w.alt != "") & (w.a0.str.len() == 1) & (w.a1_w.str.len() == 1)
w["sign_alt_to_effect"] = np.where(w.alt == w.a1_w, 1, -1)   # +1: alt is the PRS effect allele (a1_w)
L(f"=== 38a {time.strftime('%F %T')}: universe {len(w)} SNPs; reference = a0 {int((w.a0 == ref).sum())}, reference = effect allele {int((w.a1_w == ref).sum())}, neither/indel (skipped) {int((~ok).sum())}")
w = w[ok].reset_index(drop=True); w[["snp_idx", "rsid", "chr", "pos", "ref", "alt", "a1_w", "beta", "v", "sign_alt_to_effect"]].to_csv(OUT / "universe.tsv", sep="\t", index=False)
SEL = re.compile(r"^(neutrophil|myelocyte|HL-60|common myeloid progenitor, CD34-positive|hematopoietic multipotent progenitor cell|CD14-positive monocyte|B cell|CD4-positive, alpha-beta T cell|K562|hepatocyte|venous blood)$")
lines = pathlib.Path("/path/to/alphagenome_credentials.txt").read_text().splitlines(); KEY = lines[next(i for i, l in enumerate(lines) if l.strip().lower() == "api key") + 1].strip(); del lines
model = dc.create(KEY); del KEY
scorers = [v for k, v in vs.RECOMMENDED_VARIANT_SCORERS.items() if k in ("CAGE", "DNASE", "CHIP_HISTONE", "CHIP_TF", "RNA_SEQ")]
limit = int(sys.argv[1]) if len(sys.argv) > 1 else len(w); w = w.head(limit); t0 = time.time(); done_n = 0; fails = 0
for c0 in range(0, len(w), CHUNK):
    f = CH / f"chunk_{c0:06d}.parquet"
    if f.exists(): continue
    d = w.iloc[c0:c0 + CHUNK]; V = [genome.Variant(chromosome="chr" + r.chr, position=int(r.pos), reference_bases=r.ref, alternate_bases=r.alt, name=r.rsid) for r in d.itertuples()]
    I = [v.reference_interval.resize(dc.SEQUENCE_LENGTH_1MB) for v in V]; R = None
    for attempt in range(6):
        try: R = model.score_variants(I, V, variant_scorers=scorers, max_workers=WORKERS, progress_bar=False); break
        except Exception as e:
            msg = str(e)[:200].replace("\n", " "); L(f"  chunk {c0}: attempt {attempt + 1} failed: {msg}"); time.sleep(600 if ("quota" in msg.lower() or "RESOURCE_EXHAUSTED" in msg) else 30 * (attempt + 1))
    if R is None: fails += 1; continue
    sel, gen = [], []
    for r, res in zip(d.itertuples(), R):
        t = vs.tidy_scores(res); t["output_type"] = t.output_type.astype(str)
        g = t.assign(aq=t.quantile_score.abs()).groupby("output_type").aq.max(); gen.append(pd.DataFrame({"snp_idx": r.snp_idx, "output_type": "ALLMAX_" + g.index, "biosample_name": "all", "track": "max_abs_quantile", "gene_name": "", "raw_score": np.nan, "quantile_score": g.values}))
        s = t[t.biosample_name.fillna("").str.match(SEL)]
        tr = s.track_name.astype(str) + "|" + s.track_strand.astype(str) + "|" + s.histone_mark.fillna("").astype(str) + s.transcription_factor.fillna("").astype(str)
        sel.append(pd.DataFrame({"snp_idx": r.snp_idx, "output_type": s.output_type.values, "biosample_name": s.biosample_name.values, "track": tr.values, "gene_name": s.gene_name.fillna("").astype(str).values, "raw_score": s.raw_score.astype("float32").values, "quantile_score": s.quantile_score.astype("float32").values}))
    pd.concat(sel + gen, ignore_index=True).to_parquet(f, compression="zstd"); done_n += len(d)
    L(f"  chunk {c0}: {done_n} newly scored, {(time.time() - t0) / done_n:.2f} s/SNP, elapsed {(time.time() - t0) / 60:.0f} min")
L(f"finished {time.strftime('%F %T')}: {done_n} newly scored, {fails} chunks failed, {(time.time() - t0) / 60:.1f} min"); log.close()
