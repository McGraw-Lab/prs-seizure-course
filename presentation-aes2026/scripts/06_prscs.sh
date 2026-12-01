#!/bin/bash
# PRS-CS (auto; phi learned from the data) for one harmonised trait.
# Usage: 06_prscs.sh <trait> [n_threads] Input: the 02 harmonised sumstats (rsid a1 a0 beta beta_se p n_eff) exported to PRS-CS format (SNP A1 A2 BETA SE); LD: 1000G EUR blocks; target bim: the HapMap3 target subset. PRS-CS needs the GWAS sample size: the median per-SNP n_eff of the harmonised file is used. Output: derived/immune_prs/weights/<trait>.prscs.txt (rsid a0 a1 beta)
trait=$1; NT=${2:-11}; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1   # one thread per chromosome process (numpy BLAS otherwise oversubscribes the box)
 DER="/path/to/project/genetic_data/derived/immune_prs"; R44=/path/to/envs/r44/bin/Rscript; PRSCS=/path/to/envs/prscs/PRScs/PRScs.py; PY=/path/to/anaconda3/bin/python3.10
TMP=/path/to/scratch/prscs/$trait; mkdir -p "$DER/weights"; if ! mkdir "$TMP" 2>/dev/null; then echo "$trait: another PRS-CS run holds $TMP; skipping"; exit 0; fi   # directory creation as an atomic lock
$R44 -e "suppressPackageStartupMessages(library(data.table)); s <- readRDS('$DER/sumstats/$trait.rds'); fwrite(s[, .(SNP = rsid, A1 = a1, A2 = a0, BETA = beta, SE = beta_se)], '$TMP/sumstats.txt', sep = '\t'); cat(round(median(s\$n_eff)), file = '$TMP/n_gwas')"
N=$(cat "$TMP/n_gwas"); echo "$trait: N_gwas $N; $(wc -l < $TMP/sumstats.txt) SNPs"
seq 1 22 | xargs -P $NT -I{} sh -c "$PY -u $PRSCS --ref_dir=/path/to/reference/prs_ld/ldblk_1kg_eur --bim_prefix='$DER/target/target_hm3plus' --sst_file=$TMP/sumstats.txt --n_gwas=$N --chrom={} --out_dir=$TMP/out --seed=1 > $TMP/chr{}.log 2>&1"
cat $TMP/out_pst_eff_a1_b0.5_phiauto_chr*.txt | awk 'BEGIN{OFS="\t"; print "rsid","a0","a1","beta"}{print $2,$5,$4,$6}' > "$DER/weights/$trait.prscs.txt"
echo "$trait: PRS-CS weights $(($(wc -l < "$DER/weights/$trait.prscs.txt") - 1)) SNPs; phi: $(grep -h -o 'phi = [0-9.e-]*' $TMP/chr1.log | head -1)"
