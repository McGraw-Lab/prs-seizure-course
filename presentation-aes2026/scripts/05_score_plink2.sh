#!/bin/bash
# Score every weight file in derived/immune_prs/weights/ against the target HapMap3 subset with plink2 (sum of allele dosages x beta, missing genotypes imputed to the mean allele frequency, as prspipe's scorer does).
# Usage: 05_score_plink2.sh [pattern]
DER="/path/to/project/genetic_data/derived/immune_prs"; T="$DER/target/target_hm3plus"; mkdir -p "$DER/scores"
for w in "$DER"/weights/${1:-*}.txt; do
  b=$(basename "$w" .txt); [ -s "$DER/scores/$b.sscore" ] && continue
  plink2 --bfile "$T" --score "$w" 1 3 4 header-read cols=+scoresums,-scoreavgs list-variants --out "$DER/scores/$b" --threads 4 --silent 2> "$DER/scores/$b.err" \
    && echo "$b: scored $(wc -l < "$DER/scores/$b.sscore.vars") variants" || { echo "$b: FAILED"; tail -3 "$DER/scores/$b.err"; }
  # MHC-excluded version (extended MHC chr6:25-34 Mb, GRCh37; standard sensitivity for autoimmune scores)
  plink2 --bfile "$T" --exclude /path/to/reference/prs_ld/mhc_rsids_hm3plus.txt --score "$w" 1 3 4 header-read cols=+scoresums,-scoreavgs list-variants --out "$DER/scores/${b}_noMHC" --threads 4 --silent 2> "$DER/scores/${b}_noMHC.err" \
    && echo "${b}_noMHC: scored $(wc -l < "$DER/scores/${b}_noMHC.sscore.vars") variants" || { echo "${b}_noMHC: FAILED"; tail -3 "$DER/scores/${b}_noMHC.err"; }
done
