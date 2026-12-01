#!/bin/bash
# Lassosum (07, system R + user library) for every harmonised trait without lassosum weights, one at a time with C cores.
# Usage: 07b_lassosum_available.sh [C=4]
C=${1:-4}; A=/path/to/project/analyses/immune_prs; DER="/path/to/project/genetic_data/derived/immune_prs"; LOG=/path/to/project/outputs/immune_prs/run
for f in "$DER"/sumstats/*.rds; do trait=$(basename "$f" .rds); [ -s "$DER/weights/$trait.lassosum.txt" ] && continue; echo "[$(date +%T)] 07 start $trait"; env R_LIBS_USER=/path/to/home/R/x86_64-pc-linux-gnu-library/4.3 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript $A/07_lassosum.R $trait $C > "$LOG/$trait.07.log" 2>&1 && echo "[$(date +%T)] 07 done $trait: $(tail -1 $LOG/$trait.07.log | cut -c1-100)" || { echo "[$(date +%T)] 07 FAILED $trait"; tail -2 "$LOG/$trait.07.log"; }; done; echo "[$(date +%T)] 07b done"
