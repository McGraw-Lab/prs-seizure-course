#!/bin/bash
# Run LDpred2-auto (04) for every harmonised trait without weights yet, N at a time with C cores each.
# Usage: 04b_ldpred2_available.sh [N=2] [C=4]
N=${1:-2}; C=${2:-4}; A=/path/to/project/analyses/immune_prs; DER="/path/to/project/genetic_data/derived/immune_prs"; LOG=/path/to/project/outputs/immune_prs/run; mkdir -p "$LOG"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 A DER LOG C
run1() { trait=$1; [ -s "$DER/weights/$trait.ldpred2_auto.txt" ] && return; echo "[$(date +%T)] 04 start $trait"; /path/to/envs/r44/bin/Rscript $A/04_ldpred2_auto.R $trait $C > "$LOG/$trait.04.log" 2>&1 && echo "[$(date +%T)] 04 done $trait: $(tail -1 $LOG/$trait.04.log | cut -c1-100)" || { echo "[$(date +%T)] 04 FAILED $trait"; tail -2 "$LOG/$trait.04.log"; }; }
export -f run1
ls "$DER/sumstats/" | sed 's/\.rds$//' | xargs -P $N -I{} bash -c 'run1 {}'
echo "[$(date +%T)] 04b done"
