#!/bin/bash
# LDpred2-auto for an explicit list of traits (no overlap with a running 04b batch).
# Usage: 04c_ldpred2_list.sh N C trait
N=$1; C=$2; shift 2; A=/path/to/project/analyses/immune_prs; DER="/path/to/project/genetic_data/derived/immune_prs"; LOG=/path/to/project/outputs/immune_prs/run
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 A DER LOG C
run1() { trait=$1; [ -s "$DER/sumstats/$trait.rds" ] || { echo "[$(date +%T)] 04 skip $trait (no sumstats)"; return; }; [ -s "$DER/weights/$trait.ldpred2_auto.txt" ] && return; echo "[$(date +%T)] 04 start $trait"; /path/to/envs/r44/bin/Rscript $A/04_ldpred2_auto.R $trait $C > "$LOG/$trait.04.log" 2>&1 && echo "[$(date +%T)] 04 done $trait: $(tail -1 $LOG/$trait.04.log | cut -c1-100)" || { echo "[$(date +%T)] 04 FAILED $trait"; tail -2 "$LOG/$trait.04.log"; }; }
export -f run1; printf "%s\n" "$@" | xargs -P $N -I{} bash -c 'run1 {}'; echo "[$(date +%T)] 04c done"
