#!/bin/bash
# PRS-CS (06) for every harmonised trait without PRS-CS weights, one trait at a time with NT chromosome processes.
# Usage: 06b_prscs_available.sh [NT=16]
NT=${1:-16}; A=/path/to/project/analyses/immune_prs; DER="/path/to/project/genetic_data/derived/immune_prs"; LOG=/path/to/project/outputs/immune_prs/run
for f in "$DER"/sumstats/*.rds; do trait=$(basename "$f" .rds); [ -s "$DER/weights/$trait.prscs.txt" ] && continue; echo "[$(date +%T)] 06 start $trait"; bash $A/06_prscs.sh $trait $NT > "$LOG/$trait.06.log" 2>&1 && echo "[$(date +%T)] 06 done $trait: $(tail -1 $LOG/$trait.06.log | cut -c1-100)" || { echo "[$(date +%T)] 06 FAILED $trait"; tail -2 "$LOG/$trait.06.log"; }; done; echo "[$(date +%T)] 06b done"
