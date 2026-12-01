#!/bin/bash
# Orchestrate the per-trait pipeline for every row of panel.csv whose summary statistics have finished downloading.
# Usage: 10_run_all.sh [trait ...]
A=/path/to/project/analyses/immune_prs; DER="/path/to/project/genetic_data/derived/immune_prs"; LOG=/path/to/project/outputs/immune_prs/run; mkdir -p "$LOG"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; R44=/path/to/envs/r44/bin/Rscript; RSYS="env R_LIBS_USER=/path/to/home/R/x86_64-pc-linux-gnu-library/4.3 Rscript"
traits=${@:-$(tail -n +2 $A/panel.csv | cut -d, -f1)}
for trait in $traits; do
  row=$(grep "^$trait," $A/panel.csv); acc=$(echo "$row" | cut -d, -f3); type=$(echo "$row" | cut -d, -f6); nca=$(echo "$row" | cut -d, -f7); nco=$(echo "$row" | cut -d, -f8); ntot=$(echo "$row" | cut -d, -f9)
  d=/path/to/reference/gwas_sumstats/$acc; [ -s "$d/CHOSEN" ] && [ -s "$d/$(cat $d/CHOSEN)" ] || { echo "[$(date +%T)] $trait: summary statistics not ready"; continue; }
  if pgrep -f "curl -s -C - -o $(cat $d/CHOSEN)" > /dev/null; then echo "[$(date +%T)] $trait: still downloading"; continue; fi
  [ -s "$DER/sumstats/$trait.rds" ] || { echo "[$(date +%T)] $trait: harmonising"; $R44 $A/02_harmonise_sumstats.R $trait $acc $type "${nca:-NA}" "${nco:-NA}" "${ntot:-NA}" > "$LOG/$trait.02.log" 2>&1 || { echo "   harmonise FAILED"; tail -3 "$LOG/$trait.02.log"; continue; }; }
  [ -s "$DER/weights/$trait.ldpred2_auto.txt" ] || { echo "[$(date +%T)] $trait: LDpred2-auto"; $R44 $A/04_ldpred2_auto.R $trait 14 > "$LOG/$trait.04.log" 2>&1 || { echo "   LDpred2 FAILED"; tail -3 "$LOG/$trait.04.log"; }; }
  [ -s "$DER/weights/$trait.lassosum.txt" ] || { echo "[$(date +%T)] $trait: lassosum"; $RSYS $A/07_lassosum.R $trait 8 > "$LOG/$trait.07.log" 2>&1 || { echo "   lassosum FAILED"; tail -3 "$LOG/$trait.07.log"; }; }
  [ -s "$DER/weights/$trait.prscs.txt" ] || { echo "[$(date +%T)] $trait: PRS-CS"; bash $A/06_prscs.sh $trait 11 > "$LOG/$trait.06.log" 2>&1 || { echo "   PRS-CS FAILED"; tail -3 "$LOG/$trait.06.log"; }; }
done
echo "[$(date +%T)] scoring"; bash $A/05_score_plink2.sh > "$LOG/05_scoring.log" 2>&1; tail -3 "$LOG/05_scoring.log"; echo "[$(date +%T)] 10 done"
