#!/bin/bash
# Parallel orchestrator (replaces the serial 10 for throughput on 16 cores).
A=/path/to/project/analyses/immune_prs; DER="/path/to/project/genetic_data/derived/immune_prs"; LOG=/path/to/project/outputs/immune_prs/run; mkdir -p "$LOG"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 A DER LOG
ready() { tail -n +2 $A/panel.csv | while IFS=, read trait group acc author year type nca nco ntot note; do d=/path/to/reference/gwas_sumstats/$acc; [ -s "$d/CHOSEN" ] && [ -s "$d/$(cat $d/CHOSEN)" ] || continue; pgrep -f "curl -s -C - -o $(cat $d/CHOSEN)" > /dev/null && continue; echo "$trait,$acc,$type,${nca:-NA},${nco:-NA},${ntot:-NA}"; done; }
harm() { IFS=, read trait acc type nca nco ntot <<< "$1"; [ -s "$DER/sumstats/$trait.rds" ] && return; echo "[$(date +%T)] 02 $trait"; /path/to/envs/r44/bin/Rscript $A/02_harmonise_sumstats.R $trait $acc $type $nca $nco $ntot > "$LOG/$trait.02.log" 2>&1 || { echo "   02 FAILED $trait"; tail -2 "$LOG/$trait.02.log"; }; }
ldp() { trait=$1; [ -s "$DER/sumstats/$trait.rds" ] || return; [ -s "$DER/weights/$trait.ldpred2_auto.txt" ] && return; echo "[$(date +%T)] 04 $trait"; /path/to/envs/r44/bin/Rscript $A/04_ldpred2_auto.R $trait 4 > "$LOG/$trait.04.log" 2>&1 || { echo "   04 FAILED $trait"; tail -2 "$LOG/$trait.04.log"; }; }
las() { trait=$1; [ -s "$DER/sumstats/$trait.rds" ] || return; [ -s "$DER/weights/$trait.lassosum.txt" ] && return; echo "[$(date +%T)] 07 $trait"; env R_LIBS_USER=/path/to/home/R/x86_64-pc-linux-gnu-library/4.3 Rscript $A/07_lassosum.R $trait 4 > "$LOG/$trait.07.log" 2>&1 || { echo "   07 FAILED $trait"; tail -2 "$LOG/$trait.07.log"; }; }
prs() { trait=$1; [ -s "$DER/sumstats/$trait.rds" ] || return; [ -s "$DER/weights/$trait.prscs.txt" ] && return; echo "[$(date +%T)] 06 $trait"; bash $A/06_prscs.sh $trait 11 > "$LOG/$trait.06.log" 2>&1 || { echo "   06 FAILED $trait"; tail -2 "$LOG/$trait.06.log"; }; }
export -f harm ldp las prs
echo "[$(date +%T)] stage 1 harmonise"; ready | xargs -P 3 -I{} bash -c 'harm "{}"'
TR=$(ready | cut -d, -f1)
echo "[$(date +%T)] stage 2 LDpred2 (P3 x 4 cores) + lassosum (P1 x 4 cores)"; (echo "$TR" | xargs -P 3 -I{} bash -c 'ldp {}') & (echo "$TR" | xargs -P 1 -I{} bash -c 'las {}') & wait
echo "[$(date +%T)] stage 3 PRS-CS"; echo "$TR" | xargs -P 1 -I{} bash -c 'prs {}'
echo "[$(date +%T)] stage 4 scoring"; bash $A/05_score_plink2.sh > "$LOG/05_scoring.log" 2>&1; grep -c scored "$LOG/05_scoring.log"; echo "[$(date +%T)] 10b done"
