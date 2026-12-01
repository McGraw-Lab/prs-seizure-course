#!/bin/bash
# Run 02 for every panel trait whose download is complete and that has no harmonised rds yet (safe to re-run).
A=/path/to/project/analyses/immune_prs; DER="/path/to/project/genetic_data/derived/immune_prs"; LOG=/path/to/project/outputs/immune_prs/run; mkdir -p "$LOG"
tail -n +2 $A/panel.csv | while IFS=, read trait group acc author year type nca nco ntot note; do
  d=/path/to/reference/gwas_sumstats/$acc; [ -s "$d/CHOSEN" ] && [ -s "$d/$(cat $d/CHOSEN)" ] || continue; pgrep -f "curl -s -C - -o $(cat $d/CHOSEN)" > /dev/null && continue; [ -s "$DER/sumstats/$trait.rds" ] && continue
  echo "[$(date +%T)] $trait"; /path/to/envs/r44/bin/Rscript $A/02_harmonise_sumstats.R $trait $acc $type "${nca:-NA}" "${nco:-NA}" "${ntot:-NA}" > "$LOG/$trait.02.log" 2>&1 || { echo "   FAILED"; tail -2 "$LOG/$trait.02.log"; }
done; echo "[$(date +%T)] 02b done"
