#!/bin/bash
# 46d (copy of 46c without the three glycaemic traits).
cd /path/to/project; A=analyses/immune_prs; R=/path/to/envs/r44/bin/Rscript; DER="genetic_data/derived/immune_prs"

for t in citrate:GCST90301949:83416 hydroxybutyrate:GCST90301948:83416 GDF15:GCST90011998:21758 FGF21:GCST90274788:14743; do IFS=: read tr acc n <<< "$t"
  [ -s "$DER/sumstats/$tr.rds" ] || OPENBLAS_NUM_THREADS=2 $R $A/02_harmonise_sumstats.R $tr $acc quantitative NA NA $n > outputs/immune_prs/run/$tr.02.log 2>&1; echo "[$(date +%T)] 02 $tr: $(tail -1 outputs/immune_prs/run/$tr.02.log | cut -c1-200)"; done
while pgrep -f "04c_ldpred2_list.sh 1 14 mtDNA" > /dev/null; do sleep 60; done
bash $A/04c_ldpred2_list.sh 1 14 citrate hydroxybutyrate GDF15 FGF21
for tr in $(tail -n +2 $A/panel_energy.csv | cut -d, -f1); do bash $A/05_score_plink2.sh "$tr.ldpred2_auto"; done
$R $A/46b_assemble_energy_scores.R
echo "[$(date +%T)] chain done"
