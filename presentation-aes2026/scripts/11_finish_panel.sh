#!/bin/bash
# End-of-batch orchestrator. Waits for the serial LDpred2 run (04c) and its retry pass (04f), then adds a second PRS-CS worker.
A=/path/to/project/analyses/immune_prs; O=/path/to/project/outputs/immune_prs; R=/path/to/envs/r44/bin/Rscript; cd /path/to/project
until grep -q "04c done" $O/04e_serial.log; do sleep 120; done; echo "[$(date +%T)] 04c done"
sleep 30; until [ -s $O/04f_retry.log ] && { grep -q "04c done" $O/04f_retry.log || ! grep -q "second pass for: [a-z]" $O/04f_retry.log; }; do sleep 120; done; echo "[$(date +%T)] 04f done"
bash $A/06b_prscs_available.sh 8 > $O/06c_second.log 2>&1 &
W2=$!; echo "[$(date +%T)] second PRS-CS worker started (pid $W2)"
while pgrep -f "[0]6b_prscs_available.sh" > /dev/null; do sleep 180; done; echo "[$(date +%T)] all PRS-CS workers finished"
grep -h "FAILED" $O/06a_early.log $O/06c_second.log $O/04e_serial.log $O/04f_retry.log 2>/dev/null | sort -u
bash $A/05_score_plink2.sh > $O/05_scoring_final.log 2>&1; echo "[$(date +%T)] 05: $(grep -c scored $O/05_scoring_final.log) scored, $(grep -c FAILED $O/05_scoring_final.log) failed"
$R $A/08_assemble_scores.R > $O/08_final.log 2>&1 && echo "[$(date +%T)] 08 ok" || { echo "08 FAILED"; tail -5 $O/08_final.log; exit 1; }
$R $A/09_associations.R > $O/09_final.log 2>&1 && echo "[$(date +%T)] 09 ok" || { echo "09 FAILED"; tail -5 $O/09_final.log; exit 1; }
echo "[$(date +%T)] 11 done"
