#!/bin/bash
# Parallel version of 01.
one() { trait=$1; acc=$2; n=${acc#GCST}; w=${#n}; lo=$(( (10#$n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 )); rng=$(printf "GCST%0${w}d-GCST%0${w}d" $lo $hi)
  base="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/$rng/$acc"; d=/path/to/reference/gwas_sumstats/$acc; mkdir -p $d; cd $d
  [ -s CHOSEN ] && [ -s "$(cat CHOSEN)" ] && { echo "[$(date +%T)] $trait $acc already present"; return; }
  curl -s "$base/" | grep -o 'href="[^"]*"' | sed 's/href="//; s/"//' | grep -v "^?" > LISTING
  hfile=$(curl -s "$base/harmonised/" | grep -o 'href="[^"]*\.h\.tsv\.gz"' | head -1 | sed 's/href="//; s/"//')
  if [ -n "$hfile" ]; then curl -s -C - -o "$hfile" "$base/harmonised/$hfile"; echo "$hfile" > CHOSEN; echo "[$(date +%T)] $trait $acc harmonised $hfile $(stat -c %s "$hfile")"
  else tfile=$(grep -i '\.\(tsv\|txt\)\(\.gz\)\?$' LISTING | grep -v -i "readme\|meta\|md5" | head -1); if [ -n "$tfile" ]; then curl -s -C - -o "$tfile" "$base/$tfile"; echo "$tfile" > CHOSEN; echo "[$(date +%T)] $trait $acc top-level $tfile $(stat -c %s "$tfile")"; else echo "[$(date +%T)] $trait $acc NOTHING FOUND"; fi; fi; }
export -f one
tail -n +2 /path/to/project/analyses/immune_prs/panel.csv | cut -d, -f1,3 | tr ',' ' ' | xargs -P 5 -n 2 bash -c 'one "$0" "$1"'
echo "[$(date +%T)] all done"
