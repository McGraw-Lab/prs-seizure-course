#!/bin/bash
# Download GWAS Catalog summary statistics for the immune PRS panel.
cd /path/to/reference/gwas_sumstats
tail -n +2 /path/to/project/analyses/immune_prs/panel.csv | cut -d, -f1,3 | while IFS=, read trait acc; do
  n=${acc#GCST}; w=${#n}; lo=$(( (10#$n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 )); rng=$(printf "GCST%0${w}d-GCST%0${w}d" $lo $hi)
  base="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/$rng/$acc"; mkdir -p $acc; cd $acc
  echo "[$(date +%T)] $trait $acc"
  hfile=$(curl -s "$base/harmonised/" | grep -o 'href="[^"]*\.h\.tsv\.gz"' | head -1 | sed 's/href="//; s/"//')
  if [ -n "$hfile" ]; then [ -s "$hfile" ] || curl -s -O "$base/harmonised/$hfile"; echo "  harmonised $hfile $(stat -c %s "$hfile" 2>/dev/null)"; echo "$hfile" > CHOSEN
  else tfile=$(curl -s "$base/" | grep -o 'href="[^"]*\.\(tsv\|txt\)\(\.gz\)\?"' | grep -v -i "readme\|meta" | head -1 | sed 's/href="//; s/"//'); [ -n "$tfile" ] && { [ -s "$tfile" ] || curl -s -O "$base/$tfile"; echo "  top-level $tfile $(stat -c %s "$tfile" 2>/dev/null)"; echo "$tfile" > CHOSEN; } || echo "  NOTHING FOUND at $base"; fi
  curl -s "$base/" | grep -o 'href="[^"]*"' | sed 's/href="//; s/"//' | grep -v "^?" > LISTING
  cd ..
done
echo "[$(date +%T)] all done"
