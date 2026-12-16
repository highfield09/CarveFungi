#!/usr/bin/env bash
# Split + first-pass clean of the v3.8 CarveFungi ensembles for all three yeasts.
# Same steps and same sbmltools build as 19_sbml_cleaning_v3 (v2.21), so the two
# cleaned sets are directly comparable.
set -euo pipefail
cd "${PROJECT:?set PROJECT to the project root}"
export TMPDIR=$HOME/.tmp/jobs; mkdir -p "$TMPDIR"
PH=29_sbml_cleaning_v38; S=sbml_tools/bin/sbmltools
mkdir -p $PH/logs

for sp in 1337_KL 5411_YL 4204_GC; do
  d=28_carvefungi_v38/$sp
  src=$(ls $d/${sp}--*.sbml)
  sc=$d/${sp}_annotations.csv
  mkdir -p $PH/00_input_models/$sp
  cp --reflink=never -p "$src" $PH/00_input_models/$sp/
  cp --reflink=never -p "$sc" $PH/00_input_models/$sp/${sp}_annotations.csv

  for pair in "$PH/00_input_models/$sp/$(basename "$src")|$src|v3.8 CarveFungi ensemble (batch_20261214T152406, upstream 51834cb)" \
              "$PH/00_input_models/$sp/${sp}_annotations.csv|$sc|CarveFungi reaction scores of the same v3.8 run (member objective)"; do
    IFS='|' read -r f s why <<<"$pair"
    printf "%s\tfungal\t%s\t%s\t%s\t%s\t%s\n" "$sp" "$f" "$s" \
      "$(sha256sum "$f"|cut -d' ' -f1)" "$(date -r "$s" +%F_%H:%M)" "$why" >> $PH/MANIFEST.tsv
  done

  echo "=== split $sp ==="
  $S split $PH/00_input_models --only $sp --all --out $PH/01_split_members 2>&1 | tee $PH/logs/split_${sp}.log
  # sbmltools writes the SELECTED member (best objective) with its own index,
  # which is #0 for some ensembles and not for others - glob it, don't assume.
  m=$(ls $PH/01_split_members/${sp}__*__member*.sbml | head -1)
  echo "=== clean $sp ($(basename "$m")) ==="
  $S clean "$m" --out $PH/02_cleaned 2>&1 | tee $PH/logs/clean_${sp}.log | tail -6
done
echo DONE
