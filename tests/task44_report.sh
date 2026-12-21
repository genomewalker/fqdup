#!/bin/bash
set -euo pipefail
out=${1:?gate output}
printf 'Task 44 gate: %s\n' "$out"
printf 'status='; cat "$out/status.txt"
for data in dev pilot; do
 printf '\n%s: 34-cutoff checks\n' "$data"
 gawk 'BEGIN{FS=OFS="\t"}FNR>1{n++;if($NF!="PASS")bad++}END{print "merge_audits",n,"failures",bad+0}' "$out/$data/every-cutoff.tsv"
 gawk 'BEGIN{FS=OFS="\t"}FNR==1{if(!header++)print;next}$2=="0.316"{print} $NF!="PASS"{bad=1}END{exit bad}' "$out/$data"/L?-audit.tsv
 cat "$out/$data/residual.tsv" "$out/$data/coordinate-verdict.tsv"
done
printf '\nReal diagnostics (wall times informational):\n'
for data in ds ss; do
 cat "$out/$data-fire-summary.txt"
 for arm in parent candidate; do printf '%s %s ' "$data" "$arm"; cat "$out/$data-$arm-time.txt"; done
done
