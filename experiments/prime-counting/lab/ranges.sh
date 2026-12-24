#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-rerun}
mkdir -p "$out"
echo 'x,width,threads,seed,round,position,method,count,wall_ms,cpu_ms,alpha_upper' > "$out/ranges.csv"
for row in "1000000000000 1 10 30 100 300" "10000000000000 1 30 100 300 1000" "100000000000000 1 100 300 1000 3000"; do
  read -r x widths <<< "$row"
  for w in $widths; do
    ./bench "$x" "$((w*1000000))" 4 7 "$((11000+w))" sieve gourdon >> "$out/ranges.csv"
  done
done
