#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-rerun}
mkdir -p "$out"
header='x,width,threads,seed,round,position,method,count,wall_ms,cpu_ms,alpha_upper'
echo "$header" > "$out/prefix.csv"
for t in 1 4; do
  ./bench 1000000000000 0 "$t" 9 9001 meissel lehmer lmo dr gourdon >> "$out/prefix.csv"
  ./bench 10000000000000 0 "$t" 7 9002 meissel lehmer lmo dr gourdon >> "$out/prefix.csv"
  ./bench 100000000000000 0 "$t" 5 9003 lmo dr gourdon >> "$out/prefix.csv"
done
