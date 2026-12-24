#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-rerun}
mkdir -p "$out"
echo 'x,width,threads,seed,round,position,method,count,wall_ms,cpu_ms,alpha_upper' > "$out/alpha.csv"
for x in 1000000000000 10000000000000 100000000000000; do
  ./bench "$x" 0 4 7 14001 lmo a1 a1.5 a2 a3 a5 a8 >> "$out/alpha.csv"
done
