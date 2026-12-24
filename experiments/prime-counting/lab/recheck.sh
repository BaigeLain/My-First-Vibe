#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-rerun}
mkdir -p "$out"
echo 'x,width,threads,seed,round,position,method,count,wall_ms,cpu_ms,alpha_upper' > "$out/recheck.csv"
for x in 49000000000037 9000000000103 2250000000071; do
  root=$(python3 -c "import math; print(math.isqrt($x))")
  for k in 400 125 105 95 75 25; do
    ./bench "$x" "$((k*root))" 4 7 "$((15000+k))" gourdon sieve >> "$out/recheck.csv"
  done
done
