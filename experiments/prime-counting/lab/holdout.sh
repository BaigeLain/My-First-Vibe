#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-rerun}
mkdir -p "$out"
echo 'x,width,threads,seed,round,position,method,count,wall_ms,cpu_ms,alpha_upper' > "$out/holdout.csv"
for x in 2250000000071 9000000000103 49000000000037; do
  root=$(python3 -c "import math; print(math.isqrt($x))")
  for k in 25 75 125 400; do
    ./bench "$x" "$((k*root))" 4 7 "$((13000+k))" sieve gourdon >> "$out/holdout.csv"
  done
done
