#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
ulimit -c 0
out="$(mktemp -d)"
g++ -O3 -std=c++20 precision.cpp -lmpfr -lgmpxx -lgmp -o "$out/precision"
python3 -B - <<'PY' | "$out/precision"
import json
rows=json.load(open('../shared-2026-12-16/minima.json'))['rows']
print(*next(x for x in rows if x['N']==843632)['flips'])
PY
