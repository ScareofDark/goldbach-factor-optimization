#!/usr/bin/env bash
# Requires a 64-bit GMP build, MPFR, g++ and GNU/Linux. No network access.
set -euo pipefail
cd "$(dirname "$0")"
ulimit -c 0
bits="${1:-27}"
[[ "$bits" =~ ^(1[2-9]|2[0-7])$ ]]
work=$(mktemp -d)
trap 'rm -f "$work/scan" "$work/replay" "$work/coeff" "$work/run.txt" && rmdir "$work"' EXIT
g++ -O3 -Wall -Wextra -std=c++20 -DBITS="$bits" scan.cpp -lmpfr -lgmp -o "$work/scan"
g++ -O3 -Wall -Wextra -std=c++20 -DBITS="$bits" replay.cpp -lgmp -o "$work/replay"
"$work/scan" "$work/coeff" | tee "$work/run.txt"
if [[ $bits == 27 ]]; then
    diff -u <(tr -d '\r' <scan.txt) "$work/run.txt"
fi
"$work/replay" "$work/coeff"
