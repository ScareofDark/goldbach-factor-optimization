#!/bin/bash
set -euo pipefail
ulimit -c 0
cd "$(dirname "$0")"
out="$(mktemp -d)"
echo "work $out"
args=(-std=c++20 -fopenmp -O3)
for step in actual larger parity; do
    case "$step" in
        actual) g++ "${args[@]}" actual.cpp -lmpfr -lgmpxx -lgmp -o "$out/$step";;
        larger) g++ "${args[@]}" -DWIDE actual.cpp -lmpfr -lgmpxx -lgmp -o "$out/$step";;
        parity) g++ "${args[@]}" parity.cpp -lgmpxx -lgmp -o "$out/$step";;
    esac
    "$out/$step" >"$out/$step.txt"
    diff -u <(sed -E 's/ [0-9]+\.[0-9]+$//' "$step.txt") <(sed -E 's/ [0-9]+\.[0-9]+$//' "$out/$step.txt")
    echo "matched $step"
done
