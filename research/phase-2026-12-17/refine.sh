#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
src="$1"
out="$2"
threads="$3"
shift 3
mkdir -p "$out"
g++ -std=c++20 -O3 -fopenmp refine.cpp -lmpfr -lgmpxx -lgmp -o "$out/tighten"
g++ -std=c++20 -O3 -fopenmp -DCHECK refine.cpp -lgmpxx -lgmp -o "$out/confirm"
for name in "$@"; do
    case "$name" in
        main) lo=4; hi=1300000;;
        next) lo=1300002; hi=2200000;;
        wide) lo=2200002; hi=3000000;;
        top) lo=3000002; hi=4194304;;
        *) exit 2;;
    esac
    test ! -e "$out/$name.refined"
    "$out/tighten" "$lo" "$hi" "$threads" "$src/$name.bin" "$out/$name.refined" >"$out/$name-tight.txt"
    "$out/confirm" "$lo" "$hi" "$threads" "$src/$name.bin" "$out/$name.refined" >"$out/$name-confirmed.txt"
    (cd "$out"; sha256sum "$name.refined"; grep -E '^(select|summary|miss)' "$name-confirmed.txt")
done
