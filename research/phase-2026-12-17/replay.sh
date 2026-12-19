#!/bin/bash
# Run under Linux or WSL from the source folder. Writes only a new directory.
set -euo pipefail
ulimit -c 0
cd "$(dirname "$0")"
out="$(mktemp -d)"
echo "work $out"
threads="${THREADS:-8}"
flags=(-std=c++20 -fopenmp -O3)
mode="${1:-smoke}"
if [ "$mode" = stress ]; then
  flags+=(-fsanitize=undefined -fno-sanitize-recover=undefined -D_GLIBCXX_ASSERTIONS)
fi
g++ "${flags[@]}" range.cpp -lmpfr -lgmpxx -lgmp -o "$out/range"
g++ "${flags[@]}" independent.cpp -lgmpxx -lgmp -o "$out/independent"
pair() {
  local name="$1" lo="$2" hi="$3" step="$4"
  "$out/range" "$lo" "$hi" "$step" 930 "$threads" "$out/$name.bin" >"$out/$name.txt"
  tail -1 "$out/$name.txt"
  "$out/independent" "$lo" "$hi" "$step" 930 "$threads" "$out/$name.bin" >"$out/$name-checked.txt"
  tail -1 "$out/$name-checked.txt"
  (cd "$out"; sha256sum "$name.bin")
}
case "$mode" in
  smoke|stress)
    pair small 4 20000 2
    pair worst 843632 843632 2
    pair old 1233482 1233482 2
    pair edge 4194284 4194304 2
    if [ "$mode" = stress ]; then
      pair limit 5999980 6000000 2
      pair coarse 1000000 6000000 10000
    fi
    python3 -B corrupt.py "$out"
    ;;
  full)
    pair main 4 1300000 2
    pair next 1300002 2200000 2
    pair wide 2200002 3000000 2
    pair top 3000002 4194304 2
    ;;
  *)
    echo "expected smoke, stress, or full" >&2
    exit 2
    ;;
esac
