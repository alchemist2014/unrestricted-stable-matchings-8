#!/bin/sh
# Rebuild every input to the rational certificate. Workspace is ephemeral.
set -eu
here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
for name in five six frontiers; do
    "${CXX:-c++}" -std=c++17 -O3 "$here/$name.cpp" -o "$work/$name"
done
"$work/five" > "$work/five.txt"
"$work/six" 6 > "$work/six.txt"
python3 -B "$here/certificate.py" "$work/five.txt" "$work/six.txt"
for group in 4 6 8; do
    "$work/frontiers" "$group" > "$work/frontier-$group.txt"
done
python3 - "$work" <<'PY'
from pathlib import Path
import sys

for size, words, maximum in [(4,24676032,268),(6,423456,250),(8,3834048,268)]:
    outcome=(Path(sys.argv[1])/f'frontier-{size}.txt').read_text().splitlines()[-1]
    assert outcome == f'words {words} maximum {maximum}', (size, outcome)
    print(f'First group of {size}: {outcome}')
PY
