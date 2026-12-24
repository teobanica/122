#!/bin/sh
# Regenerate every CPU table without overwriting the archived values.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for test in newton_census newton_trace_check reference rank_cpu newton2_offset; do
    echo "Running $test"
    "${CXX:-g++}" -std=c++17 -O3 "$test.cpp" -o "$tmp/$test"
    "$tmp/$test" > "$tmp/out"
    expected=$test.txt
    if [ "$test" = reference ]; then expected=cpu.txt; fi
    diff -u "$expected" "$tmp/out"
done
tail -n +2 gpu.txt | diff -u cpu.txt -
diff -u rank_cpu.txt rank_gpu.txt
for test in groups strata newton2_trace spectra5 check_newton; do
    echo "Running $test"
    python3 -B "$test.py" > "$tmp/out"
    expected=$test.txt
    if [ "$test" = check_newton ]; then expected=expected.txt; fi
    diff -u "$expected" "$tmp/out"
done
echo 'All CPU calculations reproduced. Archived CUDA tables match the CPU data.'
