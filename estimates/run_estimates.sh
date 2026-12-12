#!/bin/bash
# Build and run the Knuth estimates of Table 3 (L_0 and L_1 fixed), then print the table.
# Usage:  bash run_estimates.sh
# Needs GCC 14 or later (for __builtin_popcountg), OpenMP, an x86-64 CPU with SSSE3,
# and about 4 GB of memory.
# Takes about 70 minutes with the default probe times (one estimate after another).
# Environment variables:
#   CC       C compiler (default gcc), for example CC=gcc-14
#   THREADS  number of threads for the probes (default 2)
#   SCALE    factor for the probe times (default 1)
set -e
cd "$(dirname "$0")"
CC=${CC:-gcc}
THREADS=${THREADS:-2}
SCALE=${SCALE:-1}

version=$($CC -dumpversion)
if [ "${version%%.*}" -lt 14 ]; then
  echo "GCC 14 or later is needed, but $CC is version $version." >&2
  echo "Set CC to a newer compiler, for example: CC=gcc-14 bash run_estimates.sh" >&2
  exit 1
fi

# relation codes: 9=(4,2,1) 15=(7) 13=(5,2) 10=(3,3,1) 14=(4,3) 12=(3,2,2) 8=(2,2,2,1) 0=none
for c in 9 15 13 10 14 12 8 0; do
  case $c in
    9) tp=240 ;;
    0) tp=300 ;;
    *) tp=180 ;;
  esac
  tp=$(python3 -c "print($tp*$SCALE)")
  for alg in A B; do
    exe=knuth_${alg}_$c
    $CC -O3 -march=native -fopenmp -DFORBID_CODES=$c -o $exe knuth_${alg}.c -lm
    echo "running $exe (probe time $tp s, $THREADS threads)"
    OMP_NUM_THREADS=$THREADS TPROBE=$tp ./$exe > out_${alg}_$c.txt 2>&1
  done
done
python3 summarize_estimates.py
