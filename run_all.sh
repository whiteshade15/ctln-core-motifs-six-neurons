#!/bin/bash
# Needs g++ with OpenMP, Python 3, numpy, python-flint. About two minutes on four cores. Deterministic.
set -e
cd "$(dirname "$0")"
g++ -O3 -march=native -fopenmp filter.cpp -o filter
for n in 2 3 4 5 6; do ./filter $n r$n.txt all$n.bin 2>/dev/null; python3 exact.py $n r$n.txt e$n.json; done
python3 stats.py
python3 full_support.py
python3 write_list.py
sha256sum core_motifs.csv
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 float_check.py
