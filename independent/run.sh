#!/bin/bash
# Independent recomputation of core_motifs.csv. About three minutes on four cores; about 3 GB of memory.
set -e
cd "$(dirname "$0")"
g++ -O3 -march=native -fopenmp classes.cpp -o classes
for n in 2 3 4 5 6; do ./classes 1 $n; python3 roots.py $n; ./classes 2 $n; done 2>&1
python3 compare.py
