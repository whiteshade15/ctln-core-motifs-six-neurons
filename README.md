# The core motifs of combinatorial threshold-linear networks on six neurons

A directed graph is a *core motif* if its combinatorial threshold-linear network (CTLN) has a single fixed point, with all neurons active. Open question 7 of C. Curto and K. Morrison (arXiv:2301.12638) asks for a classification of core motifs, which was known up to five neurons. This repository gives the complete list for **six neurons**, up to isomorphism.

**Author:** Cyrus White (whiteshade15). **Read first:** [NOTE.md](NOTE.md).

> **AI disclosure.** The proof, the programs and the texts were produced by an AI assistant (Claude, by Anthropic) at the author's request, and re-checked by separate instances of the same assistant acting as reviewers. No human has checked the proof or refereed this work.

## Result

| neurons | graphs | core motifs for some legal parameters | for all legal parameters |
|---|---|---|---|
| 2 | 3 | 1 | 1 |
| 3 | 16 | 2 | 2 |
| 4 | 218 | 5 | 5 |
| 5 | 9,608 | 45 | 37 |
| **6** | 1,540,944 | **1,638** | **1,068** |

The counts for n = 5 were known. For the other 570 graphs on six vertices, being a core motif depends only on δ/ε, and changes at twelve exact values. For 444 of them one of these values is the plastic number 1.3247…

To our knowledge the list for n = 6 is new. At its own threshold a graph is not a core motif.

## The list: `core_motifs.csv`

- `n`: number of vertices. `edges`: `2>1` means an edge from 2 to 1.
- `code`: integer whose bit number i(n−1)+j′ is 1 if there is an edge j → i, with vertices numbered from 0 and j′ = j if j < i, j′ = j−1 if j > i. It is the smallest value over all relabellings.
- `type`: `all` (core motif for every δ/ε > 1) or `by_r` (depends on r = δ/ε).
- `intervals_of_r`: where the graph is a core motif; an open interval, endpoints rounded to seven decimals; `inf` means ∞.
- `threshold_polynomials`: one per threshold, in increasing order; coefficients in r, highest degree first. Each has exactly one real root r > 1. `-` means that there is no threshold.
- `gluing`: `clique`, `cyclic` or `connected` if the graph is such a union of smaller core motifs (Corollaries 6.9 and 6.10 of arXiv:2301.12638), tested in this order; `-` otherwise.
- `prime`: `yes` if the graph has no non-trivial module.

## Reproduce

Linux, g++ with OpenMP, Python 3 with `numpy` and `python-flint`. No randomness.

```
bash run_all.sh > out.txt && diff out.txt expected_output.txt
bash independent/run.sh > out2.txt && diff out2.txt independent/expected_output.txt
```

The first command recomputes `core_motifs.csv` in about two minutes on four cores. The second is an independent recomputation, about three minutes and a few gigabytes of memory.

## Files

- `filter.cpp`: enumeration and exact elimination. `exact.py`: exact decision. `full_support.py`: critical points inside the intervals. `stats.py`: counts and gluing rules. `write_list.py`: writes the list. `float_check.py`: floating-point check.
- `independent/`: a second program, of a different design, written by a reviewing agent before it read the first. Its comments are in French.

## Licence

Apache License 2.0, see [LICENSE](LICENSE) and [NOTICE](NOTICE).

Corrections and pointers to earlier work are welcome: please open an issue.
