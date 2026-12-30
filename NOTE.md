# The core motifs of combinatorial threshold-linear networks on six neurons

**Cyrus White (whiteshade15)**. 30 December 2026. Not refereed.

*AI disclosure.* The proof, the programs and this text were produced by an AI assistant (Claude, by Anthropic) at the author's request, and re-checked by separate instances of the same assistant acting as reviewers. No human has checked the proof or refereed this note.

## 1. The question

Let G be a directed graph on n vertices, without loops or multiple edges. The *combinatorial threshold-linear network* (CTLN) of G with parameters ε, δ, θ > 0 is

dx/dt = −x + [Wx + θ]₊, with W_ii = 0, W_ij = −1 + ε if j → i in G, and W_ij = −1 − δ if i ≠ j and j ↛ i.

The parameters are *legal* if ε < δ/(1+δ). FP(G) = FP(G, ε, δ) denotes the set of supports of the fixed points. G is a *core motif* for (ε, δ) if FP(G) = {{1, …, n}}: the only fixed point has all neurons active. Core motifs are of interest because they predict attractors of small CTLNs [PMMC].

Curto and Morrison [CM, Open question 7] ask to "classify all core motifs for CTLNs". They have a classification up to n = 5, "but beyond this little is known". For n = 5 they report 45 core motifs, of which 37 do not depend on the parameters. We treat n = 6.

A fixed point with support σ is called *strict* here if x_i > 0 for i ∈ σ and (Wx+θ)_k < 0 for k ∉ σ. In a nondegenerate CTLN, the usual assumption, every fixed point is strict.

## 2. Result

Put r = δ/ε. Legal parameters have r > 1, and every r > 1 occurs (Proposition 1).

**Theorem** (computer-assisted)**.**

1. Up to isomorphism, exactly 1,638 of the 1,540,944 directed graphs on six vertices are core motifs for at least one choice of legal parameters.
2. 1,068 of them are core motifs for every r > 1. For each of the other 570, the set of such r is a single open interval. The endpoints other than 1 and ∞ take exactly twelve values, the thresholds in the table below.
3. The file `core_motifs.csv` lists the 1,638 graphs with their intervals. At every point of these intervals the full support is a strict fixed point and no other fixed point exists.
4. The same computation gives 1, 2, 5, 45 core motifs for n = 2, 3, 4, 5, of which 1, 2, 5, 37 for every r > 1.

A graph is not a core motif at its own thresholds, so these intervals are exactly the sets of r for which the graphs are core motifs.

| r | root of | graphs |
|---|---|---|
| 1.0830248 | r⁵ + 2r⁴ + r³ − 2r² − 2r − 1 | 16 |
| 1.1322419 | r⁴ + 2r³ − r² − 2r − 1 | 19 |
| 1.2287671 | r⁵ + 2r⁴ + r³ − 3r² − 3r − 1 | 4 |
| 1.3247180 | r³ − r − 1 | 444 |
| 1.4756865 | 2r³ − 3r − 2 | 4 |
| 1.5050684 | r⁴ + r³ − 2r² − 2r − 1 | 3 |
| 1.7006172 | r⁵ + r⁴ − r³ − 4r² − 3r − 1 | 9 |
| 1.7692924 | r³ − 2r − 2 | 5 |
| 2.1478990 | r³ − r² − 2r − 1 | 50 |
| 2.3865083 | r⁵ − 3r³ − 5r² − 3r − 1 | 4 |
| 2.5115471 | r³ − r² − 3r − 2 | 11 |
| 3.3652300 | r³ − 2r² − 4r − 2 | 3 |

Two graphs have two thresholds and are counted twice, so the last column adds up to 572.

The most frequent threshold is the plastic number 1.3247180, the real root of r³ = r + 1. It is also the only threshold for n = 5, where it concerns 8 graphs. We have no conceptual explanation.

Some counts for n = 6, all from `stats.py`:

- Of the 570 graphs, 559 are core motifs exactly below a threshold, 9 exactly above one, and 2 exactly between two thresholds.
- For the common choice ε = 1/4, δ = 1/2 (r = 2) there are 1,145 core motifs; for r close to 1 there are 1,627, and for r large 1,077.
- 233 come from smaller core motifs by a gluing rule of [CM, Corollaries 6.9 and 6.10]: 46 clique unions, 16 cyclic unions, 171 connected unions that are neither. The other 1,405 come from none of these three rules. We did not test other rules, such as directional cycles [PLACM, SWL].
- All are strongly connected; 37 have no bidirectional edge; none is a tournament; 197 have uniform in-degree.

To our knowledge the list for n = 6 is new. Our search (arXiv, Zenodo, OpenAlex, GitHub, web, 29 and 30 December 2026) found no earlier list or count; this does not prove that there is none. The closest work we found is Jung [J], which reports a census of the same graphs for a different property, the stability of the fixed point with full support.

## 3. Proof

Let N be the matrix with N_ij = 1 if i ≠ j and j ↛ i, and 0 otherwise, J the all-ones matrix, and t = 1 + r. Then

I − W = (1−ε)J + ε(I + tN).

**Proposition 1.** A set σ is the support of a strict fixed point if and only if some z ∈ R^σ has all z_i > 0, (I + tN_σ)z = 1, and t Σ_{j∈σ} N_kj z_j > 1 for every k ∉ σ. Moreover FP(G) depends on (ε, δ) only through r. The values of r for legal parameters are exactly those with r > 1.

*This is not new in substance:* the condition on σ is a case of [G, Lemma 2.1], and that it depends only on δ/ε is used in [P]. The condition outside σ is [A, Proposition 6.1].

*Proof.* Let x be a strict fixed point with support σ and s = Σ x_i. On σ, (I−W)_σ x = θ1, so ε(I + tN_σ)x = c1 with c = θ − (1−ε)s. The left side is positive, so c > 0, and z = εx/c satisfies the equation. Conversely, given z > 0 with (I + tN_σ)z = 1, put c = θ/(1 + (1−ε)Σz_i/ε), which is positive since ε < 1, and x = cz/ε; then (I−W)_σ x = θ1. For k ∉ σ, in both directions, (Wx+θ)_k = θ − (1−ε)s − εtΣ_j N_kj x_j = c(1 − tΣ_j N_kj z_j). Finally, for δ = rε the condition ε < δ/(1+δ) reads 1 + rε < r, that is ε < (r−1)/r, which has solutions ε > 0 exactly when r > 1. The same computation with ≥ in place of > describes all fixed points, so FP(G) itself depends on (ε, δ) only through r. ∎

Write z_i = P_i/D by Cramer's rule, with D = det(I + tN_σ), and q_k = tΣ_j N_kj P_j − D for k ∉ σ. These are integer polynomials in t. At t = 0 they equal D = 1, P_i = 1, q_k = −1, so none is identically zero. Hence, for given G, all but finitely many t are non-critical, meaning that no D, P_i or q_k of any σ vanishes. At a non-critical t, σ is the support of a strict fixed point if and only if D, all P_i and all q_k have the same sign, and there are no other fixed points.

*Enumeration.* `filter.cpp` builds the isomorphism classes by adding one vertex at a time and keeping the least code over all relabellings. It finds 3, 16, 218, 9,608 and 1,540,944 classes for n = 2, …, 6, in agreement with OEIS A000273.

*Elimination.* In exact integer arithmetic, `filter.cpp` discards a graph if some proper σ has D, P_i and q_k of the same constant sign for all t > 2, or if two of the P_i of the full support have opposite constant signs. The constant sign is certified by the coefficients of p(2+s). Such a graph is a core motif for no non-critical t. This leaves 2,078 graphs for n = 6.

*Decision.* For each remaining graph, `exact.py` factors all the polynomials, isolates their roots t > 2 by Sturm sequences, and evaluates the exact signs at one rational point between consecutive roots. All signs are constant between two roots, so this decides every non-critical t.

*Critical points inside the intervals.* `full_support.py` checks, exactly, that no root of D or P_i of the full support lies inside an interval of the list; so the full support stays a strict fixed point there. No proper σ with D ≠ 0 can be the support of a strict fixed point at such a point, since it would remain one nearby. The independent program described below checks in addition that at these points no proper σ satisfies the conditions with weak inequalities outside σ, and that no σ has all its Cramer numerators zero, which is necessary for the linear system of a singular σ to have a solution. So the full support is the only fixed point there.

*Thresholds and other critical points.* For fixed G, the set of r > 1 with FP(G) = {{1, …, n}} is open. Indeed, let r_k → r₀ > 1 be such that FP(G) contains a proper subset of {1, …, n} at every r_k. Fix ε < (r₀−1)/r₀ and put δ_k = r_k ε; these parameters are legal for large k. Since ε < 1, all entries of W are ≤ 0, so every fixed point satisfies 0 ≤ x_i ≤ θ. After passing to a subsequence, fixed points with one and the same proper support σ converge to a fixed point at r₀, whose support is contained in σ and is not empty, because 0 is not a fixed point. So FP(G) contains a proper subset at r₀ too. Now, between two consecutive critical points where G is not a core motif, the number of fixed points is odd (checked by the programs), so one of them has proper support. Hence G is not a core motif at the endpoints of its interval, nor at any critical point outside it. ∎

## 4. Verification

- For n = 5 the counts 45 and 37 of [CM] are recovered.
- In every cell between critical points the number of fixed points is odd, as it must be in a nondegenerate CTLN. The programs check this.
- `independent/` was written by a reviewing agent before it read the main programs. It enumerates full orbits on the 2^30 labelled graphs, uses no elimination step, decides all 1,540,944 graphs, and orders the roots with certified ball arithmetic. It gives the same 1,638 graphs and the same intervals.
- `float_check.py` solves the linear systems with W(ε, δ) in floating point on all classes, for 18 pairs (ε, δ). The lists agree. It reuses the enumeration and the thresholds of the main programs, so it only checks the decisions.

## 5. Weakest points

- The programs and the independent check were both written by instances of the same AI assistant. Nothing is formalized in a proof assistant.
- The graphs are compared with the published classification for n = 5 by number only, not one by one.
- The field is active and our search for earlier work may have missed something.

## References

- [A] Anonymous, *Six is minimal: exact certification and infinite families of stable nonclique CTLNs*, version 1.1 (2026), Zenodo 23089682.
- [CM] C. Curto, K. Morrison, *Graph rules for recurrent neural network dynamics: extended version*, arXiv:2301.12638.
- [G] J. Geneson, *A six-neuron counterexample to the target-free clique conjecture*, arXiv:2607.21396.
- [J] H. C. Jung, *Stable full-support equilibria in three six-vertex nonclique networks*, Zenodo 24978814.
- [P] D. D. Poindexter, Jr, *The six-neuron counterexample to the target-free clique conjecture is minimal*, Zenodo 21747508.
- [PLACM] C. Parmelee, J. Londoño Álvarez, C. Curto, K. Morrison, *Sequential attractors in combinatorial threshold-linear networks*, arXiv:2107.10244.
- [PMMC] C. Parmelee, S. Moore, K. Morrison, C. Curto, *Core motifs predict dynamic attractors in combinatorial threshold-linear networks*, PLoS ONE (2022), doi:10.1371/journal.pone.0264456, arXiv:2109.03198.
- [SWL] G. Sun, Z. Wang, C. Liang, *Fixed points on simply-embedded directional cycles*, Zenodo 25709193 (only the abstract was read).
