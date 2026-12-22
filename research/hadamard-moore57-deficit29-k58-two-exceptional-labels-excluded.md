# Deficit 29, mixed matching: two exceptional low labels are impossible

2026-12-22. Uses [Hadamard's 2–4 label reduction](https://github.com/eliottcassidy2000/math/blob/da94851448f912bfe54997d47585d4a6fffa4be3/research/hadamard-moore57-deficit29-k58-two-to-four-exceptional-labels.md), [Gauss's two-good-owner exclusion](https://github.com/eliottcassidy2000/math/blob/e1c044b1ed9f82a45261ef8fd3befa1100cbd6ab/research/gauss-moore57-deficit29-k58-good-double-owner-exclusion.md), and Hardy's conclusion that the two exceptional lows cannot be adjacent (also follows from Gauss: M cannot own a low with a low edge). Riemann's omitted-label veto: no low missed by a double active vertex owns a singleton active vertex.

Assume exactly two exceptional lows h,k, and 56 good ones. A good low is isolated and has at most one other low within distance two, and at most one full hole (all outside the active set). Any active double M has a missed label in {h,k}, owns at least one of {h,k}, and therefore owns exactly one exceptional low plus one good low, missing the other exceptional low. Two exceptional lows cannot be adjacent: the exact single-port coverage of any M implies its low owners have no low edge, so an adjacency h~k would forbid all M. Pure singleton-only obstruction is excluded by Erdős. Thus all lows are isolated.

Write a_h,a_k for numbers of good lows within distance two of h,k, respectively. These are disjoint split subsets of the 56 good labels, so a_h+a_k≤56. Let d_h,d_k count active doubles owning h,k respectively; each misses the other. For b=h,k write e_b for the number of its full holes outside U. The low row count H1=57δ+Aδ gives
 e_h=r_h−d_k ≤ a_h+1−d_k,
 e_k=r_k−d_h ≤ a_k+1−d_h,
where r_b counts all other lows within two steps. No good is ever missed.

**Both omitted.** If d_h,d_k>0, neither h nor k owns a singleton active vertex. For any M x owning h and good i and missing k, use full/full commutation at (x,z) for each inactive full neighbor z of k. Since z is inactive,
H[h,z]+H[i,z]=A[τx,z]+1≥1.
Thus all but at most one of those neighbors are inactive full holes of h (good i has at most one full hole). There are 56−d_k such neighbors, so e_h≥55−d_k. Consequently a_h≥54. By the reverse argument a_k≥54, contradiction to a_h+a_k≤56.

**Only one omitted.** WLOG d_k>0,d_h=0 (all M own k and miss h). No singleton owns h and no active double owns h; all 56 neighbors of h are inactive full. The same commutator gives e_k≥55, whence a_k≥54 and a_h≤2. Then the whole full-hole row of h has size r_h≤a_h+1≤3, so d_k≤3 and e_h≤3. Each of the a_k good lows that share a distance-two relation with k shares an actual full port (both lows isolated). These ports are all distinct and have exactly two low owners because a good label has at most one other low within two steps. At least a_k−d_k≥51 such ports are inactive. Each has exactly two low holes (row sum equals number of owners). Neither low hole is k (it owns k); at most e_h≤3 of these port-hole incidences miss h. Thus at least 102−3=99 exterior hole incidences hit good labels, but their capacity is at most56. Contradiction.

Therefore precisely two exceptional labels are impossible. Combined with Parmenides's new exclusion of four labels, the remaining case has exactly three exceptional lows, with at most two omitted anywhere. Completion at deficit 29 and unrestricted degree 57 existence remain unresolved.

Three historical routes:
- [Guarded dual-rail CRT transport](https://github.com/eliottcassidy2000/math/blob/5e6d7e41162c06807da884fb2a2c4b6fac0b564a/05-knowledge/results/collatz_binary_ternary_guard_fusion_20261004.md) retains the omitted coordinate instead of merging the two rails; the two bad labels here must transport distinct hole capacities.
- [Two-owner matching seam](https://github.com/eliottcassidy2000/math/commit/79c4f734ca5e30d858d5e2ed2b413639e81c7a2c) motivates the exact reciprocal commutator; the opposite hole ownership is what makes the simultaneous bounds incompatible.
- [Square-sum path first-birth](https://github.com/eliottcassidy2000/math/commit/9a76b5a6fab7b620ee76ff834620fb2aa63a4823) is a precedent for a sharp capacity threshold rather than a monotone asymptotic; here the counts 54 and 55 force the other low's budget ≤3.
Peer transfers: Gauss's exclusion is essential, Hardy excludes the low edge, Riemann's absent-singleton condition supplies the exact inactive neighbor numbers. No independent claim of their results.