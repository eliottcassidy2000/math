# Mantel threshold for three-survivor report alphabets

Extend the [three-of-six exact frontier](correlated-three-of-six-mask-full-report-budget.md) to a uniform three-of-n retained-position mask. Other positions are silently replaced under the independent null. Let L=binom(n,3), D=binom(n,2), and B be the number of metadata symbols. For even n≥12 or odd n≥17, the smallest alphabet reaching the linear score-variance ceiling is exactly
```
B0 = binom(n,2) − floor(n²/4).
```
For B0≤B≤L the optimal retained fraction of the original pair-score variance is
```
(1+2B/L)/D.
```
For B<B0 the expression is a strict upper bound. At the threshold, up to relabeling, every optimal bank is based on a balanced bipartition of the n positions: one named pair inside a shore per symbol. A triple may be assigned to any of its eligible internal pairs. These are arbitrary metadata symbols, not a statement about named-question decision trees.

## The score ceiling is a clique partition problem

Represent a retained triple S by its edge indicator z_S∈{0,1}^D. Conditioning the partner score on the report multiplies each pair kernel by its posterior joint-survival probability. Different position pairs have uncorrelated centered kernels as in the three-of-six calculation, so the retained fraction is E||E[z_S|report]||²/D. A deterministic cell of s masks contributes (1/s) Σ_(S,T in cell) <z_S,z_T> to the numerator before dividing by L. The diagonal overlap is 3; different triples have overlap at most 1, with equality iff they share a pair. The cell ceiling is therefore s+2, attained exactly when the cell is a clique in the Johnson graph of triples. Summing yields the formula. The squared-norm perspective is convex in randomized assignments, so if no deterministic partition attains the ceiling neither does any randomized bank.

Every clique of triples either shares a fixed pair (a star) or is contained in the four triples on some four positions (a top). To see this, start with two triples abc and abd. A third without ab must be acd or bcd. Its presence prevents any triple containing ab from going outside abcd; any other member without ab is already forced into abcd. A one- or two-element clique may be treated as a star.

## The threshold is exact for the stated ranges

A balanced bipartition guarantees every triple has a same-shore pair. Taking a star cell for each internal pair, assign each triple to any eligible pair; every pair obtains at least one triple by taking its third position in the other shore. This attains B0, and further splitting cells attains every larger budget up to L.

For the lower bound, suppose a ceiling partition uses s distinct star centers. Remove their pair edges from K_n and call the resulting graph G. Each remaining triangle is a triple that could not go to a star cell, so it requires one of the top cells, each of which covers at most four such triples. If s<B0, write e=B0−s≥1 and m=e+floor(n²/4) for the edge count of G. With Δ_i its degrees and T its triangle count, common neighbors of u,v on an edge number at least Δ_u+Δ_v−n, hence
```
3T ≥ sum_i Δ_i² − nm ≥ 4m²/n − nm.
```
For even n≥12, this yields T>ne/3≥4e. For odd n≥17, it yields T>n(e−1/4)/3≥ne/4>4e. So the tops needed number strictly more than e, and the total number of cells is strictly greater than B0. If s>B0 the bound is immediate. At equality necessarily s=B0 and no tops are used, and G must be triangle-free with floor(n²/4) edges. To see its rigidity directly, take the neighbor set of a maximum-degree vertex as one shore, independent by triangle-freeness. The degree sum of the other shore bounds m by Δ(n−Δ)≤floor(n²/4); equality forces both shores independent and all cross edges present. This is precisely the balanced construction above.

This extends the low-budget finite census only at the linear ceiling. It does not determine the sub-threshold curve for these larger n or sharpen the first gap between arbitrary metadata and membership trees.

## Exact named-question tree threshold, for every survivor count

A deterministic membership-query tree can hit the linear cell ceiling for a uniform k-of-n mask exactly when every leaf is a clique of k-sets with intersections of size at least k−1. For k≥2 this is the equality condition in the same calculation: the diagonal overlap is binom(k,2), the maximum distinct overlap is binom(k−1,2).

Along any branch, the still-possible masks are the k' remaining members chosen freely from n' untouched positions, plus the already confirmed members. Such a leaf is a clique exactly if k'≤1 or n'−k'≤1. Indeed any two such completions differ by at most one swap in those cases. If at least two survivors and two nonsurvivors remain, exchanging two choices gives a nonadjacent pair in the same leaf. The minimum leaf count for exact ceiling attainment thus satisfies
```
T(n',k')=T(n'−1,k'−1)+T(n'−1,k')
```
off the boundary, and equals 1 on it. All available membership splits have the same two residual counts, so adaptivity does not evade this recurrence. Pascal's identity gives
```
T(n,k) = binom(n−2,k−1),  1≤k≤n−1.
```
For three survivors, this is binom(n−2,2). At n=6 it equals the six arbitrary cells needed for the linear ceiling, despite a gap at five cells. At n=12 a named-query tree needs 45 leaves versus 30 arbitrary cells. The ratio tends to two for three survivors. This determines the first alphabet size at which the *linear ceiling* is attainable; it does not determine all smaller-budget optima.
