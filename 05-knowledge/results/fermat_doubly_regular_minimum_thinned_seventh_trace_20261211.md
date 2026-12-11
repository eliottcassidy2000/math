# Doubly regular tournaments minimize the seventh trace even after vertex and arc thinning

**Proved.** Let n≥7 be an order admitting a doubly regular tournament D. Among *all regular tournaments* T on n vertices, D minimizes the expected number of indexed closed walks of length seven after uniformly retaining r vertices and s directed arcs, independently conditional on sizes. Arcs are sampled from the original tournament; then retain only those with both endpoints kept. The same holds for arbitrary mixtures of size pairs, including independent Bernoulli retention in each register. At fixed sizes r≥4 and s≥5 equality occurs only for doubly regular T. Otherwise no seven-walk survives. The theorem concerns walks, not simple cycles or the carousel upper bound.

[Savchenko's seventh-cycle comparison](https://doi.org/10.1016/j.disc.2016.06.021) gives the two-family reversal. [Heraclitus's support split](heraclitus_paley_carousel_seven_walk_support_thinning_20261211.md) and [Parmenides's arc-support refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797031863870059) preserve that reversal under thinning. Here we prove the lower trace bound against every regular competitor, rather than only the carousel, and include the whole range of thinnings.

## Four collision counts and the unthinned trace

Let A be adjacency, m=(n−1)/2, c=(n+1)/4, and write T_j=tr(A^j). For an arc x→y, put a=(A²)_{yx}, b=(A³)_{yx}, so (A²)_{xy}=a−1; this follows from regularity and A+Aᵗ=J−I. Let
```
R = sum_arcs a(a−1)                    U = sum_arcs a b
V = sum_arcs a²(a−1)                   H = sum_x (A³)xx(A⁴)xx.
```
A seven-walk repeats a vertex only at a cyclic slot distance three (or four in reverse). The compatible collision-start sets have representatives a singleton, two adjacent starts, two nonadjacent starts at distance two, and three consecutive starts. Their intersection counts per rotation are H,U,V,R respectively. Two adjacent starts are exactly a repeated arc, so inclusion-exclusion gives the full vertex/arc support table for closed walks divided by seven:
```
(4,5)   R                      (5,6)   U−2R
(5,7)   V−R                    (6,7)   H−2U−2V+3R
(7,7)   T7/7−H+U+V−R .
```
The individual entries need not all be minimized by D. We instead use the nonnegative intersection basis supplied by thinning.

## Each intersection count has a minimum at D

Set S=A−Aᵗ and B=(S²+nI−J)/4. B is symmetric, has zero diagonal, kills the all-ones vector, and commutes with S. On an arc x→y write h=B_{yx}. Direct expansion using S·1=0 gives
```
a = c+h,             b = c(m−1)−(3/2)h+(SB)_{yx}/2 .
```
The reference D is exactly B=0. Sum over arcs: Σh=0 and L:=Σh²=||B||_F²/2. Also a≥1 since (A²)_{xy}=a−1. Writing Δ for T minus D yields
```
ΔR = L,       ΔV = Σ((3c−1)h²+h³) ≥ 2c L.
```
Every vertex belongs to the same number (A³)xx=m(m+1)/2 of cyclic triples, by counting arcs from its out-neighborhood to its in-neighborhood. Also tr(A⁴)=2R by expanding tr(A²A²). Hence ΔH=m(m+1)L.

For U, exploit the skew matrix SB rather than bounding its entries individually:
```
Σ_arcs (SB)_{yx} = −<S,SB>_F/2 = 2 tr(B²) = 4 L.
ΔU = (2c−3/2)L + (1/2) Σ_arcs h(SB)_{yx}.
```
The last sum has absolute value at most ||S||op L by Cauchy–Schwarz, since SB is skew and ||SB||_F≤||S||op ||B||_F. Nonzero singular values of a real skew matrix occur in pairs; thus ||S||op≤sqrt(n(n−1)/2)<n−2 at n≥7. This proves ΔU≥(n−2−||S||op)L/2, strictly positive when B≠0.

Finally, on the orthogonal complement of 1, A=(S−I)/2. Let t be the squared magnitudes of the eigenvalues of S there, with multiplicity. Their mean is n. The real part of (−1+i sqrt(t))^7 is −1+21t−35t²+7t³. Subtract the value at n and its tangent term, whose sum is zero. The exact remainder yields
```
ΔT7/7 = (1/128) Σ (t−n)²(t+2n−5) ≥ 0,
```
with equality precisely when B=0.

## Thinning is a nonnegative combination of these comparisons

Let v_d be the probability that a prescribed d-set of vertices is retained, and e_k the analogous probability for k arcs. Insert v_d e_k in the support table. The coefficients of the intersection counts and trace become
```
T7/7   e7 v7
H      e7 (v6−v7)
V      e7 (v5−2v6+v7)
U      e7 (v5−2v6+v7) + v5(e6−e7)
R      e7 (v4−3v5+3v6−v7)
       + v4(e5−2e6+e7) + 2(v4−v5)(e6−e7).
```
Every alternating difference here is a probability of including a prescribed set while excluding one, two or three other prescribed elements. In particular all coefficients are nonnegative at fixed sizes and under independent Bernoulli thinning. The fixed-size result extends conditionally to arbitrary joint laws of the two sizes.

For strictness at s≥7: if r≥7 the trace coefficient is positive; if r=6 use H, if r=5 use V, and if r=4 use R. If s=5 the coefficient of R is v4 e5>0. If s=6, e5−2e6>0 since e6/e5=1/(binom(n,2)−5) and n≥7; again use R. All comparisons are strict for B≠0. The exact expression also gives a quantitative lower bound by retaining only the R and trace terms.

As a finite check, I enumerated all 2,640 labeled regular septets. Their three distinct profiles (R,U,V,H,T7), with multiplicities, were
```
(42,168,84,504,2226)       240
(48,183,114,576,2394)     1680
(56,196,154,672,2765)      720
```
The first is the doubly regular profile. The general comparison does not use enumeration.

**Reusable principle.** Inclusion-exclusion usually hides signs in the exact-support basis. Under exchangeable deletion, converting to the intersection basis replaces those signs by probabilities of retained and missing sites. A matrix inequality for each intersection then proves the whole family of thinned comparisons at once.
