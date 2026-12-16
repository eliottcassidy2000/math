# Balanced Moore-57 markings need 39 mixed matchings; all-affected needs 40

**Conditional on a degree-57 Moore graph.** In a rooted balanced 28|28 marking, at least **39** branch matchings are mixed. If every branch is affected, at least **40** are mixed. In particular any 39-link marking has a clean branch. These are obstructions to sparse markings, not to existence of the graph.

## A support-spectrum test for the fractional trace

Let F be the simple graph of mixed matchings. Use the [leaf projector](https://github.com/eliottcassidy2000/math/blob/0fb12b89c640b6943efae9e96bb7d28b24025dab/research/moore57-fractional-projector-marked-mixing-budget.md): its compression A to the 57 marked sign lines has trace 152/5, and A−A²=L*L for the complementary leakage L. The matrix of the norms of the blocks of L is entrywise bounded by Adj(F)/15, so ||L||²≤ρ(F)²/225. For d_i=min(x_i,1−x_i), where x_i are the eigenvalues of A, one has
```
Σ d_i ≥ 2/5,                      (integer rounding of tr A)
Σ d_i(1−d_i) ≤ 2M/225,           (at most 1/225 per oriented mixed link)
d_i(1−d_i) ≤ ρ(F)^2/225.         (leakage operator bound)
```
In particular a budget M≤39 is impossible if ρ²≤22: all d_i<2/15, since (2/15)(13/15)=26/225; hence Σd_i(1−d_i)>(13/15)(2/5)=78/225. Likewise M≤38 is impossible if ρ²≤28: all d_i<7/45, since (7/45)(38/45)=266/2025>28/225; hence the trace exceeds (38/45)(2/5)=76/225.

## Every branch affected: no more than 39

For a simple graph on t nonisolated vertices, minimum degree at least one implies that the row sum of Adj(F)^2 at v is
```
Σ_(w adjacent to v) deg(w) ≤ 2M − deg(v) − (t−deg(v)−1) = 2M−t+1.
```
Thus if all 57 branches are affected and M≤39, then ρ²≤22. The preceding test gives the first contradiction without any enumeration of exceptional components.

## With a clean branch: no more than 38

The [clean-anchor star and trace bounds](https://github.com/eliottcassidy2000/math/blob/8bf2dee9e4feaf5d5100c1db35ca3f35dae36437/research/moore57-clean-half-fiber-floor-thirty-five.md) imply t≥30 at M≤38: t≤28 would force minimum affected degree four and hence t≤19, excluded by the clean compression trace. The cited degree-two equality test at t=29 requires at least 44 links. Write u for the number of degree-two vertices, and let S=2M−3t+u be the sum of d−3 over all higher vertices. Each low has a higher neighbor; paired lows share a higher neighbor. If p is the number of paired lows, counting high incidences gives p≥4u−2M.

The [cubic and quartic center vetoes](https://github.com/eliottcassidy2000/math/blob/931d26a0f65df357919673d1c9e1073cefcb3aa7/research/ramanujan_moore57_clean_half_fiber_floor_thirty_seven.md) say that a higher vertex of degree d spends at most 2(d−3) incidences on paired lows. For any designated vertex of degree d≥6, the trivial per-vertex bound d saves at least d−6 against that allowance. Thus
```
d ≤ 3+S ≤ u−11,
4u−2M ≤ p ≤ 2S−(d−6), so d ≤ 6+6M−6t−2u ≤ 54−2u.
```
For d≥11 these demand u≥22 and u≤21, impossible. Hence Δ≤10. All affected vertices have degree at least two; the same Adj(F)^2 row-sum estimate now gives ρ²≤2M−2t+2+Δ≤28, contradicting M≤38.

The support-spectrum estimate aggregates exact route constraints in a different way from the component-rank census. No assumption is made about realisability of the still-possible 39-link clean profiles.
