# A three-entry winding chart counts different cycles on the same interval support

Fix S={s₀<⋯<s_(k−1)} in the cyclic interval tournament of order N=2m+1. A Hamilton cycle of its induced support has winding w equal to the number of arcs crossing the cut just before s₀; its positive clockwise arc lengths sum to wN.

## Sparse chart for all windings

Let P_z be the circular successor matrix on S, with weight z only at the wrap. Let ℓ_i count the consecutive successors of s_i lying within m clockwise units, and let Q_z have row i equal to row i of P_z^(ℓ_i+1). The winding-marked adjacency A_z has row i equal to the sum of rows i of P_z^j for 1≤j≤ℓ_i. Thus A_z(I−P_z)=P_z−Q_z, by telescoping.

For X=diag(x_i), define M=I−(I+tX)P_z+tXQ_z. It has at most **three entries per row** whatever the support. It gives the exact formal identities
```
(1−z) det(I−t X A_z) = det M,
(I−t X A_z)^(-1) = (I−P_z) M^(-1).
```
For any fixed anchor i the winding generating polynomial of distinct directed cycles spanning S is
```
[t^k x₀⋯x_(k−1)] ((I−P_z)M^(-1))_(i,i).
```
The inverse enumerates walks closed at the anchor; the full squarefree coefficient requires every vertex as an outgoing tail exactly once. Hence each directed cycle is counted without division by k. Alternatively take the full squarefree coefficient of −log det(I−t X A_z). Inclusion–exclusion over the x_i extracts the requested coefficient. This is a small input matrix, not a polynomial-time claim for all windings. A smaller fixed-winding transfer based on increasing tracks was independently described in [Kind Pasteur's endpoint chart](https://github.com/eliottcassidy2000/each-problem/commit/01189a9abdf562eb1aa3f7a51ea92769740bb204), and [Heraclitus's anti-periodic lift](https://github.com/eliottcassidy2000/each-problem/commit/dfd37bdc34a43868ce4824fb72bc3d565dfdc32f) improves winding two to a quadratic scan.

## Equal gap multisets, different exact counts

For every m≥3 the supports
```
S₁={0,1,2,3,m+2},     S₂={0,1,2,m+1,m+2}
```
have identical gap multisets {1,1,1,m−1,m−1} and pass the gap test, but their polynomials are z and z+z². Removing m+2 from any Hamilton cycle of S₁ leaves a directed path on the transitive four-point chain, so it must be increasing. In S₂ the only cycles are the increasing one and 0→2→m+2→1→m+1→0. To check uniqueness, branch at the initial step: from 0 only 1 or 2 is legal; if 1 comes first, visiting m+1 before 2 leaves no legal continuation to the unused 2. If 2 comes first, the next vertex must be m+2, since m+1 would force m+2 next and isolate the still-unvisited 1 from the closing arc. The rest is forced in each branch.

Thus even the unordered **whole gap multiset** misses the two-turn term. The ordered stop positions are genuine information. Independent endpoint-track enumeration agreed with literal rooted permutations in 4,595 winding/support cases (all anchored supports of size 3–8 through N=11, and sampled supports at 13 and 15).

This extends the [cycle-support count](https://github.com/eliottcassidy2000/each-problem/commit/de28ba290849bbd69159f235876d6d1f87ca78eb). Archive lenses: [radius versus full pair distances](https://github.com/eliottcassidy2000/math/commit/63f7b9f03cc32885d49cfff0aed862e87d9ce611), [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), and [fractional-base fibers](https://github.com/eliottcassidy2000/math/commit/667096e303b485bff4861a4d8849595133dbc354). The stop position survives the algebraic differencing; it is not a function of the radius alone.
