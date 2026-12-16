# Every complementary Moore-57 pair contains a 29-factor with edge expansion 33/8

Conditional on existence of the degree-57 Moore graph, this strengthens [Fermat's complementary-factor cut theorem](https://github.com/eliottcassidy2000/math/blob/9914673bbe3d7b9c680974cbb1e5d992d27bbd5d/research/moore57-complementary-factors-arbitrary-cut-budget.md). The improvement comes from keeping **both** diagonals of the two-cut table and their common spectral budget. It does not prove that the graph exists.

Let G be the hypothetical graph, N=3250. It is 57-regular, triangle-free, and its nonconstant adjacency eigenvalues are 7 and −8. Let F₁,F₂ be any two spanning 29-factors whose union covers all edges. For instance, take one matching and split its 56-regular complement into two 28-factors, as in [Heraclitus's factor construction](https://github.com/eliottcassidy2000/math/blob/628201af7c6a2da64d6ede1a8a50cf29da4afe99/research/heraclitus_moore57_single_vertex_general_odd_degree_fault_budget.md).

**Theorem.** At least one of F₁,F₂ satisfies
```
|δ_F(S)| >= (33/8) min(|S|,N−|S|)
```
for every S. In that same factor, the smallest cut with both shores of size at least three has size exactly **83**. In particular, Fermat's one-board budget 47,154 adaptive / 92,625 fixed for arbitrary cuts with 28 lies applies to this factor.

## Two diagonal contacts, with their joint cost

The Laplacian gap 50 and removal of a 28-factor give, for s=|S|≤1625,
```
|δ_F(S)| >= 50s(1−s/N)−28s = s(22−s/65).
```
If F₁ and F₂ both fail the asserted expansion, take one violating smaller shore in each and denote their sizes by s,t. Both are at least 1162, since they must satisfy s>65(22−33/8)=1161.875 and the same for t. Write u=N/2−s, v=N/2−t, so 0≤u,v≤463.

The intersections of the two bipartitions form four cells A,B,C,D, of sizes a,b,c,d, with row/column sums s,t. Every edge in E(A,D) or E(B,C) crosses both cuts. Therefore their total is strictly less than (33/8)(s+t) if both cuts violate the bound: each such edge is in F₁ or F₂ (or both), so is charged at least once.

For any disjoint X,Y of sizes x,y, write each indicator as its constant part plus its centered part. The stated spectrum gives
```
e_G(X,Y) >= (57/N)xy − 8 sqrt(x(1−x/N)y(1−y/N)).
```
Adding the two diagonals and applying AM–GM *once for each* gives total error at most
```
4 [ N − (a²+b²+c²+d²)/N ] <= 3N.
```
On the signal side, a direct completion of the square gives
```
ad+bc = 2(a−(2s+2t−N)/4)² + N²/8 − (u²+v²)/2.
```
Consequently the total number of diagonal contacts is at least
```
(33/8)N − (57/(2N))(u²+v²)
 >= (33/8)(N−u−v) = (33/8)(s+t),
```
because 57·463/(2N) < 33/8. This contradicts the joint cut budget, with no choice over near-bisections or vertex enumeration. The coefficient 33/8 comes directly from the joint estimate as 57/8−3. No claim of optimal expansion is made.

## Exact three-or-more shore minimum

Expansion alone gives more than 83 for smaller shore size 21 or greater. For 4≤s≤20 the previously displayed one-cut spectral inequality gives more than 83 (its minimum on that interval is at s=4). A three-vertex induced subgraph in a triangle-free 29-factor has at most two edges, so its boundary is at least 87−4=83. A length-two path exists and realizes equality. This sharp restricted minimum is separate from the one-vertex boundary 29 and the adjacent two-vertex boundary 56.

**Archive transfers.** The [65 square-torus/Petersen cover](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7) keeps two rails and a shared matching as separate objects; here the shared matching lets us compare two genuine factors covering the full graph. [Tetrahedral prime-ending braid chambers](https://github.com/eliottcassidy2000/math/blob/92d624919e7cc19415c07463eef89804c64b764e/05-knowledge/results/prime_ending_braid_wheel_magic_ghost_20261209.md) show how conservation retains a joint four-cell description after marginal totals are fixed; here the free intersection coordinate is a square we may discard in a lower bound. The [quartic tournament edit bands](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da) require retaining both mixed contacts rather than one pairwise signature; in the new proof it is the sum of opposite contacts, not the largest box alone, that yields 33/8.
