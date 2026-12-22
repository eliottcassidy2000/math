# Erdős 151: independent-neighborhood insertion closes the triangle-free degree-nine star

2026-12-22. This is a local orientation-path theorem, not unrestricted Erdős 151.

## Weighted independent insertion

Let D be an orientation of a finite simple graph, with nonnegative finite edge weights, total W, degree d_v and incident mass W_v. Define rho_d to be the worst expected minimum backward-weight fraction when the d named neighbors of a vertex are given a uniform random order and the vertex is inserted at the best cut. Put rho_0=0. By the all-order [weighted Ferrers tariff](https://github.com/eliottcassidy2000/math/commit/4def38c4284a2e169c9217a4fe4198144eb50521), rho_1=0 and rho_d=(1-g_floor(d/2))/2 for d>=2, with g_j=(4^j/binom(2j,j)-1)/(2j).

For any independent vertex set I,
```
minFAS_w(D) <= W/2 - sum_(v in I) (1/2-rho_(d_v)) W_v.
```
Choose a uniform permutation of V\I. For each v in I insert it at the cut minimizing weight of backward incident arcs. Its induced neighbor order is uniform. Different inserted vertices need not coordinate their optimal positions: when two choose the same gap, their relative order is arbitrary because I is independent. All arcs within the complement are backward with probability 1/2. Every other edge is charged exactly once, by its endpoint in I. Taking expectation and then a minimizing order proves the inequality.

If D is triangle-free, each open neighborhood N(u) is independent. Average the above certificates over all N vertices u (including any isolates):
```
minFAS_w(D) <= W/2 - (1/N) sum_v d_v (1/2-rho_(d_v)) W_v.
```
The maximum independent discounted mass yields an even stronger certificate. This replaces an arbitrary bipartition by actual independent neighborhoods and retains each named incidence. It applies to nonbipartite triangle-free precedence graphs, e.g. Petersen.

## Nine-event exact ceiling, no enumeration of graphs

For an unweighted triangle-free graph on at most nine vertices, pad to N=9. Write E for edge count. The list h(d)=d^2(1/2-rho_d) for d=0,...,8 is
```
0, 1/2, 1, 9/4, 10/3, 125/24, 33/5, 539/60, 372/35.
```
Every entry is >= 49d/30-16/5; equality holds at d=4 and d=6. Since sum d=2E, the preceding bound implies
```
minFAS(D) <= (37/270) E +16/5 <= 802/135 <6.
```
The second inequality uses Mantel E<=20. Integrality forces minFAS<=5.

The bound is attained by Hardy's K4,5 example: use five distinct balanced 2-of-4 column masks, with unit entry weights. The exact minimum Ferrers tariff is five (see [four-row tariff and endpoint dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/hardy/2026-12-22-star-mixed-endpoint-four-row-ferrers-tariff.md)). Euler's general [triangle-free star precedence formula](https://github.com/eliottcassidy2000/math/commit/2acea9bffc2ed2f0ad8323703374249dc9e2a495) identifies excess legal distance as twice the minimum feedback arc set on the disjoint union of two signed event sectors. This union is triangle-free, has at most nine vertices. Thus the maximum unweighted excess is exactly **10**, for arbitrary triangle-free bases, not merely bipartite ones.

Three archive mechanisms:
- [Ordinal Erdős 592 tree grids](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-453-erdos-592-triangle-free-reframe-and-tile-dictionary.md): triangle-free is the literal independence of every neighborhood; local order certificates differ from the global full-type independent set required there.
- [Moore neighborhood inverse packing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/moore_chanpak_inverse_20261129/NEIGHBORHOODS.md): marked odd cycles on these neighborhoods allow a tournament encoding; the same degree sum is now a weighted insertion credit, rather than a disjoint-pack count.
- [Heraclitus triangle-boundary receiver matroid](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-erdos151-triangle-boundary-homology-matroid-and-shortened-code.md): an independent receiver shore in the graph and an independent set of physical edges in the quotient matroid are distinct certificates. The former gives the orientation order bound, the latter gives a global donor assignment when Rado's inequalities hold.
