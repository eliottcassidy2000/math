# The Heawood readout changes symmetry at the bad primes

The [real K₈ checker](https://github.com/eliottcassidy2000/math/blob/389ff48f45551314c90063e1b4d81598b2587c43/research/heawood-hexagon-real-audit-eight-disjoint-fano-systems.md) and [binary/ternary distance calculation](https://github.com/eliottcassidy2000/math/blob/4856b7efbcbab9ec57ff142a0d9c8e95e9e9c342/research/heawood-hexagon-binary-and-ternary-reading-distance.md) recover different geometries. For **coordinate permutations** (not monomial rescalings), the real read code has symmetry group S₈ of order 40,320, whereas both the binary and ternary codes have group of order 336, induced by the Heawood graph. The ternary code actually recovers a different cubic graph from its shortest words: the Coxeter graph.

## Real symmetry and canonical systems

The orthogonal projector on the real constraint space has Gram entries 1/4 on the diagonal and ±1/12 elsewhere, positive if the two K₈ edges meet. A coordinate permutation preserving the real code preserves this projector, so it preserves the line graph of K₈. Its eight size-seven cliques are the vertex stars, and they recover every edge by intersecting pairs of stars. Conversely S₈ preserves the equal-vertex-total code. Hence the permutation group is exactly S₈.

The eight displayed Steiner systems are also **all** Fano systems on the seven points disjoint from the original line set. For any such system let w be its seven-element indicator on the hexagons. Its sum on each pair column is one, so w−(1/4)1 lies in the real constraint space. On K₈ this means w_ij=x_i+x_j for suitable real x with Σx_i=1. For i≠j, subtract their sums with a third vertex to see x_i−x_j∈{0,±1}. There are at most two distinct x values, separated by one. If each level has two or more members the edge values take three different values, impossible for a 0/1 indicator. Thus one level is a singleton. The seven ones force a star, not the complement of a star. This makes the eight systems canonical, without selecting a table ordering.

## Exceptional characteristics remember the underlying geometry

The binary code has exactly 21 minimum words, the flag incidence columns. Two such columns have intersection size four exactly when the corresponding flags share a Heawood vertex; otherwise it is one or two. Exact count across the 210 pairs: 42 adjacent with overlap four, 84 with overlap two, 84 with overlap one. This can be checked directly by the same 28×21 matrix used in the [binary spectrum](heawood-hexagon-binary-and-ternary-reading-distance.md). The line graph of the Heawood graph recovers the graph's stars, since the graph is cubic and triangle-free. An automorphism fixing all flag columns fixes each hexagon coordinate because their flag sets are different. Thus the binary symmetry group is the Heawood automorphism group. Its order is 336: 168 ordered-basis changes in F₂³ preserve the two incidence shores, and the point/line duality doubles that group.

The ternary code has 84 minimum supports. Make two hexagons adjacent when their coordinates appear together in **none** of those supports. In Fano labels two coordinates are adjacent exactly when their noncollinear triples are disjoint. The common-support counts, over the 378 coordinate pairs, are:
```
intersection 0: 42 pairs with count 0
intersection 1: 210 pairs with count 1
intersection 2: 42 pairs with count 1; 84 pairs with count 3.
```
This is the [Coxeter graph on Fano triangles](https://www.lamsade.dauphine.fr/~aharutyunyan/CoxeterFinal.pdf#page=3), whose automorphism group has order 336 (see the antiflag presentation in [Conder's cubic-girth paper](https://www.math.auckland.ac.nz/~conder/preprints/smallgirthcubic.pdf#page=12)). Any ternary code permutation preserves this graph, and the 336 Heawood permutations already preserve the ternary code. Hence this is the full group.

The two ternary types can even be recognized by Coxeter distances. In the 42 alternating-cycle supports, the two distance-two pairs form a matching and all four cross-distances are three. In the 42 equal-weight matching supports, the distance-two pairs form a four-cycle and both diagonals are distance four. Scanning all 20,475 four-sets gives exactly 42 satisfying each metric test. This gives a second, purely graphical description of the exceptional erasure patterns.

## Replay additions

Take the published 84 support vectors, obtained by filtering the 210 four-cycles and 105 matchings with the single extra ternary check. The independent distance check is a BFS in the disjoint-triple graph, not a test against the same linear equations. For a compact replay of the incidence count, for every pair i<j compute
```js
const intersection = [...triangles[i]].filter(p=>triangles[j].includes(p)).length;
const common = supports.filter(S=>S.includes(i)&&S.includes(j)).length;
```
The two metric conditions then accept exactly the support lists of the indicated types via the six BFS distances on each four-set. This is a finite rigidity and readout theorem; none of these groups supplies deterministic Liouville cancellation.
