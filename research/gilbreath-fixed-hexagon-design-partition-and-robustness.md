# Designing exact erasure from fixed-hexagon menus

[Euler's fixed-hexagon spanning test](https://github.com/eliottcassidy2000/math/blob/8e74392f1f613c8605c28793c7c2a268bfabf710/research/euler-gilbreath-fixed-hexagon-erasure-spanning-test.md) tests a bank once the omitted swap has been chosen. Here is the converse **design** test when the triples are fixed but each omission can be chosen exactly once. Full-chart components are already contracted. A triple then offers as erased direction any pair of its names that remains distinct after contraction. Preserve triple identities even if two menus coincide.

For a partition Π of the n quotient vertices let c(Π) count the marked triples meeting more than one block. Then the maximum exact erasure rank is
```
R = min_Π (n − |Π| + c(Π)).
```
In particular exact full even-parity erasure is feasible iff **c(Π) ≥ |Π|−1 for every partition**. Just checking cuts is insufficient: on five names take three copies of 123 and one copy of 345. The union is connected and has four marked triples, but partition 123|4|5 has only one crossing triple. It gives R≤3, and erasing 12,13,45 attains 3.

## Proof without an independence assumption between menus

For the upper bound, vectors of chosen edges within blocks contribute rank at most n−|Π|. At most c(Π) edges can go between blocks. For the converse fix a target rank r satisfying every displayed bound, and let m be the total number of menus. The singleton partition implies r≤m. In a direct sum of the binary vertex vector space and an auxiliary space of dimension m−r, add all auxiliary basis vectors to **each** menu. Vectors for actual edges have zero auxiliary part; a loop or a triple collapsed to one group may instead offer the zero vector.

The elementary independent-transversal lemma says that one can pick one independent vector from each labelled finite set iff the span of every subfamily of sets has dimension at least the size of that subfamily. To prove sufficiency, induct on the family size. If a nonempty proper subfamily is tight, pick an independent set there by induction and quotient by its span; union with the tight subfamily proves the dimension bounds for the quotient family. If none is tight, pick one nonzero vector from any first family and quotient by that line; all nonempty remaining subfamilies had one dimension of slack, so induction finishes. The one-set case is immediate.

For a nonempty set I of menus, form the graph of all their available edges. Its component partition Π has actual-vector rank n−|Π| by the vertex-incidence basis of a spanning forest. All c(Π) crossing triples belong to the complement of I. Therefore
`n−|Π|+(m−r) ≥ m−c(Π) ≥ |I|`.
The auxiliary vectors occur for every nonempty I, so the lemma applies. At most m−r selected vectors can lie in the auxiliary space. Thus at least r actual menu edges are independent, and orienting those chosen hexagons realizes the target rank.

## Adaptive repair after missing charts and a small count

Full erasure is feasible after any f deletions, **if the omissions may be chosen again after the deletions**, iff `c(Π)≥|Π|−1+f` for every partition with at least two blocks (assume n≥2 and f≤m). Sufficiency follows by losing at most f crossing menus from each partition; necessity follows by deleting crossing menus first. With the choices fixed in advance, the criterion instead tests edge cuts in the already chosen graph and is not the same.

The tetrahedral faces 123,124,134,234 meet the partition conditions even after deleting any one menu. There are 56 minimal three-face designs, counted by keeping the face identities. For each choice of omitted face there are exactly 14 connected assignments of one pair to each of the other three faces: enumerate the 27 assignments, discard 9 with repeated edges (three choices of two faces sharing an edge, and three choices for the third face; no triple repetition), then discard 4 triangles. The latter are the four sets of three vertices, with exactly one compatible assignment of their edges to the three chosen faces. Thus 4·(27−9−4)=56. Equivalently the squarefree degree-three part of the weighted Laplacian cofactor counts those designs when each available pair carries its menu variable; parallel pairs get the sum of their variables, not an identified edge. This is the [named quota](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction between a rank-feasible physical bank and an aggregate count. It concerns finite parity erasure, not consecutive primes.
