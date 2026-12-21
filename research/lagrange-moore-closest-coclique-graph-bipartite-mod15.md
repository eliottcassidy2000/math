# The closest-coclique graph is bipartite: an exact mod-15 obstruction

Conditional on a degree-57 Moore graph with maximum cocliques of size 400. Join two maximum cocliques at intersection 343. The resulting closest-companion graph is **bipartite**, so it has no pentagons or any other odd cycles. This strengthens the [girth-five result](https://github.com/eliottcassidy2000/math/blob/8d2cfdc6ca7301d593f39f68e95f7681d17b6b5f/research/cauchy-moore-coclique-plane-intersections-295.md#no-squares-either-girth-at-least-five) and supersedes the earlier [necessary pentagon census](https://github.com/eliottcassidy2000/math/blob/91280de5a21d24d053dfe511dffa4afc7cd9e0ed/research/lagrange-moore-closest-coclique-pentagon-membership-law.md).

For any edge CD of the companion graph and any maximum coclique X (even one in a different component), the exact modular law is
```
|X∩C| + |X∩D| ≡ 8 (mod 15).
```
Indeed [the mass-57 profile theorem](https://github.com/eliottcassidy2000/math/blob/f63e06f8e2ef0de0c038c98c6e30ae63c888f98f/research/moore57-343-residue-third-coclique-affine-subplane.md) gives disjoint shores P,L, residue Z=C∩D, and C=Z∪P, D=Z∪L. For any X, its counts obey
```
|X∩Z| = 343−7t,    |X∩(P∪L)| = 57−t
```
for an integer t (zero for X=C or D). These identities follow by counting edges from excluded Z into X, using the eight-neighbor equality condition at each excluded site and the seven Z-neighbors of every selected block. Thus the sum of the two intersections is 2(343−7t)+(57−t)=743−15t.

Fix a base coclique X in a connected component. Its intersection with itself is 400≡10 mod 15. Along each edge in that component the intersection residue with X changes by a single involution r↦8−r; it exchanges 10 and 13. Consequently vertices accessible by an even path have residue 10 and vertices accessible by an odd path have residue 13. This provides an explicit two-coloring and proves that no odd cycle can occur. For every base X, same-side overlaps are 10 mod 15 and opposite-side overlaps 13 mod 15. In particular, with the known cap 343 for distinct maximum cocliques, same-side overlaps are at most 340 (and at distance two they are exactly 295), while closest pairs are opposite-side.

This is an arithmetic constraint on the graph of equality transitions. It does not assert that the ambient Moore graph, any maximum coclique, or any closest pair exists.
