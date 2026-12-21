# The tetrahedral unread mask has exactly sixty contact sets

Apply the [anisotropic contact theorem](https://github.com/eliottcassidy2000/math/blob/2d5bc3b5da2e45a1ed6c9faec0952a5d2085d8ed/research/euler-gilbreath-anisotropic-pocket-torsion.md) to the [minimal four-read torsion tetrahedron](https://github.com/eliottcassidy2000/math/blob/c87ccd204162ec23f952be2b4bfa3c86bcc2669d/research/heraclitus-gilbreath-four-read-tetrahedral-torsion-classification.md). As the six positive marker scales and the total width vary with all pocket widths positive, exactly 60 of the 64 possible named contact sets are realizable. The only impossible sets are the four vertex stars. Of the 60 realizable sets, exactly 23 preserve Z/2; the other 37 erase it. These counts are over distinct *sets*, not assignments of scales or widths.

## Which erasures preserve the Smith factor?

Transpose the projected anchor presentation. The four generators are the read rows, each uncontacted edge uv gives the relation e_u+e_v=0, and the common constant column gives Σe_u=0. For the graph of surviving edges, spanning-tree elimination yields one free root per bipartite component, and one order-two root per nonbipartite component. The common relation has coefficient equal to the bipartition size imbalance at a bipartite root, or the component size modulo two at an order-two root.

On four vertices this gives Z/2 precisely when the surviving graph contains a triangle or a three-edge star. Indeed a connected graph with a triangle has even total size four and retains the order-two root; a triangle with an isolated vertex retains the root by using the shared relation to eliminate the isolated free generator. A connected bipartite star has imbalance two. All other bipartite cases have imbalances zero or one only: a connected non-star is a path or cycle with equal shores, and any nonzero imbalance in a disconnected case has a unit coefficient. Thus one contact always preserves. With two contacts, adjacent deleted edges preserve while opposite ones erase. With three contacts, the formal Smith test preserves for deletion of a triangle or a star, but the latter contact set cannot occur geometrically.

## Why a star cannot be exactly the contacted set

Suppose the proposed deleted star is at vertex 0. Its three scales are a_i on 0i for i=1,2,3, and the opposite triangle scales b_i on the edge missing vertex i. Put A=Σa_i, B=Σb_i, and d_i=b_i−a_i. The four anchor totals are A at 0 and S_i=a_i+B−b_i elsewhere. A scale R contacts when its sum with the smaller of the two anchor totals omitting its edge is ≤K.

Noncontact of edge b_i means both A+b_i>K and B+a_i=S_i+b_i>K. Contact of a_i would require some j≠i with a_i+S_j≤K. With k the third index, rewrite
```
a_i+S_j = B+a_i−d_j = A+b_i+d_k.
```
The two strict noncontact bounds force d_j>0 and d_k<0. For all three a_i to contact, each pair of remaining indices would have to carry opposite signs. That is impossible.

## Every other type occurs

Use edge order 01,02,03,12,13,23. The following integer examples list the degree multiset of the contacted subgraph, the six scales and K. They have positive pocket widths and satisfy the exact contact test. These are all ten four-vertex graph types apart from the star (degree multiset 0113 is not a graph; the star is 1113). Permuting the vertices gives all named sets of each type.

| Degrees | Scales | K |
|---|---|---:|
| 0000 | 2,2,2,2,2,2 | 7 |
| 0011 | 3,4,3,4,3,2 | 11 |
| 0112 | 3,3,3,4,2,2 | 10 |
| 1111 | 2,2,1,1,2,2 | 6 |
| 0222 | 3,3,2,3,2,2 | 9 |
| 1122 | 3,4,1,2,3,2 | 9 |
| 1223 | 3,3,1,2,2,2 | 8 |
| 2222 | 2,1,1,1,1,2 | 5 |
| 2233 | 3,2,1,2,1,2 | 7 |
| 3333 | 1,1,1,1,1,1 | 4 |

The surviving torsion sets are the empty contact set, the six singleton sets, the twelve adjacent contact pairs, and the four contact triangles. This isolates a named-contact effect that a mere number of contacted coordinates cannot see. It is a finite geometric pocket theorem, not a prime-realization result.
