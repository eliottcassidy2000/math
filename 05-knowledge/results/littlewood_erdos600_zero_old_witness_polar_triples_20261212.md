# Two-new-edge triangles bypass the old-witness cutoff

The [single-triangle voltage](https://github.com/eliottcassidy2000/math/blob/4c724bd04153013226f8baa994493feb13db3382/research/erdos600_sharp_two_match_bound_triangle_voltage_20261212.md) makes the 2N/81 bound sharp when every added edge must close an old wedge. Without that requirement, the **same cover** admits **52N/81 additional edges across different base fibers**, each with exactly one triangle in the final graph. This includes the double cover, where there is no valid nonempty graph inside a two-vertex fiber. On every triangle-preserving cover of degree \(m\ge24\), the construction gives **2N/3** cross-fiber additions without any voltage assumption. Neither bound requires any deletion. These are cover results, not a statement about all extremizers of [Erdős #600](https://www.erdosproblems.com/600).

## Parallel lines give a partition into old-edge and isolated-pivot triples

The base is \(\mathbb F_3^4\) with \(Q(a,b,c,d)=ab+c^2+d^2\) and old edges at nonzero singular differences. Fix a singular direction \(u\). Its 27 parallel lines split evenly into three layers according to the linear functional \(x\mapsto P(x,u)\), where \(P(x,u)=Q(x+u)-Q(x)-Q(u)\). If two points on different lines of the same layer were adjacent, their difference \(v\) would be singular and perpendicular to \(u\), but not parallel. The old edge between \(u\) and \(v\) would then have two different common neighbors \(0,u+v\), contradicting the base parameter one. Thus two different lines in the same layer have no old cross edges.

In each layer order the lines cyclically. Select one pivot from each line and pair it with the two non-pivot vertices of the next line. This partitions the base into 27 disjoint triples \((x;y,z)\), each with old edge \(yz\) and gaps \(xy,xz\). If a whole line is excluded, the layer sizes become \(8,9,9\), and the construction partitions the other 78 points into 26 such triples.

## Zero-old-witness stars

For each triple, index the old matching between the fibers of \(y,z\) by its \(m\) paired labels. Assign to each lifted pivot in the fiber of \(x\) a different label from that old matching. Insert the two edges from the pivot to the two endpoints of its assigned label, provided both new edges have no old common neighbor. A partial assignment also works. The new edges form disjoint length-two paths; since base triples are disjoint, there is no other triangle with two new edges. There is no triangle with exactly one new edge by construction and none with three. Each path creates one triangle and spends exactly one extra page on its assigned old edge; no old matching edge is spent twice.

For the two-marked-edges cyclic voltage on a single old triangle, exclude the line that is that triangle. Every old transport and every length-two route between unmarked endpoints preserves the sheet index: a changed edge on a two-step route would require at least one of its endpoints to be an endpoint of the route. Assign the old label of a pivot by any fixed nonzero sheet shift. Both chosen edges then have zero old common neighbors. All 26 gadgets use all \(m\) labels, giving \(52m=52N/81\) added edges for every \(m\ge2\).

For an arbitrary cover there are at most \(12=6+6\) forbidden pairs per row or column of the pivot-to-label assignment graph: the six old routes to \(y\) and the six to \(z\) each forbid one matching. If \(m\ge24\), the allowed bipartite graph has minimum degree at least \(m/2\) and therefore has a perfect matching by Hall's theorem. Using all 27 triples adds \(54m=2N/3\) edges. More generally, for \(m>12\), both minimum degrees are at least \(m-12\); a vertex cover of size less than \(m\) misses vertices on both sides and must have at least \(m-12\) vertices on each side. Consequently each triple admits a matching of size at least \(\min(m,2(m-12))\). This gives the corresponding partial packing below degree 24, with no claim that the bound is sharp.

As in the [within-fiber product](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/research/erdos600_two_mark_insertion_inventory_and_fiber_product.md), a separate cap-two graph can be placed in each fiber on top of these additions. Every block across two distinct fibers is still a partial matching, so no new triangle can use an inside-fiber edge and a vertex elsewhere. The cross-fiber bound does not rely on this separate product.


## Stronger all-new construction: plant a two-degenerate graph on each transversal

The same layers give an improved bound when three new edges may form a triangle. In each layer, number the three points on each parallel line arbitrarily, and take one transversal per point number. Each of the nine transversals is an independent set of size nine. On each, order its vertices, and take the square of that path: connect indices at distance one or two. Each edge is in one or two triangles, there are 15 edges, and each vertex has at most two earlier neighbors.

More generally let \(H\) be any graph on an independent group of base vertices whose vertices are ordered with at most \(d\) earlier neighbors. Assume every edge of \(H\) lies in one or two triangles. Starting from the first vertex, assign its fiber a label bijection with \(\{1,\ldots,m\}\). Given the earlier label bijections, each earlier neighbor forbids at most six fiber matchings for the next vertex, one from each old route. Per row and column there are thus at most \(6d\) forbidden assignments. For \(m\ge12d\), Hall gives a label bijection avoiding them all. Continue and add an \(H\)-edge between equal labels across each requested pair of fibers.

No added edge has an old witness, and no triangle with two added edges can have one old edge because the base group is independent. Triangles in the added graph are precisely those of the \(m\) copies of \(H\) given by the common labels. Different groups are disjoint. Therefore the nine path-square transversals, with \(d=2\), add **135m = 5N/3 cross-fiber edges** for every \(m\ge24\), improving the two-new-edge bound \(2N/3\). Both leave the within-fiber construction independent as before.

For the single-triangle cyclic voltage with \(m\ge3\), omit the marked line and use three distinct sheet shifts according to index modulo three, rather than Hall. Adjacent indices in a path square have different shifts, so all their old route counts remain zero. Three transversals have size eight and six have size nine, giving \((3\cdot13+6\cdot15)m=129m\) added edges in this example. The two-new-edge construction remains useful at \(m=2\), where three distinct shifts are unavailable.

## Example replay

Number coordinates in base three with \(a\) least significant. For the marked triangle \(\{1,4,7\}\), use \(u=(0,1,0,0)\), the 26 triples below, and shift by one. Direct triangle counts for \(m=2,3,5\) are respectively 104, 156, 260 newly added edges with one witness, and 52, 78, 130 old edges upgraded to two witnesses; all other old edges retain one witness.

```js
const triples = [[0,12,15],[9,21,24],[18,30,33],[27,39,42],[36,48,51],[45,57,60],[54,66,69],[63,75,78],[72,3,6],[10,22,25],[19,31,34],[28,40,43],[37,49,52],[46,58,61],[55,67,70],[64,76,79],[73,13,16],[2,14,17],[11,23,26],[20,32,35],[29,41,44],[38,50,53],[47,59,62],[56,68,71],[65,77,80],[74,5,8]];
```
