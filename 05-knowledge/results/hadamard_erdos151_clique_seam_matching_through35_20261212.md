# Erdős #151 through 35 vertices by a matching on the four-clique seam

This gives a direct route from the [seminar's through-22 proof](https://github.com/eliottcassidy2000/math/commit/798cdc42e76064318b18437edb9b38ad820bb19f) to all orders through 35. A [public claim already goes through 39](https://github.com/veljjanoski/erdos151); no size record is claimed. The reusable point here is a small exact gluing lemma, not an exhaustive census. We use [Bikov's marked-neighborhood lemma and Theorem 8.2](https://arxiv.org/pdf/1604.03716#page=18) and the classical Ramsey values [R(3,8)=28](https://users.cecs.anu.edu.au/~bdm/papers/McKayRamsey_R38.pdf), [R(3,9)=36](https://doi.org/10.1016/0095-8956(82)90055-7), in addition to R(3,7)=23.

Write s(G) for the maximum size of a set containing no ambient maximal clique of size at least two. For a putative counterexample with target H(n)=k, every degree is at most k−1, since the neighborhood of a vertex is safe (every clique in it extends by that vertex). We may assume its clique number is at most k−1: for any proper maximum clique C, delete a vertex u from C and add an outside vertex v, choosing u adjacent to v if one exists. The resulting set of size |C| is safe. Complete graphs are immediate in the orders considered.

## The omitted-clique-vertex reserve

For a w-clique C omit any u∈C. Among external vertices retain those with no neighbor in C−{u}. This reservoir has size at least

    n − w − (w−1)(Δ−w+1).

A safe set in its induced graph, together with C−{u}, is safe in G: there are no crossing cliques and every clique inside C−{u} extends by u. The same statement holds with the actual reservoir size in place of the bound.

At n=23,k=7 and Δ≤6, clique sizes w=4,5,6 give reservoirs at least 10,10,12 respectively, sufficient for 4,3,2 extra vertices by the already proved smaller orders and their Ramsey targets. The K4-free case holds independently for every graph with H(n)≤8: if Δ≥H(n) use its neighborhood; otherwise Δ≤7, and a failure of triangle-free-in-both-colors edge coloring would contain a minimal K4-free (3,3)-Ramsey subgraph of minimum degree at least 8 by Bikov. Such a coloring yields the desired safe set: recolor every lone edge red, preserving red triangle-freeness, and every maximal clique contains a red edge. This proves order 23 and hence the plateau through 27.

## At order 28, failure would force gluable seams

Here k=8 and Δ≤7. Clique sizes 5,6,7 already give reserves at least 11,12,15, sufficient for 4,3,2 extra vertices. Suppose then that G has clique number 4. For any 4-clique C, write F_i for the external neighbor set of corner i, so |F_i|≤4. Any three F_i have union at least 11: otherwise there are at least 14 external vertices anticomplete to the three retained corners, and by the previous cases and H(14)=5 they supply five more safe vertices.

Since three sets have at most 12 incidences, they repeat at most one incidence. Consequently each external vertex meets at most two corners, and the corner pairs with a shared external neighbor form a matching with no multiplicities: three corners sharing an external vertex, or two repeated incidences involving at most three corners, would contradict the triple bound. This property persists on induced deletion. It is the only data needed to glue the edge colors.

## Gluing lemma

Let C be a K4 in a graph with clique number 4. Assume every corner has at most four outside neighbors, each external vertex meets at most two corners, and the common-neighbor pairs across the boundary form a matching without multiplicities. Any triangle-free-in-both-colors edge coloring outside C extends to the whole graph.

First color the spokes of each corner independently. Its outside link has at most four vertices and is not a K4 (else there would be a K5). By Bikov's marked-neighborhood result every allowed coloring on this link extends over the spoke star, eliminating triangles with exactly one corner. A triangle with two corners now forbids at most one color on the edge between them. The constrained edges form a matching in C. Any prescriptions on this matching extend to a K4 coloring with no monochromatic triangle: for two equally colored edges use that color on the matching alone; for opposite prescribed colors use a red spanning P4 containing the red edge and avoiding the blue edge (its complement is also P4). Zero or one prescription reduces to these cases.

To apply the lemma, repeatedly remove a K4 until the induced remainder is K4-free. This remainder has Δ≤7 and hence a valid two-coloring by Bikov's minimum-degree bound. Reinsert the cliques in reverse order, using the persisting matching condition at each step. The resulting coloring produces a safe set of size H(28)=8, contradicting failure. The same inequality through order 35 follows by restricting to any induced 28-set and using the constant H=8.

## Next jump: a stronger structural condition, not a proof

At n=36,k=9, clique sizes 5,6,7,8 are already excluded by the reserve test. For clique size 4, an exterior reservoir of size 18 would supply a safe 6-set, so any three outside neighbor sets have union at least 15. Since each has size at most 5, all external links of each K4 have size exactly five and are mutually disjoint. Thus the only possible spoilage in the analogous seam extension now lies *inside* marked five-vertex links; there is no cross-corner collision left. The K4-free lane has a separate 8-regular Ramsey-core issue. Neither is resolved by the order-28 argument.
