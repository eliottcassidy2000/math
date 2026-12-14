# Fixed-matching near-extremizers are stable after allowing witness compression

For fixed cap b, put Δ=(2b+1)floor(k²/4)−e(G) in a graph G of matching number k in which every edge lies in 1 through b triangles. Along any family with Δ=o(k²), for all sufficiently large k, deleting O_b(Δ) edges and removing isolates yields the following form:

* a bipartite core with k−O_b(Δ/k) vertices before removal of optional isolated core sites, and side sizes k/2+O_b(√Δ+1);
* all but O_b(Δ) cross edges of that core;
* independent completion vertices, each joined to the endpoints of an **induced matching** of the core;
* all but O_b(Δ) core edges having all b of their possible completions.

Every retained core edge still has at least one completion. This is stability to a class of **compressed witnesses**, not to the unique extremizer with private completion vertices. The [compact near-extremizers](https://github.com/eliottcassidy2000/each-problem/blob/1fd515657b824fd06d3513813e4d0d4d6cc5fc68/erdos-600/book-cap-fixed-matching-exact-and-compact-near-extremizers.md) show that the latter edit-stability fails. This result is for fixed matching number, not the fixed-order gap in Erdős #600.

## The Tutte–Berge set is stable

Use the notation and bounds of the [fixed-matching extremal proof](https://github.com/eliottcassidy2000/each-problem/blob/1fd515657b824fd06d3513813e4d0d4d6cc5fc68/erdos-600/book-cap-fixed-matching-exact-and-compact-near-extremizers.md). Take its Tutte–Berge set A of size a=k−s. Outside A, let U be the singleton components and B the union of the nonsingleton components; |B|≤3s. The branch s≥k/8 cannot be near-extremal by the triangle-removal argument there. In the branch 1≤s≤k/8 the anchor deficit from k²/4 is at least ks/2−9s²/4−s, hence Ω(ks) for large k; rounding costs less than one. Thus s=O_b(Δ/k) (including s=0). Delete all edges incident to B at cost O(k s)=O_b(Δ), since U has no neighbors in B and |B|≤3s.

Write e_A=e(G[A]), and q=e(A,U). We have e_A≤floor(k²/4), e_A≥k²/4−O_b(Δ+1), and
```
0 ≤ D_A:=2b e_A−q ≤ O_b(Δ),
```
the last inequality using e(G)=e_A+q+O(k s) and every edge from A to a singleton needing an A-edge as its triangle anchor. In particular floor(a²/4)−e_A=O_b(Δ). The case Δ=0 is the exact theorem, so assume Δ≥1 below.

## Split the core and keep its physical pages

Strip triangles from A until the remaining induced core A' is triangle-free. At q' vertices this costs at most q'+3(b−1) edges per triangle removed (the fixed-cap bound in the extremal proof). In the range q'≥a/2 the Mantel reference floor(q'²/4) drops by more than this, by Ω(k) per step. At each such large order the induced cap-b graph is at most its Mantel reference by the same extremal proof. Thus the stripping cannot reach half the original size; it uses O_b(Δ/k) steps. Every removed core vertex is incident with O_b(k) edges in A∪U, because for each A-neighbor there are at most b pages completing through singleton vertices. So the incident-edge cost is O_b(Δ).

The triangle-free core has Mantel deficit O_b(Δ). Choose a maximum-degree vertex of it, with neighborhood S independent, and let T be the other part. If d is that maximum degree and e' the core edge count, summing the degrees on T gives e'+e(T)≤d(|A'|−d)≤|A'|²/4. Thus e(T)=O_b(Δ), the number of missing cross edges is O_b(Δ), and ||S|−|T||=O_b(√Δ+1). Remove the internal edges of T.

## Clean compressed witnesses at cost O_b(Δ)

For each w∈U look at the original graph induced on its A-neighbors. Each of its vertices has degree at least one (the edge to w is supported) and degree at most b (that degree is exactly the book of the edge to w). Across all w let P count core pages with third vertex in U. The degree excess in these links satisfies
```
Σ_w Σ_(v in N_A(w)) [deg_(G[N_A(w)])(v)−1]
 = 2P−q ≤ D_A,
b e_A−P ≤ D_A/2.
```
The first bound says that only O_b(Δ) marked incidences touch a vertex of link degree at least two. For each w remove those vertices from its link and also their link neighbors. A degree d≥2 pays at most 1+d≤3(d−1) deletions, so the cost is O_b(Δ); what remains in its original link is an induced matching. Remove any whole pair involving a stripped core vertex or a removed internal edge. This costs O_b(Δ) by the already bounded incident-edge total and the b-page cap. Each surviving leaf link is still an induced matching in the new core.

At most O_b(Δ) pages were destroyed in all link cleanups because each removed incidence originally had at most b pages. The original page deficit relative to b per core edge was already O_b(Δ) by the second inequality. Hence at most O_b(Δ) current core edges have fewer than b remaining completions, and deleting those with none costs O_b(Δ). This last deletion does not destroy any surviving page and cannot create a nonmatching leaf link. Remove isolated completion vertices if desired.

The [private witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/70b3204d97ac89508354580e6c65548e7ccfae6c/abstract-concepts/private-witnesses-force-positive-blowup-blocks.md) prices a single-use witness. Here the stable coordinate is instead a whole induced-matching link: its witness vertex can be shared, but a vertex of degree two in that link pays an excess that near extremality cannot tolerate very often.
