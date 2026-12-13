# A double-cover cut tree approximates nonbipartite Catalan shore loss

For one active prime-power threshold Q in the [weighted shared-width model](https://github.com/eliottcassidy2000/math/commit/8d52fa05060d411cbe6016a9c0728b855c9be54d), a cut tree solves bipartite shores exactly. On arbitrary shores, it still gives a polynomial-time factor-two bound. This prices non-tight charts, not actual edge losses or the unrestricted Erdős problem.

For disjoint A,B in the original shore graph, demand |A|−|B| nonzero mod Q. The exact failure cost is the minimum of
```
c(A,B)=w(boundary(A∪B))+w(E(A))+w(E(B)).
```
A charged bipartite component after deletions forces every listed edge to fail. Conversely deleting these edges leaves cross-components inside A∪B with signed charges summing to |A|−|B|, so some component supplies the active threshold. Nonbipartite components carry zero residue since the Catalan modulus is odd. This extends the criterion from the [unweighted mass atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/68e10eb507ad95761d76a378fbdee71553dd7291).

Build the bipartite double cover, with vertices v⁺,v⁻ carrying charges +1,−1; for each original uv put u⁺v⁻ and v⁺u⁻, each with its original weight. Let S minimize cut weight subject to nonzero charge mod Q, by the [Gomory–Hu charged-cut marking](https://github.com/eliottcassidy2000/math/commit/8d52fa05060d411cbe6016a9c0728b855c9be54d). If bar denotes the layer swap, S can be replaced by S minus bar(S) without increasing cost. Indeed undirected cut submodularity in its difference form gives
```
wδ(S minus bar(S)) + wδ(bar(S) minus S) ≤ wδ(S)+wδ(bar(S)).
```
The two summands on each side are equal in pairs, and the discarded intersection is invariant under the swap so its charge is zero. Hence an optimal charged cut is skew, selecting at most one sheet per vertex.

Read A from its plus vertices and B from its minus vertices. Its cover cut cost is exactly
```
c'(A,B)=w(boundary(A∪B))+2w(E(A))+2w(E(B)).
```
Edges from the selected region to the outside pay once, inside opposite-shore edges pay zero, and inside same-shore edges pay twice. Thus OPT ≤ OPT' ≤ 2 OPT, and the decoded deletion of the minimizing cover cut costs at most OPT'. This procedure preserves the charge and finds an actual set of charts to fail.

For several active primes, one double-cover cut tree supplies each individual surrogate optimum. The union is feasible and costs at most twice the sum of the true single-threshold optima. Overlapping cuts may improve that bound; the forest mask selection handles all active thresholds exactly when failure is confined to bridges. Neither argument resolves unrestricted #600.
