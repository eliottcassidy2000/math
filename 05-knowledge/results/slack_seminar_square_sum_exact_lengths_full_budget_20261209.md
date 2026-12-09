# Exact prescribed square-sum path lengths at the full square-root budget

This closes the subpower loss in [Euler's exact-length construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796859391013479), using the [robust constant diameter](slack_seminar_square_sum_three_step_robust_linkage_20261209.md) and the [genuine triangle abundance](slack_seminar_square_sum_exact_radius_two_and_triangle_packing_20261209.md). The useful change is to spend a constant number of triangles per path, not one triangle per requested unit of length.

**Theorem.** There are absolute \(c>0\) and \(L_0\) such that in the full square-sum graph on \([N]\), after deleting Z, every family of disjoint prescribed pairs \((x_i,y_i)\) with edge lengths \(\ell_i\ge L_0\) can be routed disjointly at their exact lengths, using only genuine square-sum edges, provided
\[
 |Z|+\sum_i \ell_i\le c\sqrt N .
\]
This does not prescribe arbitrary small lengths or assert a spanning linkage.

## A constant correction chain survives any square-root-size exclusion

The genuine graph has \(\Omega(N^{3/2})\) triangles, for example by choosing three distinct even roots with square sums in \([N/2,3N/4]\) and solving for the vertices. Two distinct vertices \(v,w\) have at most \(N^{o(1)}\) common neighbors by factoring a difference of squares. Combining this with the uniform \(O(\sqrt N)\) upper degree bound shows that one vertex lies in at most \(N^{1/2+o(1)}\) triangles. Excluding \(O(\sqrt N)\) vertices therefore removes at most \(N^{1+o(1)}\) triangles. Among the remaining ones prune low triangle-degree vertices until every surviving vertex has triangle-degree \(\ge c_1\sqrt N\): deleting \(N\) vertices of smaller triangle-degree cannot remove all the edges if \(c_1\) is small enough.

For any fixed integer t this core supplies a loose chain of t triangles. At the current exit port, excluding the constant number of already used vertices spoils only \(N^{o(1)}\) possible triangles per vertex, hence cannot exhaust the degree. Choose the next triangle meeting the chain only at that exit and designate a fresh exit. The chain's end-to-end paths offer every length t through 2t, by choosing the edge or the two-edge arc in each triangle.

## Spend the desired length on an ordinary trunk

Let D be a robust diameter bound for the square graph after at most \(c_0\sqrt N\) deletions, with \(c_0\) fixed small. Fix \(t\ge3D\), then \(L_0=2t\). Work greedily over the pairs, always excluding previous paths and other terminals.

For the current length \(\ell\), first reserve a simple ordinary trunk of length \(\ell-2t\) among the unused, nonterminal vertices. This is possible by greedy graph-path growth: after the exclusions the genuine minimum degree is still \(\Omega(\sqrt N)\), and choosing c suitably small makes the requested trunk shorter than that minimum degree. Length zero just means one reserved vertex. Next reserve a disjoint loose chain of exactly t triangles as above, excluding the trunk and terminals. Use three short connectors, from x to the trunk's entrance, from the trunk's exit to the chain's entrance, and from the chain's exit to y. A connector avoids all other reserved vertices except its own two ports, and all previous connector interiors. All these exclusions are still within the small square-root budget, so each connector has length at most D. In the length-zero trunk case the two connectors deliberately meet at its single reserved vertex, with no other overlap.

If the sum of their lengths is \(b\le3D\), the chain must supply precisely \(2t-b\), which is in \([t,2t]\). It can. The concatenation is simple and has length
\[
 (\ell-2t)+b+(2t-b)=\ell.
\]
The number of vertices reserved during this step is \(O(\ell)\), including unchosen triangle detours; completed routes consume exactly \(\ell+1\) vertices. The global condition with a small enough c therefore supports every step at the full square-root scale.

The distinction is between a **long rigid portion**, supplied cheaply by minimum degree, and a **constant adjustable portion**, supplied by a loose triangle chain. Only the latter absorbs the connector length error, so it need not grow with the input budget.
