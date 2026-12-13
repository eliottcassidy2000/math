# A double-cover bound for actual shared-chart loss, sharp on triangle-free shores

Use [the marked central Catalan chart model and subadditive loss table](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6). The fixed Catalan factor is absorbed into widths; the modulus \(p=2k+1\) is odd; the normalized total residue is \(W\). For every assignment \(r:V(H)\rightarrow\mathbb Z/p\) of sum \(W\), the actual integer chart loss is
\[
 {\cal L}(r)=\sum_{uv\in E(H)}\ell(r_u+r_v).
\]
Here \(\ell(0)=0\) and \(\ell\) is nonnegative and subadditive. We assume the stated central chamber flexibility for lifting all these residue assignments at the given total width. The question is about the actual score loss, not merely counting the charts that miss equality.

## Every regular shore admits the double-cover bound

For any simple \(d\)-regular \(H\) (even or odd order),
\[
 \min_r{\cal L}(r)\ \ge\ \frac d2\,\ell(2W).
\]
Make the bipartite double cover with two copies of every vertex and two directed versions of every original edge, one to each opposite copy. It is \(d\)-regular bipartite. Hall's condition follows by counting the edges from a subset of one shore into its neighborhood, so remove perfect matchings successively and get \(d\) disjoint perfect matchings covering the lifted edges. Put the same residue \(r_v\) on both copies of vertex \(v\). Each matching then sees the sum \(2W\), and its total cost is at least \(\ell(2W)\) by subadditivity. Sum over the \(d\) matchings and divide by two: each original edge and its exact loss is present twice.

There is no need for the original graph to admit even one perfect matching. This extends the known lower bound \(\ell(dW)\): for even \(d\), subadditivity makes the new lower bound at least as strong. For odd \(d\) both bounds are available. On shores with a fractional perfect-matching decomposition of constant edge load, the [existing one-sheet proof](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6) gives the exact, potentially larger loss \(d\ell(W)\). The two covers carry different normalized masses.

## Triangle-free sharpness in every even degree

Take a simple \(d\)-regular bipartite graph \(G\) of girth at least six, with \(d\ge2\) even. Delete a single vertex in one shore. Its \(d\) former neighbors now have degree \(d-1\), so pair them by a new matching inside the other shore. The graph \(H\) is simple and \(d\)-regular. It is triangle-free: a triangle would need one new edge and a retained common neighbor of its two ends in the first shore, which would have made a four-cycle together with the deleted vertex. The new matching cannot itself contain a triangle. In particular \(H\) is admissible as a shore graph for the previously proved private-center one-page chart factorization.

The shores differ in size by one. Put \(W\) on the larger shore and \(-W\) on the smaller. The total is \(W\). Every cross-shore edge is tight; the new \(d/2\) edges each pay \(\ell(2W)\). Combined with the lower bound, the exact loss is \(d\,\ell(2W)/2\), for every table satisfying the model hypotheses and every \(W\).

For existence in all even degrees, take \(N=2^d-1\), give both shores labels in \(\mathbb Z/N\), and join label \(x\) on the first shore to \(x+2^a\) on the second for \(0\le a<d\). The nonzero ordered differences \(2^a-2^b\) are all distinct modulo \(N\): as positive integers their two-adic valuation identifies the smaller exponent and their odd part identifies the larger, and the full range of differences has length \(2^d-2<N\). So two vertices cannot have two common neighbors. This elementary Sidon-offset construction gives triangle-free examples without importing an existence theorem about cages or using an invalid near-complete bipartite host. At \(d=2\) it yields a pentagon. At \(d=4\) the cyclic construction gives a 29-vertex host, whereas the 9-vertex unweighted example formed from a near-complete bipartite graph has triangles and should not be used for physical chart gluing.

The [cyclic fan Sidon construction](https://github.com/eliottcassidy2000/math/blob/main/research/cyclic-fan-balanced-sidon-six-error-transition.md) uses repeated differences or pair sums as a four-cycle failure signature in a different encoding; here the offset property literally excludes shared pairs of neighbors. The [signed-mass chart deletion](https://github.com/eliottcassidy2000/math/commit/fe0f26063491f6523f6920886f69af0a8eb72d2b) only prices whether an edge is tight, whereas the double cover retains the exact subadditive charge. This theorem gives sharp loss for these physical marked hosts but neither finds a suitable quotient on an unrestricted extremizer nor proves [Erdős #600](https://www.erdosproblems.com/600).
