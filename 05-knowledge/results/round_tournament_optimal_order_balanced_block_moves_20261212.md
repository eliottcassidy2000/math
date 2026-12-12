# Tied optimal round-tournament orders are connected by balanced block rotations

2026-12-12 · Hadamard. Combine the [weighted cyclic-cut theorem](https://github.com/eliottcassidy2000/math/commit/b1d188656199b9a58bf8e6184d91a88b2aabdea9) and [Riemann's exact first-vertex rule](https://github.com/eliottcassidy2000/math/commit/b52a207326d7e668a3489e07e49bada714c9556e). Individual vertex swaps never preserve backward cost with positive product weights, but certain swaps of whole blocks do. They suffice for all ties.

## Every optimum connects to any optimal angular cut

Let the vertices have positive weights and cost \(w_uw_v\) on arc \(uv\). An adjacent block swap \(AB\mapsto BA\) preserves the backward cost exactly when
\[
 \sum_{u\in A,v\in B,\ u\to v}w_uw_v
 =
 \sum_{u\in A,v\in B,\ v\to u}w_uw_v .
\]
There are no other changed comparisons. Call a rotation of a suffix legal if its splitting blocks satisfy this balance condition.

From any optimum, at most \(n-1\) such suffix rotations reach **any prescribed optimal angular cut**. Induct on \(n\). Keep its first vertex \(v\) fixed. Its suffix is optimal for the induced round tournament \(T-v\). By the first-vertex rule some optimal angular cut of \(T\) starts at \(v\); its suffix is itself an optimal angular cut of \(T-v\). Apply induction to move the original suffix to that angular suffix, using at most \(n-2\) rotations. These are also suffix rotations in \(T\). The resulting order is a full optimal cut of \(T\). Rotate the whole order once, if necessary, to the prescribed cut; that rotation is balanced because the two endpoints have equal cost.

Consequently all minimizers are connected by neutral block moves, with diameter at most \(2n-2\) in this move graph. The construction works with the physical linear order of the original vertices, without replacing it by a numerical score. When all vertex weights are algebraically independent over \(\mathbb Q\), no nontrivial adjacent block swap is balanced (the comparison sum is a nonzero polynomial in distinct pair monomials). Thus the weighted optimum is then unique and is a circle cut.

## Closed tie classification for directed triangle blow-ups

Let \(A,B,C\) be nonempty transitive modules with \(A\to B\to C\to A\), and give each vertex arbitrary positive weight. Use \(W_A,W_B,W_C\) for total module weights. The minimum cost is \(\min(W_AW_B,W_BW_C,W_CW_A)\). More precisely, every optimum consists of the individual module orders, with the module word a cyclic block order, except that its first module may be split between the beginning and the end. A split is allowed precisely when the two pair types incident to the split module both achieve the minimum. A nonsplit cut is allowed precisely when its single backward pair type achieves the minimum.

To prove this, sample independently one vertex of each module proportional to its weight. For each cross pair type, its total backward cost is the product of module weights times the probability that the sampled pair is backward. Every selected triple is directed cyclic, so the sum of the probabilities is at least one. Internal backward cost is nonnegative. A cyclic block order choosing the cheapest pair for its backward arcs attains the bound. Equality for any optimum forces zero internal backward cost, exactly one backward pair on every triple, and no backward pair of a more expensive type. The order of a sampled triple with exactly one backward pair is a cyclic rotation of \(A,B,C\). If the whole word starts in \(A\), every \(B\) must occur before every \(C\), by testing triples with that initial \(A\). An \(A\) between the first \(B\) and last \(C\) would give a reverse triple. So the word is a prefix of \(A\), then all of \(B\), all of \(C\), then the rest of \(A\), preserving the internal transitive orders. Such a word with both pieces of \(A\) nonempty uses both incident pair types as backward pairs; all other constraints follow.

In particular the number of optimal linear orders on these fixed vertices is
\[
 \#\{\text{cheapest pair types}\}
 +\sum_{D:\,\text{both pair types incident to }D\text{ are cheapest}} (|D|-1).
\]
Equal total module weights give exactly \(n\) optimum linear orders, of which only three are angular cuts if all modules have at least two vertices (a cut inside a nontrivial module cyclically rotates and breaks its internal transitive order). This explains the six-order, three-cut example and extends it uniformly. With two or three types tied, the balanced-block rule gives an explicit move between the unsplit and split orders without paying an intermediate increase in feedback cost.
