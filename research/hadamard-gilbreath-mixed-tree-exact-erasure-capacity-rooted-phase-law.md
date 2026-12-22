# Exact erasure capacity for every mixed reversal forest

Extend [Parmenides's matching-reversal capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/51f68bd6bc3d58f1f450b44409fb7a2a6e5f885b/abstract-concepts/gilbreath-matching-reversal-erasure-capacity.md) to any set F of flipped edges of a common tree T. Let W be the vertices of flipped degree exactly one, L=|W|, and H_w the component of T minus w's sole flipped edge containing w.

**Theorem:** If F is nonempty, the exact minimum eligible joint source-pair product over every orientation O and its F-reversal is
    m(T,F)=L−max_(r in W) #{w in W : r in H_w}.
Consequently maximum arbitrary phase erasure tolerance is m−1. If F is empty the minimum product is 1. This concerns feasibility with the full phase bank, not the smallest protected bank.

## Root calculation

Orient T away from r. The first chart has one source. Every nonroot source w of the second chart must have its parent edge flipped and its child edges unchanged. Thus it is in W and r is outside H_w. There is also the root itself if and only if its F-degree is zero. This prices any root exactly.

Moving a root inside a nontrivial flipped component to a leaf of that component changes no half-tree memberships from other components and gains one in its own component if the former root was internal. From a singleton component, move to a nearest nontrivial component and then a leaf there. The path crosses no flipped edge from any other component, and the new leaf is in precisely one half-tree of its own component (the former root could belong to at most one). The extra singleton-root source disappears. Thus it suffices to root at a flipped leaf.

## Why arbitrary orientations cannot improve the rooted minimum

Let a,b be the source counts in the two charts, A=a+b. Let C be the number of nontrivial flipped components, J the number of singleton components, and s the number of singleton quotient sources. Each flipped leaf is a potential source in exactly one chart, unless an incoming common edge at that leaf kills it. If g distinct flipped leaves are killed, then A≥L−g+2s. The common quotient has C+J−1 edges, at least J−s entering singleton components, so g≤C−1+s. Hence A≥L−C+1+s. Since L≥2C, C≤A−1−s and L≤2A−2−2s.

If a=1 or b=1 the orientation in that chart is already rooted (interchanging charts only reverses the same F). Otherwise a,b≥2 and ab≥2A−4. When L≤2A−3 we can root at any flipped leaf to get product ≤L−1≤2A−4. The sole remaining possibility has L=2A−2, C=A−1, s=0 and g=C−1. In particular C≥3 and some common arrow enters a flipped leaf w. The tail side after deleting that common edge contains another nontrivial flipped component: if it consisted entirely of singleton quotient vertices, an induced source there would also be a global singleton quotient source, since the sole boundary arrow points out. This contradicts s=0. Root at a flipped leaf r of that other component; then r belongs to H_r and H_w with r≠w, giving product ≤L−2=2A−4≤ab. Hence all orientations are bounded below by the minimum rooted product.

The full bank survives e arbitrary erasures iff every orientation has at least e+1 pairs, completing the result.

## Special cases and algorithm

For a matching C>0 the two half-trees of every flipped edge are complementary, so m=2C−C=C. For one fully flipped tree the H_w are singleton leaves, so m=L−1. If all common edges attach only at flipped-interior vertices, a root outside a flipped component is in none of its half-trees, hence also m=L−1, agreeing with the independently derived interior-join bound. The formula applies even with singleton components.

Coverage changes by +1 crossing toward a flipped leaf and −1 crossing away, with both changes cancelling on an isolated flipped edge. Crossing other edges leaves coverage unchanged. Once the initial coverage is counted, one tree traversal finds its maximum in linear time. Exact random orientation checks on 1000 trees/masks of each order 4..15 found no non-rooted improvement before the proof.

## Three archive lenses

- [S56 intrinsic tournament LCA ports](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session56_rmq_lca_connections_20261025/tournament-hierarchy/REPORT.md) keeps the named port rather than merely the module label; the objective here is a sum of marked half-tree incidences.
- [S22 odd-shore center deficit](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/odd_shore_deficit_centers_20261021/session22-centers/PROOF.md) suggests keeping the exceptional center ledger; the only tight case has no singleton sources.
- [S147 unicyclic deletion](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session147_square_sum_20261103/unicyclic/THEOREM.md) keeps physical bridges named, which here gives the linear rerooting law.

Formal local phase availability, not a prime-adjacency or leading Gilbreath result.
