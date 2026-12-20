# All optimal two-name panel graphs from nineteen names onward

The [sharp two-name inverse norm](https://github.com/eliottcassidy2000/math/blob/17c2166804aef03d69b5be3f5b240f7160a8a999/research/hadamard-gilbreath-two-name-inverse-exact-threshold-nineteen.md) has a complete equality classification. Use the unread graph, with root r the omitted singleton. For n≥19 and 0<p<1, every optimal graph is a **single rooted triangle** with this decoration:

* Exactly two children of r; each has only leaves.
* Zero, one or two leaves at each of the other two triangle vertices.
* If t is the larger leaf count under a child of r, then
```
 4n−8−2p + t(2n−6−2p) ≤ n²−(1+2p)n+2p+p².
```
Conversely every such graph is optimal. These are unlabeled structural conditions; arbitrary relabelings, including the independently interchangeable two root children and the two nonroot triangle vertices, preserve the conclusion.

## Necessity at equality

Write H=n²−(1+2p)n+2p+p². Use the [exact inverse row costs](https://github.com/eliottcassidy2000/math/blob/fc9ef6c57b65caf73b23bff9be874c5ff9dfb025/research/hadamard-gilbreath-two-name-panels-exact-global-even-depth-stars.md). On a cycle edge let b be the number of vertices of opposite sign to r and c the number outside its component. The scaled costs minus H are:
```
negative root:             (b−1)c + b²−3b−4
positive, nonincident:     (b−1)c + b²−3b+2
positive, incident:        (b−3)c + b²−5b+2p−2
```
The exact bridge lower bound from the sharp-threshold proof is strict for an off-cycle root, so r is on the cycle. For length seven or greater a positive nonincident cycle edge already has b≥3 and is too expensive. For length five its one positive nonincident edge has b≥2, so equality forces b=2 and c=0. In a five-cycle that edge's two negative vertices are the neighbors of r. The permissible attachments are therefore only leaves on those two vertices: every first child of a positive vertex and every grandchild of a negative vertex would increase b. Each positive incident edge has b≤5, so each of those two vertices takes at most three leaves (its base b is two). This puts n≤11, impossible.

The cycle is a triangle. The negative-root edge gives b≤4 and c≤6, and each positive incident edge gives b≤5. If r has no child, every nonroot vertex of its component disagrees on exactly one of the two positive incident edges, giving n≤1+10+6=17. Suppose r has precisely one child. Let a be the number of odd-depth vertices in its tree and β the number of even-depth vertices beyond r. On the negative-root edge the two other triangle vertices already disagree, so a≤2. The two incident-edge counts together give at most 10 incidences of disagreement, counting each odd-depth root-tree vertex twice and every vertex attached to either nonroot triangle vertex once. Consequently β≥n−11−c+a. If a=2 then b=4 on the negative edge, forcing c=0, and β≥n−9. If a=1, that edge gives c≤2. When c=0 the bound gives β≥n−10. When c is one or two, b=5 is impossible on the positive incident edges, so the total disagreement bound improves from 10 to 8, again giving β≥n−10.

On the bridge from r to this sole child, the inverse incidence signs are positive at the a odd-depth vertices and negative at the β even-depth vertices. Its exact scaled cost is
```
2n+2(a+β)n−4a−(4+2p)β−2aβ−2p−4.
```
Increasing a from one to two adds 2n−4−2β≥0. Thus the cost is at least the one-star expression with β≥n−10, already strictly larger than H in the [sharp-threshold proof](https://github.com/eliottcassidy2000/math/blob/17c2166804aef03d69b5be3f5b240f7160a8a999/research/hadamard-gilbreath-two-name-inverse-exact-threshold-nineteen.md). This rules out a single child without assuming its branch is shallow.

Hence r has at least two children. They, together with the two other triangle vertices, give b≥4 on the negative edge. Its cost bound forces b=4 and c=0. Exactly two vertices have odd depth in the tree at r, both children of r; all their descendants must therefore be leaves. Every attachment at either nonroot triangle vertex must be a leaf, since a second-generation vertex would also disagree on the negative edge. The positive incident counts are three plus the leaf count at the corresponding nonroot vertex, so that count is at most two. The only remaining possible obstruction is the larger root-child bridge, whose cost is exactly the stated inequality.

## Sufficiency

Under these conditions the opposite edge costs exactly H; the positive incident edges have b in {3,4,5}, each costing less than H for 0<p<1. The two root-child bridges obey the displayed inequality. All remaining bridges are leaf bridges and cost 2n−2−2p, and measured pairs cost no more. Thus every listed graph attains H/p².

This classifies optimal synthetic panel inverses, not prime-run frequencies.
