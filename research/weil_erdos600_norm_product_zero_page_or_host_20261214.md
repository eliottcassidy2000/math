# Product norm lifts have a nearly complete repair host despite no local moves

Fix q=3^r, r≥1, and form a k-coordinate version of [Ramanujan's norm lift](https://github.com/eliottcassidy2000/math/blob/d4d71c0884555891cf31f27e7c12135e0c21c094/research/ramanujan_erdos600_quadratic_norm_lift_vertical_batch_20261214.md). Synchronize the three part labels but use the quadratic norm shift condition independently in each coordinate. Put N=q^(3k); the graph has 3N vertices and 3q^(5k) old edges. It is cap one, blocks every single edge and every single-center insertion, and has no remote center for any old edge. Nevertheless its maximum insertion-only cap-two gain G obeys
```
3τ F₂(N) ≤ G ≤ 3 F₂(N),
```
where τ is the density of triangles among three distinct uniformly chosen vertices of the allowed graph in one part. In particular at any fixed q and k→∞, **G=(3−o(1))F₂(N)**. The same statement holds with cap one and F₁(N) for the augmentation. These are test families, not extremizers or an unrestricted Erdős #600 result.

## The allowed pairs use OR, not AND

The vertex label in each part is a k-tuple of elements (h,b)∈F_(q²)×F_q. Between consecutive parts an edge is present precisely if all k differences pass the norm test b=Q(h). Cross-part codegree is the product of the one-coordinate counts: all factors equal 1 on an old edge, and any failed coordinate gives the factor q+1. This proves cap one and blocks every cross-part nonedge.

For two labels in the same part, a coordinate is called a vertical disagreement if the horizontal entries agree but the vertical entries are distinct. One other part contributes a product of difference counts, with factors q² for identical symbols, q for distinct horizontal entries, and zero for a vertical disagreement. Both other parts have the same product. Thus the codegree is zero iff at least one coordinate is a vertical disagreement; otherwise it is at least 2q^k. Every permissible new edge must therefore be within a part and lie in the graph **J of pairs with at least one vertical disagreement**. The single-coordinate relation is q² disjoint cliques of size q; J is their disjunctive power, not a disjoint union of high-dimensional fibers.

A triangle containing exactly one new edge would give that new pair an old common neighbor, which the test forbids. A triangle with two new edges would have all three vertices in the same part and could not contain an old edge. Consequently the old pages never change: one may insert precisely the cap-two subgraphs of J, independently in the three parts. This uses the [marked product geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) and the [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) in different roles: codegrees multiply on synchronized parts, while possible repair edges are read from a zero in *any* factor. In particular new spokes centered at a single vertex cannot make a page; there is no legal one-edge repair either. The same part argument as in the base lift rules out a remote center.

## Keeping complete triangles under a random placement

Place an arbitrary N-vertex cap-two extremizer uniformly at random on J. Retain the union of its triangles all three of whose edges are allowed in J. A retained edge still has at least one triangle and cannot gain any, so the result respects the cap. Fix one original triangle through each original edge. The event that its three labels form a triangle of J has probability τ and suffices to keep that edge. Linearity of expectation gives an embedding with at least τ F₂(N) retained edges. The opposite inequality in the theorem is immediate part by part. The proof at cap one is identical.

Here is a closed expression for τ. Put v=q³, d=v−q+1, and
```
b = q²(q²−1)(q²−2) q³ + 3q²(q²−1) q² + q³.
τ = (N³ − 3N² d^k + 3N d^(2k) − b^k)/(N(N−1)(N−2)).
```
In one coordinate, a vertex has d non-disagreeing labels, including itself. The number of ordered triples with no vertical disagreement on any pair is b: split by whether the three horizontal entries are all distinct, exactly two equal, or all equal, and require equal vertical labels within each coincidence. Inclusion-exclusion on the three disallowed-pair events gives the numerator above, since constraints on two pairs sharing a vertex count N d^(2k) triples. Eligible triangles have distinct labels automatically, which gives the denominator. In particular, the proportion of forbidden distinct pairs is (d^k−1)/(N−1); hence τ≥1−3(d^k−1)/(N−1) and τ→1 exponentially in k for fixed q.

For q=3,k=2 the ground coordinate count is b=15,579 (direct enumeration of 27³ triples gives the same integer), the allowed degree is 104 on each 729-vertex part, and the eligible graph has 2,560,248 ordered triangles by the formula. The theorem is not a method for finding repair sites in arbitrary dense extremizers.
