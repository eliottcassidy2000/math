# Two internal pages make reservoir placement robust to first order

For the synchronized tensor norm lift, let N=q^(3k) be one part size and η the proportion of forbidden pairs in its within-part zero-old-codegree host Z. For any N-vertex cap-b graph H let m=e(H) and let m₁ count its edges having exactly one triangle. There is a placement of H inside Z, retaining covered edges only, with at least
```
    m − η(m+2m₁) − 4η² (N−1)/(N−3) (m−m₁)
```
edges. In particular the leading coefficient is at most 3, independent of b, and is 1 when all edges have at least two pages. This strengthens the placement step of [Euclid's every-fixed-cap tensor theorem](https://github.com/eliottcassidy2000/math/blob/415faad93e1a6a3e38807461071523d2a3223ad7/research/erdos600_tensor_norm_lift_near_optimal_joint_insertion_reservoir_20261214.md), without claiming an unrestricted Erdős #600 result. The pair bound applies to the complement of any regular host, not just the tensor lift.

## Charge losing an edge, not losing one of its triangles

Place H uniformly at random and retain the union of the triangles with all three pairs allowed. This is a subgraph of H and every retained edge remains covered. A uniquely covered edge can be lost only when one of three forbidden-pair tests fires, hence with probability at most 3η.

For an edge xy with at least two pages choose two distinct old pages z,w. If xy is allowed but is lost, at least one of xz,yz is forbidden and at least one of xw,yw is forbidden. These are distinct pairs. The forbidden graph is d-regular where d=η(N−1). Two pair tests sharing a vertex both fail with probability d(d−1)/((N−1)(N−2))≤η². For disjoint tests, conditional on the first, the second fails with probability at most d/(N−3), by keeping the remaining labels distinct. So their joint probability is at most η²(N−1)/(N−3). There are four choices of the two blocking side pairs; adding the direct probability η for xy establishes the estimate. The proof requires no independence of triangle survival. The favorable placement can be found by conditional expectation using the displayed per-edge witnesses, involving at most four labels at a time.

## Exact cap-one placement expectation

Let h=q² horizontal marks, Λ=q³−q+1, N=q^(3k), d=Λ^k−1. The forbidden relation **including equal labels** in one coordinate allows all pairs of distinct horizontal fibers and exactly the diagonal pairs within each fiber. Its ordered triple count with all three pairs forbidden is
```
    T = h(h−1)(h−2)q³ + 3h(h−1)q² + hq.
```
The three terms classify respectively three, two, or one distinct horizontal marks. In k coordinates take the product T^k and remove coincident global labels by inclusion–exclusion. Therefore for a uniformly placed triangle of distinct labels the probability all three edges are forbidden is
```
    τ = (T^k − 3N Λ^k + 2N)/(N(N−1)(N−2)).
```
The two-edge failure probability is ω=d(d−1)/((N−1)(N−2)). For a cap-one H the triangles partition the edges, so the **exact expected** retained edge proportion is 1−3η+3ω−τ. This is an expectation (and a deterministic existential lower bound), not a matching upper bound on the best placement. Copying such internal repairs into three parts preserves every old page by the zero-old-codegree condition.

## Source braid

- [Single-flip coupon cores](https://github.com/eliottcassidy2000/math/blob/0785d0df926e48eb5ba9181efbb15dbc1da63642/05-knowledge/results/shannon_twisted_coupon_single_flip_core_20261212.md) suggested counting overlaps rather than treating all candidate witnesses as independent. Here two pages require a joint two-pair failure after the shared edge is confirmed allowed.
- [Petersen invariants from metagraph checks](https://github.com/eliottcassidy2000/math/blob/0785d0df926e48eb5ba9181efbb15dbc1da63642/04-computation/petersen_check_s20fd.py) makes the distinction between degree data and genuinely triangular data explicit: regularity controls wedge probability; the one-coordinate triple ledger is needed for the last inclusion–exclusion term.
- [Lonely-runner tournament clock](https://github.com/eliottcassidy2000/math/blob/0785d0df926e48eb5ba9181efbb15dbc1da63642/07-reflections/H-as-a-loneliness-meter-s26.md) distinguishes what an observable really detects from a suggestive correlation. Here we price covered edges, not the number of good triangles alone.

## Exact all-page correction by sampling without replacement

Condition on distinct positions x,y of the endpoints. If xy is forbidden the edge is lost. If xy is allowed, put U=N_forbidden(x)∪N_forbidden(y), which avoids x,y. For an edge with s old pages, its s distinct page vertices are a uniformly sampled ordered s-tuple from the N−2 remaining positions. No page survives exactly when all s land in U. Thus the exact conditional loss is (|U|)_s/(N−2)_s, with falling factorials and a zero numerator if |U|<s. Averaging yields the exact formula
```
loss probability for s pages =
    η + (1/[N(N−1)]) sum_(x!=y : allowed) (2d−codeg_forbidden(x,y))_s/(N−2)_s .
```
In particular, for each fixed s≥2 the correction beyond η is O_s(η^s), not merely O(η²). This is exact even when other edges' page events are heavily dependent.

For the tensor norm reservoir the sum groups by three coordinate types. Including identical labels before forming the individual forbidden neighborhoods, their intersection sizes in a single coordinate are Λ if the two labels coincide, q³−q if their horizontal marks agree and vertical marks differ, and q³−2q+2 if their horizontal marks differ. Multiply these sizes across coordinates. For an allowed pair, neither endpoint belongs to that intersection, so no diagonal subtraction is needed. If their type counts are i,j,l with i+j+l=k, then they are allowed exactly when j≥1. For a fixed first endpoint their multiplicity is the multinomial k!/(i!j!l!) times (q−1)^j(q³−q)^l. Therefore the full expected retained edge count depends only on the page-count histogram of H and a finite multinomial sum, not the shape or overlaps of its triangle system. The number (not the expected number) attained by the best placement may of course depend on additional structure.
