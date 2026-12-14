# Norm-product reservoirs work at exponentially growing page caps

The [norm-product insertion theorem](https://github.com/eliottcassidy2000/math/blob/415faad93e1a6a3e38807461071523d2a3223ad7/research/erdos600_tensor_norm_lift_near_optimal_joint_insertion_reservoir_20261214.md) treated each fixed cap b. In the same explicit cap-one host G_k, with three parts of size N=q^(3k) for fixed q=3^a≥3, the maximum gain is still **(3+o(1))F_b(N) uniformly for every integer 1≤b≤(q+1)^(k/4)**. More generally, use any exponent α with 0<α<1−1/q, α log(q+1)<log q, and
```
D(α || 1−1/q) > α log(q+1),
```
where D is binary relative entropy. The guarantee is uniform for every b≤(q+1)^(αk). This is about explicit test hosts and not the unrestricted [Erdős #600](https://conjectures.io/problems/erdos600-erdos-600-parts-i) gap.

## Designate one page per edge, not all pages

For a graph H with every edge in one to b triangles, choose one distinguished witness triangle T_e for each edge e. This is a *marked list with one entry per edge*. Given a dense permitted-pair host Z with forbidden proportion η, place H by a uniform random bijection and retain the union of all designated triangles whose three pairs are permitted. Every included edge has at least one page and has no more than b because it lies in a subgraph of H. An original edge is guaranteed to remain whenever its *own* chosen triangle survives, an event of probability ≥1−3η. Consequently this retains at least (1−3η)e(H) in some placement, uniformly in b; no upper page budget enters the lower estimate. Repeated designations are counted with their multiplicities in the expectation. Conditional expectation over partial vertex bijections makes the choice deterministic with the same guarantee, evaluating the expected number of good designations by enumeration of at most three still-unmapped vertices.

Use the norm product's three within-part zero-codegree hosts Z_k with `η=((q³−q+1)^k−1)/(q^(3k)−1)`. Any three internal repairs in them can be inserted jointly without changing any old page: a triangle using one new internal edge and two old edges would contradict zero old codegree, and a triangle with at least two new internal edges stays inside one part. This gives gain at least 3(1−3η)F_b(N) for **every** b, not merely the range of the theorem.

## Count exceptional cross edges by entropy, then charge their pages

For fixed alpha in the asserted range and large k, b<2q^k. Thus every added same-part edge has old codegree zero by the exact norm-product table. A cross-part pair with J bad coordinates has old codegree (q+1)^J, so if it is inserted, J≤αk. For uniform vertices from two specified distinct parts, the bad-coordinate count is a binomial with success probability θ=1−1/q. The elementary binomial bound gives the number of candidate cross pairs over the three pairs of parts at most 3N² exp(−k D(α||θ)). This bound is uniform in b.

An added same-part edge that has no internal page must be supported by a triangle using an added cross edge: two old cross edges cannot close it. Each added cross edge supports at most b such edges, because every triangle spanning two parts has at most one same-part edge. Keep only the edges in at least one wholly internal triangle, in each part; these retained subgraphs each have at most F_b(N) edges. Hence the total gain is at most
```
3F_b(N) + 3(b+1) N² exp(−k D(α||θ)).
```
Use the [all-order Behrend–Ruzsa–Szemerédi lower bound](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Combinatorics/Extremal/RuzsaSzemeredi.html), F_b(N)≥F_1(N)≥N² exp(−O(√log N)), to see that the upper excess relative to F_b(N) is exp(−[D−α log(q+1)]k+O_q(√k)). Together with the page-designation lower bound, both errors decay exponentially in k.

For q=3 and α=1/4, the entropy margin is (1/4) log(2187/2048)>0; for larger q and the same alpha it increases, by differentiating log q−(1/4)log(q²−1) plus a constant (equivalently the derivative of the full margin is 1/q−q/[2(q²−1)]>0). Also (q+1)^(1/4)<q. Thus even at q=3 the valid caps grow as 2^(k/2); the theorem is not simply a fixed-cap statement with changing constants.

**Conceptual transfer.** Selecting one exact witness before packing changes the loss from O(bη) to O(η). Degree counts tell us how many pages an edge has, but that information is not needed to preserve one marked page. The cross-part analysis, in contrast, really does use the upper page cap, and its exponential entropy margin sets the present range.
