# The sharp universal positive gap for binary-weight Hall leakage

For an integer matrix A on n sites, with one or two entries per row and nonzero magnitudes in {1,2}, put h=min_(x≠0)||Ax||_1/||x||_1. Then either h=0 or
```
h ≥ 1/(2^n−1).
```
The bound is attained, already on a path with one unary row. It gives the exact worst possible positive gap in the full binary-weight sparse model. More generally, if the nonzero integer magnitudes are at most M, then h=0 or h≥1/(n M^(n−1)). The proofs allow either sign on row entries; positive matrices already give equality in the binary case.

Take the [active-tree optimum](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) on a nonempty support of size k≤n. For each v in that support, orient the same tree away from v and multiply the coefficient at the child on every row. This is the magnitude of the corresponding cofactor, because eliminating the leaves gives the determinant as the product of those entries. Assign the relative signs from the tree relations. The resulting primitive integral kernel vector has every magnitude at most M^(k−1), so its total mass is at most k M^(k−1), while its nonzero integer output norm is at least one when h>0. This proves the general bound and bounds the denominator of the optimal reduced fraction by the same quantity.

For {1,2}, the primitive magnitudes are powers of two, at least one equal to one; the exponent can change by at most one along an active tree edge. If the largest exponent is K, a tree path from a least to a largest magnitude must contain all levels 0,...,K. Every other site has weight at most 2^K. Hence the total source mass is at most
```
(2^(K+1)−1)+(k−K−1)2^K = (k−K+1)2^K−1 ≤ 2^k−1.
```
The last expression increases for 0≤K≤k−1. Thus the optimum has reduced denominator at most 2^n−1, which genuinely improves the coarse n·2^(n−1) bound.

For equality use the unary row |x_0| and n−1 path rows |2x_(i−1)+x_i|. The matrix is triangular and invertible, so its minimum is positive. The input x_i=(−2)^i makes every path output vanish and the unary output equal one. Its source mass is 2^n−1. This attains the universal bound without a cycle; the [triangle construction](https://github.com/eliottcassidy2000/math/blob/f46c127d73546c4226f31524e201f1beaf0eea8b/research/erdos600_hall_subcubic_constant_weight_exponentially_small_leakage_20261214.md) instead shows the same exponential scale without using unary rows. The simple unary-free subclass is treated exactly below.

This quantifies the worst precision needed to distinguish zero from positive leakage using only an additive oracle; it is not a relative-approximation hardness result or a statement about the all-order Erdős #600 gap.

## Exact improved gap with no unaries and a simple graph

For n≥4, if every row has exactly two entries and the parent graph is simple, the least possible **positive** binary-weight leakage is instead
```
1/(2^(n−1)+1).
```
The extremizer can be positive, bipartite, subcubic and outerplanar. This sharpens the unary-free exponential example to its optimal constant for simple graphs.

As above use a primitive active-tree input with k live sites, maximum exponent K, and integer output mass. If k<n, its source mass is at most 2^(n−1)−1; the same holds if k=n and K≤n−3. Neither case beats the asserted bound. When k=n, all rows are internal to the support. A row of nonzero output magnitude one must compare either two sites of exponent zero, or sites of exponents zero and one, with opposite signs: a pair of exponents at least one gives an even output, and if one exponent is zero while the other is at least two the unequal amplified magnitudes differ by at least two.

If K=n−1 there is a unique site at each exponent, and the zero-row tree must join the consecutive exponent levels. Its only viable unit-output comparison would be the pair zero/one, already occupied by a tree row. Simplicity rules out another such row. The output mass is at least two, so the ratio is at least 2/(2^n−1). For K=n−2 exactly one exponent l is repeated. If the output mass is ≥2, the source mass is at most 2^(n−1)−1+2^(n−2), still giving a larger ratio than claimed. If the output mass is one, consider its one offending row. Two exponent-zero vertices can only occur with l=0. If not directly joined by the tree, their tree path must go through the sole exponent-one vertex and have length two; they then have equal signs. The alternative offending comparison of exponents zero and one requires l=1: if exponent one is unique, a tree path from a zero vertex to it must stay at exponent zero until reaching it, and can have length at most two. A length-one pair is already occupied, while length two forces like signs. Thus a unit output can only occur with the repeated exponent l=1. Its source mass is 2^(n−1)+1 as required.

For equality start with four sites taking values (1,−2,4,−2), and rows
```
|2x_0+x_1|, |2x_1+x_2|, |x_2+2x_3|, |x_3+x_0|.
```
The first three are zero and the last costs one. Attach the remaining n−4 sites in a doubling path starting at x_2. The total source mass is 2^(n−1)+1. The row kernel is trivial: the first three rows fix every cycle coordinate as a multiple of x_0, and the closing row then forces x_0=0; the path propagates zero. Thus the leakage is positive and the stated input attains the universal bound. The extremizer is bipartite: this example needs **magnitude** holonomy, not an odd-cycle sign defect. The [balanced-sign flow certificate](https://github.com/eliottcassidy2000/math/blob/76f0500882fb2bc229fd0a92a1127a2e0f24eca9/research/erdos600_hall_balanced_sign_leakage_exact_flow_certificate_20261214.md) remains applicable.

## Rigidity of the binary equality cases

[Euler's parallel-row classification](https://github.com/eliottcassidy2000/math/blob/123ba9f7399d0a5e8d598ba11bf42e0736d08543/research/erdos600_hall_binary_parallel_unaryfree_sharp_gap_20261214.md) identifies where the full gap can be attained without a unary row. For completeness, the unified positive-coefficient classification is as follows, up to relabeling and repeating rows that vanish on the extremizing input.

- **Unrestricted gap 1/(2^n−1).** Equality forces unit integer output and a primitive magnitude vector using all n levels, one site each, so the active tree is the full doubling path. A nonzero row of unit output can only be a unary row of weight one on the least site, or one extra (1,1) row on the first pair. Exactly one of these occurs. The other rows must vanish, and are copies of the existing doubling comparisons. In particular the case n=1 needs the unary.
- **Simple unary-free gap 1/(2^(n−1)+1), n≥4.** Equality forces exactly one unit output row, two magnitude-two sites, and precisely one site at every other level from 0 to n−2. The unit row joins the unique magnitude-one site to one of the magnitude-two sites with opposite signs, with weights (1,1). The path in the zero-row tree from the least site to that magnitude-two site must start through the *other* magnitude-two site. It cannot then go directly to its target because a two-edge path has like signs. It must pass through the unique magnitude-four site, and must descend at once: any further ascent would force a revisit to the unique magnitude-four site to reach its target. So the zero path runs through magnitudes 1,2,4,2. The remaining larger sites necessarily form the doubling tail attached at four. The only potential additional zero comparisons join opposite signs at neighboring levels; these pairs are exactly the already present doubling edges, or the already occupied pair of the unit row. Simplicity prevents adding any of them.

Thus the sharp simple unary-free example is unique as a weighted parent graph for each n, and one marked parallel comparison explains precisely how the full binary precision gap can reappear without a unary.
