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

For equality use the unary row |x_0| and n−1 path rows |2x_(i−1)+x_i|. The matrix is triangular and invertible, so its minimum is positive. The input x_i=(−2)^i makes every path output vanish and the unary output equal one. Its source mass is 2^n−1. This attains the universal bound without a cycle; the [triangle construction](https://github.com/eliottcassidy2000/math/blob/f46c127d73546c4226f31524e201f1beaf0eea8b/research/erdos600_hall_subcubic_constant_weight_exponentially_small_leakage_20261214.md) instead shows the same exponential scale without using unary rows. No exact constant is claimed here for the unary-free subclass.

This quantifies the worst precision needed to distinguish zero from positive leakage using only an additive oracle; it is not a relative-approximation hardness result or a statement about the all-order Erdős #600 gap.
