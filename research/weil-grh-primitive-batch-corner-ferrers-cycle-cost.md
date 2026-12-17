# Batch corner writes: long bipartite cycles defeat the one-arrival norm bound

The [integral conductor board](https://github.com/eliottcassidy2000/math/blob/5c5d26461212d4f57343159799cb0592e204c3f8/research/grh-primitive-slice-exact-denominator-and-integral-image.md) writes a single prime arrival using an optimal sum of signed unit corners. For one arrival the integer ℓ¹ lower bound is attained. In batches, it need not be. The topology is the same bipartite-cycle geometry used for [primitive port erasures](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md) and [Ferrers budgets](https://github.com/eliottcassidy2000/math/blob/34db960fc41ec66e7158f1d1f6e42bc805ab6da1/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md), but the quantity being optimized is different. Here a corner is an actual permitted unit write, not a retained port.

In a two-axis CRT fiber, a unit corner is ±(e_i−e_j)⊗(e_k−e_l) with distinct coordinates on each axis. For a line-sum-zero integer array Z let W(Z) be the least number of unit corners summing to Z. The elementary lower bound is ||Z||₁/4, since each write has four entries of absolute value one.

## Exact cost of a marked alternating cycle

Put C_k=I−P on any named k by k subgrid, k≥2, with P taking row i to column i−1 cyclically. Extend by zero outside that subgrid. For every integer t≥1,
```
W(t C_k)=t(k−1),     ||t C_k||₁/4 = tk/2.
```
The construction uses the pivot column 1. With standard basis indexed from 1,
```
C_k = Σ_(i=2)^k (e_i−e_1)⊗(e_i−e_(i−1)).
```
(The resulting row 1 is e_1−e_k.) Repeating this decomposition t times proves the upper bound.

For the lower bound, use a Ferrers sign test, namely the 0–1 matrix F with F(i,j)=1 when i≤j on the subgrid. Extend the cut thresholds to the full CRT fiber by assigning arbitrary ranks to any other rows or columns while preserving the chosen ranks, for example using their respective final rank. The difference between two rows of F is a signed interval indicator. Consequently its pairing with every unit corner anywhere in the ambient grid has absolute value at most one. Other CRT fibers can be given zero. Its pairing with C_k is k−1: the diagonal contributes k, while the cyclic predecessor locations contribute only the wraparound at row 1. Thus no cancellation outside the named cycle or inside a larger grid can do better, even when t is large. This is also a dual certificate for the corresponding real linear program (integer writes are not needed for the lower bound).

## Sharp general factor for two axes

Any integer line-sum-zero matrix is an integral bipartite circulation: positive entries are edges from row to column, negative ones run from column to row, each with multiplicity. A directed simple cycle decomposition exists by following edges at balanced vertices. Every component has even length 2k and can be written using k−1 rectangular corners as above, with its own row and column orders. Because the circulation uses the signs already present on each edge, the lengths sum to ||Z||₁. Hence W(Z)≤||Z||₁/2 (with strict inequality for a nonzero finite Z). Together with the cycle theorem, the factor of two between this guarantee and the naïve ℓ¹ lower bound is sharp over growing grids. This general decomposition need not be optimal for several cycles.

These examples really can be *batches* in the projectors' integer image, not just vectors in its rational saturation. For a two-axis conductor-local cleared projector K=D P_c, take a batch count tape f equal to all ones on the chosen fiber plus C_k, and zero off the fiber. Counts are 0,1,2, so nonnegative. The constant fiber tape is killed, and Kf=D C_k since C_k is already pure. At modulus 35 the unit fibers are 4 by 6, so D=24. A four-by-four alternating cycle inside that grid has an actual (synthetic) arrival batch with optimal cost 72 corner writes, whereas ℓ¹/4 gives only 48. No claim is made about how often such a batch occurs in the primes.

For contrast, a batch on a single coordinate line retains the exact ℓ¹ price. Its cleared tensor is v⊗u₂⊗…⊗u_r with v=b f−(Σf)·1 and u_j the fixed single-arrival columns in the other axes. Decompose v by transferring one unit from negative to positive positions, at cost ||v||₁/2; expand the other columns in the usual b_j−1 differences. The lower bound ||Z||₁/2^r matches exactly. Thus the gap begins with an interaction of named axes, not with mere batching.

Related archive mechanisms: [signed overlap vs contained tensor charge](https://github.com/eliottcassidy2000/abstract-structures/blob/b6a64cdd01da2527c58c933aa474cb09450b9ece/abstract-concepts/hypergraph-contained-saturation-vs-tensor-cut-rank.md), and the [old topological shared-edge checks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/dual-face-shared-edge-faults.md). The new separating witness is the Ferrers cut pairing; it retains order and not just edge mass. It concerns streaming/compiler work, not a bound on prime cancellation, GRH positivity, or actual-prime Gilbreath lags.
