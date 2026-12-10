# Erdős #25: a growing prime-transversal criterion for ordinary density

Let distinct moduli n_i>=2 carry arbitrary single residues, activated at n_i. At each cutoff X allow an entirely new assignment of one prime divisor p_i to each active modulus n_i<=X. Suppose the maximum number assigned to any given prime is bounded by M(X), with
```
 M(X) = o(sqrt(log X / log log X)).
```
Then the activated union has ordinary natural density equal to the Haar measure of the unactivated union. In particular **any system with distinct prime representatives** works, and a fixed representative over all cutoffs is not required. The same holds with a fractional assignment of total one per modulus and per-prime capacity M; for integer capacities the flow is integral. Existence at each cutoff is equivalently the capacitated Hall inequality |I|<=M·|union_(i∈I) primes(n_i)| for every active subfamily.

This addresses a different case from the [squarefull-kernel result for bounded exponent-one rank](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation) and [Erdős's moving exceptional core](https://github.com/eliottcassidy2000/math/blob/3f02e668edbe70e87b6c9a8176af26374931112b/05-knowledge/results/erdos25_bounded_distinct_outside_primes_erdos_20261210.md). Here the first-power rank and pairwise shared parts can both be unbounded. The cutoff assignment certifies a short cofactor on almost all relevant activated hits, **without** preselecting which primes belong to the core.

## 1. The carrier pays for both truncations

Put L=log X, ell=log L, W=ceil(sqrt(L ell)), and write n_i=p_i r_i for the current assigned prime. Repeated factors of p_i are permitted. For r_i>W use only the carrier capacity:
```
sum 1/n_i <= (M/W) sum_(p<=X) 1/p = O(M ell/W).
```
Use the chart modulus Q=lcm(1,…,W)·prod_(p<=W)p. Then log Q=O(W), by the elementary Chebyshev bounds (for the lcm, sum log p over prime powers). Every fixed finite prefix lcm eventually divides Q. If r_i<=W and p_i<=W, then n_i divides Q even if p_i already divides r_i. Otherwise p_i>W is coprime to Q and r_i divides Q.

Set R=log Q+2 log L and N=X exp(−2R). A remaining rule with n_i>N must have p_i>N/W (and p_i>W for large X). Therefore its reciprocal sum, charging each terminal prime at most M times, is
```
 <= M sum_(N/W<p<=X) 1/p = O(M(R+log W+1)/L).
```
For the last bound break the range into dyadic intervals: each lies above X^(1−o(1)) and contributes O(1/L) by the Chebyshev prime-counting upper bound. Both reciprocal losses are O(M sqrt(ell/L))=o(1). Activation ensures every discarded normalized integer hit count is bounded by the same reciprocal sum: at most floor(X/n_i) integers in an activated single residue. There is no union or independence assumption in these deletions.

## 2. A constant upper bound on all surviving chart tails

On a residue chart b mod Q, the surviving cylinder is either absent, the whole chart, or one class mod the assigned prime p_i. These prime moduli are <=N, and every chart length T is >=X/Q−1>N for large X. If a mod-1 class occurs the union is full. Otherwise merge identical prime-residue pairs, allow many classes at the same prime, and let alpha be the integer-covered proportion and beta the Haar mass. Assign every covered integer to a first owner. If the proportions assigned to cylinders are c_i, then Z=sum p_i c_i 1_(cylinder i) has expectation alpha. Distinct same-prime cylinders are disjoint, distinct primes are independent, and the diagonal term is bounded using p_i c_i<=1+p_i/T. Hence
```
E Z² <= alpha² + (1+N/T) alpha,
alpha² <= beta E Z²,
alpha <= (2+N/T) beta.
```
The constant does not depend on M or on the number of residues at one prime. In counting upper bounds we ignore activation on the surviving charts, which only increases counts.

Now fix a finite prefix with unactivated union U_J inside the full Haar union U. Its period divides Q for large X, so the charts inside U_J can be counted in full at cost mu(U_J)+O(Q/X). On the complementary charts sum the displayed estimate with the chart weights, costing at most (2+o(1))mu(U\U_J)+O(Q/X). Add the deleted o(1) mass. Let J go to infinity to prove the limsup is at most mu(U); ordinary periodic counting of each activated finite prefix gives the matching liminf. In particular no product of the *assigned* primes ever enters the chart modulus.

## 3. Divergent families outside moving bounded-rank conditions

Choose disjoint prime blocks for j>=2. In block j take j distinct primes in [Y_j,2^jY_j], with log Y_j much larger than j (successive Bertrand intervals suffice), and include their product as one modulus. Take Y_j large enough that the reciprocals of all reserved primes are summable and the block products increase. Include also every simple prime modulus not reserved for a block. Assign each prime modulus to itself and each block product to one of its reserved primes. This is a single injective assignment, and the reciprocal sum of the full moduli diverges. At cutoff X equal to the j-th block product, making its first-power outside rank <=k for any fixed k would require including j−k comparable-log primes in the exceptional set, with log cost (1−o(1))log X. Thus bounded first-power rank after any o(log X)-cost moving core fails on the literal family, while the representative criterion holds. These spikes illustrate nonimplication between hypotheses; they are not intrinsically needed to make this particular example difficult (their reciprocal sum is small).

No implication for arbitrary families without a representative load bound is claimed. The logarithmic factor in the sufficient load condition comes from the prime-harmonic small-cofactor truncation, not from the chart variance.
