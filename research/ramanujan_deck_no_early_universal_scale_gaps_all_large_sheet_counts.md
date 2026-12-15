# No early universal-scale gaps at any sheet count from eight onward

For every deck orientation model with **at least eight sheets**, the universal stock-lattice scales are exactly the positive multiples of the lower-sheet Smith period. Thus the period describes all scales at those sheet counts, not just the large ones. This joins the [exact eight-sheet proof and quadratic cutoff](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_deck_eight_sheet_exact_2520_and_uniform_quadratic_cutoff.md) to the [eventual period theorem](https://github.com/eliottcassidy2000/math/blob/046cd787e68275396200f95908d0fc2bd9f8e867/research/deck-orientation-dimension-uniform-eventual-scaling-law.md). Computing the numerical period at a given higher dimension remains a separate Smith-spectrum problem.

Let d be the number of relative bits, so there are d+1 sheets. Let L(d) be the least common multiple of all affine cube basis exponents in d−1 relative bits. Let Δ(d) be the largest affine determinant in d relative bits. The finite-quotient repair proves that every positive multiple of L(d) at least Δ(d)(Δ(d)−1) is universal, while zero-margin face stocks force divisibility by L(d). It therefore suffices to show L(d)≥Δ(d)(Δ(d)−1) for **all** d≥7.

## A binary cofactor with any specified small cyclic exponent

For an integer N with a leading binary 1 and k more bits, form an acyclic graph counting its binary expansion by even-length paths. Begin with terminal v_0 (its empty path counts one) and an auxiliary vertex w with one edge to v_0. For each remaining bit b_i, add a new vertex v_i and two new intermediates, with two internally disjoint two-edge routes from v_i to v_(i−1). If b_i=1 add v_i→w. Every path to v_0 has even length, and its count satisfies N_i=2N_(i−1)+b_i. With adjacency matrix A ordered oppositely to the direction of time, I+A is an integral unit triangular binary matrix (only acyclicity matters). Its inverse is the finite alternating sum of powers of A. The entry from v_k to v_0 is N, since all relevant powers have even exponent.

The complementary square cofactor is therefore a binary matrix of order 3k+1 and determinant of absolute value N. More is true: its Smith exponent is **N**, not just a divisor. Deleting one row and one column of the original unimodular matrix drops its rank by at most two over any F_p, so the cofactor has nullity at most one over each prime field. Thus at most one Smith factor is divisible by each prime; divisibility of successive factors forces every factor except the last to be one. Padding by identity blocks preserves the exponent. This is a direct binary carry construction of cyclic quotient orders, complementary to the [Fibonacci forced-face construction](https://github.com/eliottcassidy2000/math/blob/06fe4482a3b66af2286dcfbce9a5352d72c50f84/research/deck-orientation-arbitrary-exact-scaling-denominator.md#exactly-which-scalings-work-eventually).

A binary matrix of order d−1 is equivalent for this purpose to the affine matrix on its columns together with the zero vertex (subtracting the zero-vertex column gives a unit block). Hence with k=floor((d−2)/3) and M=2^(k+1)−1, the period L(d) is divisible by lcm(1,…,M). No primality or determinant-density estimate is needed.

## Compare to the repair cutoff

Bordering the binary matrix to a ±1 matrix and applying Hadamard gives Δ(d)²≤(d+1)^(d+1)/4^d. Every binomial coefficient binom(M,j) divides lcm(1,…,M): for each prime p, its p-adic valuation is a sum of at most floor(log_p M) terms of size zero or one by the factorial formula. Some binomial coefficient is at least 2^M/(M+1), so
```
log₂ L(d) ≥ 2^(k+1)−k−2.
```
For k=5, the largest relevant d is 19 and the Hadamard logarithm is less than 49, while the period bound is 57. For k≥6 we have d≤3k+4 and 3k+5≤2^(k−1), giving the Hadamard log bound 3k²−4k−13. The period bound exceeds this already at k=6 and the inequality carries forward by doubling (2(3k²−3k−11)≥3(k+1)²−3(k+1)−11 for k≥6). This covers d≥17.

For the remaining finite bridge:
* At d=14,15,16 the same cofactor construction gives divisibility by lcm(1,…,31)=72,201,776,446,800, above the largest Hadamard square bound (at d=16, less than 2^38).
* For d=9,…,13 use the order-eight prime determinants 17,19,23,29,31,37 in [Živković, Table A.3](https://arxiv.org/pdf/math/0511636#page=36). Their product is 247,110,827; padding preserves their prime exponents. It exceeds the largest Hadamard square bound in this range (14^14/4^13 < 167,000,000).
* At d=8, the order-seven exponent 11 in [Table A.3](https://arxiv.org/pdf/math/0511636#page=35) combines with the earlier 2,520 divisibility to give at least 27,720, above 9^9/4^8. At d=7, 2,520 exceeds the square bound 1,024.

Thus at every d≥7 the first positive period multiple already pays for the finite-quotient correction, and all higher multiples do as well. This is the abstract stock-lattice orientation model, not a construction of geometric sheets on the sextic. The [marked Ferrers chart](https://github.com/eliottcassidy2000/abstract-structures/blob/9e8e7697b747c009cc1dfc57f89b088a2bc3daa1/abstract-concepts/zeckendorf-ferrers-norm-one-signed-section-probes.md) suggests the useful separation: a carry produces an exact denominator in a forced face; a sufficiently large inward box move clears upper-chart residues without altering the physical capacity constraints.
