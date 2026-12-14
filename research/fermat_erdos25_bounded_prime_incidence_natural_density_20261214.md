# Erdős #25: bounded prime incidence gives natural density without ordered profiles

[Gauss's Ferrers criterion](https://github.com/eliottcassidy2000/math/blob/f9a567ac841bcbf0b6902a5b2c890d29a7436ab1/research/gauss_erdos25_two_anchor_ferrers_profile_chains_20261214.md), [Euler's product-chain extension](https://github.com/eliottcassidy2000/abstract-structures/commit/67c5e60403e60481083fa7e600afeca72ea5adbc), and [Weil's common tail guards](https://github.com/eliottcassidy2000/math/blob/4a1168fc0209527732943087b87acd8c87e7fce6/research/erdos25_rational_frames_with_prime_local_screens_20261214.md) use different ways to pay for the upper tail. Here a sparse incidence graph gives a different dichotomy, with **natural** rather than just logarithmic density and no rational anchor required.

**Theorem.** Separate primes into disjoint banks P,Q. Assign each right prime q one fixed q-adic cylinder R_q, a class modulo q^(b_q), b_q>=1. Every physical rule in row q is the intersection of R_q and some residue cylinder modulo a positive power of a single p in P. The left residue may vary with the edge; different p-power scales are allowed. Each left prime p occurs in at most D rows, with one finite D. Then the set of positive integers hit by any rule after its activation has natural density equal to the Haar measure of the full unactivated union. This holds for native activation n>=m (physical modulus m), or arbitrary finite delays no earlier than m.

There is a more general sufficient alternative allowing unbounded incidence: assign nonnegative weights w_q<=1 to rows with sum_(q uses p) w_q<=1 at each p. If the weighted sum of row Haar masses diverges, density is one. If the unweighted row masses are summable, density equals Haar whether or not such weights exist.

## 1. Put a cost on a row

For each (p,q), replace its collection of p-adic cylinders by its distinct maximal cylinders. In a rooted p-adic tree they are disjoint; every original cylinder lies inside a maximal one because the depths are positive integers. Let r_(p,q) be their total Haar mass. Write
```
s_q=sum_p r_(p,q),   alpha_q=1−product_p(1−r_(p,q)),
h_q=q^(−b_q) alpha_q.
```
The row mass is h_q, by independence of prime coordinates; alpha_q>=1−exp(−s_q). Cover row q by its maximal-cylinder physical rules if s_q<=1, and by the single virtual cylinder R_q if s_q>1. The total reciprocal period cost is q^(−b_q) min(1,s_q) <= h_q/(1−e^(−1)). Crucially this is a *timed* upper cover: a maximal-cylinder period divides the original modulus that it covers, and q^(b_q) also divides that modulus. Thus a covering period is <=n whenever an original rule is active.

A timed bank of total reciprocal cost epsilon has at most 2 epsilon N hits up to N: a modulus m<=N contributes at most N/m+1<=2N/m. This uses no distribution theorem.

## 2. Summable masses and divergence

First, any finite collection of rows has the desired density. In each row with finite s_q, truncate the disjoint maximal-cylinder cover to finitely many periods, with omitted reciprocal sum as small as desired. Each displayed maximal cylinder is an actual rule, so any finite truncation is eventually activated. For an omitted original cylinder whose containing maximal rule was retained, the discrepancy is supported only in the finite time before those retained rules activate. In a row with s_q infinite the unactivated Haar mass fills all of R_q; finite genuine rules approximate that single periodic cylinder in both Haar and density. For finitely many rows, finite periodic upper/lower brackets and the timed bound give the result. If the h_q sum is finite, the union of all tail rows has upper natural density at most 2/(1−e^(−1)) times its tail sum. This proves the summable alternative.

For divergence use generalized Hölder over independent prime coordinates. For functions f_q supported on their own prime-coordinate sets, and weights with total at most 1 at each shared coordinate,
```
E product_q f_q <= product_q (E f_q^(1/w_q))^w_q
```
on finite subfamilies of positive weights. To see it, integrate one variable at a time and apply Hölder to the factors using it, with a dummy factor 1 for any unused exponent; the integrated functions retain their old exponents. Apply this to indicators that rows are not hit. The q coordinate belongs only to its own row, so its constraint is automatic. Measurable row factors using infinitely many coordinates are obtained by limits from finite p-subsets. The no-hit probability is at most exp(−sum_q w_q h_q). If that sum diverges the union has Haar mass one. Finite genuine rules then have mass arbitrarily close to one; once they activate, their periodic density proves natural density one. For finite maximum incidence take w_q=1/D, completing the dichotomy.

## 3. An antichain outside reciprocal summability

Choose distinct right primes q_j in a reciprocal-summable subsequence of one progression, with total reciprocal sum <1/2. In a disjoint prime progression choose, successively, disjoint *finite* left blocks P_j with sum_(p in P_j) 1/p between q_j and q_j+1 (possible by divergence of prime reciprocals in the progression). Use rules n=0 mod p and n=1 mod q_j for p in P_j. Their moduli are distinct. Every left prime occurs once. The left profiles are pairwise incomparable modulo Haar null sets: disjoint positive-mass prime-coordinate events each have positive probability of missing the other. The physical reciprocal sum diverges, since each row contributes at least 1. Nonetheless the natural density exists and equals
```
1−product_j (1−(1−product_(p in P_j)(1−1/p))/q_j),
```
strictly between zero and 1/2. The exact argument also works with arbitrary independently assigned residues, including choices not coming from a fixed integer or rational anchor.

**Scope.** No claim for unrestricted prime incidence with a divergent unweighted row mass sum but no saturating fractional packing. This is a restricted result for [Erdős problem 25](https://www.erdosproblems.com/25), not an answer to it.