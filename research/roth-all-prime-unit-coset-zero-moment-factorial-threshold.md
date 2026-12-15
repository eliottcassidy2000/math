# Exact p-adic cancellation threshold in every fixed unit coset

Fix a prime p, depth r≥1, a unit a∈Zₚ, and k≥1. A tape of N inputs all in a+p^r Zₚ can have its first k power sums zero, with no deeper tape, **if and only if**
```
p^(r k + v_p(k!)) divides N.
```
Thus this local threshold depends on depth and order, but not on the specified unit. The case p=2,r=1 is [Ramanujan's all-order theorem](https://github.com/eliottcassidy2000/math/blob/e56c1725347b1f571b495233d895b88dabeb487f/research/ramanujan_roth_all_order_odd_shallow_zero_moments_factorial_chart_20261215.md); the construction below extends the factorial chart and checks the small odd-prime ranks where the crude budget fails. This is a local integral/p-adic existence theorem, not a real-valued identity of positive even powers or a Newton-slot allowance in the released Roth proof.

## Necessity and the fixed chart

Set x=a+p^r z. The required binomial sums are N B_j(−a/p^r), where B_j(z)=binom(z,j). The numerator after pulling out p^(rj) is a unit: every factor −a−i p^r is a unit. Thus integrality of every required sum is exactly the divisibility asserted, since rj+v_p(j!) increases with j.

For k=1 choose one z entry equal to −Na/p^r and all others zero. For k≥2 let m=ceil(log_p k), b=m−1. Let A_j(0)=0 and A_j'=B_(j−1), and write A_j=Σ g_(j−i)B_i where Σ g_s T^s=T/log(1+T). For any prime the coefficients satisfy
```
v_p(g_s) ≥ −floor(s/(p−1)).
```
Indeed v_p(i+1)≤i/(p−1) for every i≥0. The coefficient of degree s in the reciprocal is a sum of products of those reciprocal logarithm coefficients whose indices sum to s, so the bound follows.

Mark one entry at each of 1,…,k and move by p^m u_i. Divide every change in the A_j sums by p^m. The normalized Jacobian modulo p has entries B_(j−1)(i), determinant one. To see the nonlinear part: the coefficient of u^(ℓ+1) in row j is p^(mℓ)/(ℓ+1) times the coefficient of T^ℓ in B_(j−1)(i+T). In Vandermonde convolution every denominator in the product formula for binom(T,d) is at most k−1 and has valuation≤b. The nonlinear coefficient therefore has valuation≥ℓ−v_p(ℓ+1). For odd p this is positive for all ℓ≥1, so even the first-bit value map is linear. At p=2 the only possible surviving term is quadratic and comes from the unique d=2^b with top valuation; it adds the strictly earlier row B_(j−1−2^b) to the first-bit value map as in the cited dyadic proof. Both maps are invertible over the residue field and ordinary bit lifting solves the normalized change to all precision.

## Pay only for the necessary seed precision

Use the support 0,…,k. In descending order i=k,…,1 choose a positive multiplicity at i to match the required B_i sum modulo
```
p^(m+floor((k−i)/(p−1))).
```
The choice is possible since B_i(i)=1 and smaller inputs do not affect this row. This guarantees that every A_j sum matches mod p^m. Pad with zeros, then lift by moving the marked entries. To verify that the seed fits at the *smallest* allowed N, one can use either upper bound
```
sum_(i=1)^k p^(m+floor((k−i)/(p−1)))
  ≤ min(p^m (p^k−1)/(p−1), k p^(m+floor((k−1)/(p−1)))).
```
Use the first bound if r≥2 (m≤k), or if v_p(k!)≥m. For p=2,r=1 the only nontrivial exception is k=3, handled in the cited theorem. For odd p,r=1 and k≥2p the valuation is at least m: for m=2 use floor(k/p)≥2; for m≥3, k>p^(m−1) implies floor(k/p)≥p^(m−2)≥m. At k=p use v_p(k!)=m=1. For 2≤k<p, the second bound is kp≤p^k. In the remaining range p<k<2p, m=2 and v_p(k!)=1. For p≥5, the second bound is at most kp^4≤p^(k+1). For p=3 the two direct checks are k=4 (bound 4·3³≤3⁵) and k=5 (5·3⁴≤3⁶). This covers all cases.

**Concrete ternary example.** For p=3,r=1,a=1,k=4, the least N is 243. A seed at z=0,1,2,3,4 with multiplicities (212,4,12,7,8) matches the required binomial sums for i=1,2,3,4 modulo (27,27,9,9). Move one of each of z=1,2,3,4 by 9u_i. At the same prime the fourth-order minimal count grows by 3⁴ per additional unit of fixed depth, with no change to the moving chart.

## Sharp finite-precision fallback when the count is too small

If u=v_p(N)<rk+v_p(k!), the greatest common precision at which the first k nonconstant moments can all vanish modulo p^L is **L=u**, not some intermediate gain from optimizing the seed. Indeed G(X)=∏_(i=0)^(k−1)(X−a−i p^r) has integral coefficients and a unit constant term. On the prescribed coset each G(x) is divisible by p^(rk+v_p(k!)). If all power sums through k vanished mod p^(u+1), summing G across the tape would leave N G(0) modulo that precision, which is nonzero. The constant tape x=a attains u. Thus the increase at an admissible count is from the count valuation directly to arbitrarily high common precision. The [independent all-prime construction with fixed deeper tape](https://github.com/eliottcassidy2000/math/blob/ae92035ec90acc4e0915ea6a03885c1d0a221c97/research/ramanujan_roth_all_prime_shallow_moment_counts_fixed_deeper_tape_20261215.md) describes the more general nonzero target.

The [one-mark-per-residue Frobenius moment](https://github.com/eliottcassidy2000/abstract-structures/blob/4a0400ca252de970d305e5c00a20697b986c1c08/abstract-concepts/frobenius-moment-normalization-one-mark-per-residue.md) is a different chart with a different admissible input carrier. The [descending precision atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/c6ac23d6fade19e1135dad09d384794c5abb2daa) and [mixed-precision translation](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) explain why the bounds here charge a triangular bank rather than the highest precision in every row.
