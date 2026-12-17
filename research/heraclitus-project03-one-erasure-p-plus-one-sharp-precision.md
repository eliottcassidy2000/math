# Project 03: one erased sample costs one extra time but no extra p-adic digit at order p+1

The [previous exact Smith schedule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/be04b246e89bcce6c1f2e285798db97936e33953/sources/heraclitus-project03-powered-root-exact-smith-precision.md) gives the local precision cost of powering simple roots. This pass audits a different step: what the first-sample vanishing test means if one sample is missing. It connects the source to the team's [fixed projective erasure banks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b528e0fa43fae61831d50b75c32bb88262c113cd/sources/project03-mod12-projective-adaptive-no-reread-erasure-budgets.md), but uses numerical sequence samples, not Boolean gates.

**Source edge.** The [reading edition ec7d4a30](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Edition/P/Roth/E/ExponentialPolynomialInitialVanishing.lean#L148-L172) proves `exp_poly_initial_vanishing` by weighted shift difference. The original [M97048, 9–13](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M97048.lean#L9-L13) calls `w634522` with the full initial window delivered by the sum of degree-plus-one; [M15990, 49–74](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M15990.lean#L49-L74) can therefore use it inside matching two overlapping class forms. Neither call promises replacement of a missing time or retention of p-adic precision. The following is a proved extension only for a simple-root local model.

## Exact price of replacing one time

Take s distinct integral nodes x_i in Q_p, and put y_n=sum_i a_i x_i^n with a_i in Z_p. Let V be the s×s first-window Vandermonde (rows n=0,...,s−1), D=max over all entries of −v_p(V^{-1}), and E_m=max over entries of column m of −v_p(V^{-1}). We use v_p(0)=+infinity. The recurrence y_s=sum_m c_m y_m has c_m, up to sign, the elementary symmetric polynomial e_(s−m)(x_1,...,x_s).

If the time m<s is erased from 0,...,s, all coefficients mod p^t (t>=1) can be recovered at exact common sample precision
```
t + max(D, v_p(c_m)+E_m),
```
provided c_m is nonzero. If c_m=0 the surviving samples are singular. If time s alone is erased, the cost is t+D.

Proof: place the new read y_s in position m. The sampling matrix changes to AV, with A equal to I except in that row. The inverse has new column m equal to V^{-1}e_m / c_m. Every other column differs from the original by −c_j times this new column. Thus its largest denominator depth is at most the stated maximum and at least v_p(c_m)+E_m; it is also at least D because V^{-1}=(AV)^{-1}A and A is integral. A matrix with largest inverse depth H has precisely H as its uniform digit loss: the Smith diagonal gives sufficiency and a coefficient direction of valuation t−1 indistinguishable one digit below the bound.

## The p+1 rule

Suppose s=p+1 and the distinct nodes are all congruent to a common nonzero a mod p. For all m, the entries of inverse column m are the coefficients of X^m in the Lagrange polynomials, namely
```
(-1)^(p−m) e_(p−m)(all x except x_i) / product_(k!=i)(x_i−x_k).
```
The top-degree coefficient has numerator 1 in every row, so D is exactly the maximum denominator valuation in this display. For 1<=m<=p−1, the numerator is divisible by p, by reduction to binom(p,m) a^(p−m); hence E_m<=D−1. Meanwhile v_p(c_m)=0 whenever binom(p+1,m) is a unit (in particular m=0,1,p). At m=2,...,p−1 put j=p+1−m. Lifting a to a unit and setting x_i=a+p u_i gives
```
e_j(x) = binom(p+1,j) a^j + p binom(p,j−1) a^(j−1) sum_i u_i   mod p².
```
The second term vanishes mod p², while the first has valuation exactly one. Therefore in every case v_p(c_m)+E_m<=D. This includes p=2, where the nonunit range is empty. Taking the s+1 consecutive times gives recovery after one flagged erasure at the original sharp precision.

This is optimal on both axes, even among nonnegative nonconsecutive times. Fewer than s+1 reads leave rational rank below s after an erasure and hence a nonzero integral kernel vector with some unit coordinate. And every later sample is an integral linear combination of the first s, so no alternative sampling times can beat their optimal precision.

**Exact check.** At p=3, roots 1,4,7,10 give original inverse depth 4. On removing any time from 0,...,4, the largest inverse depth is still 4. When time 2 is erased, the sum of the four Smith depths rises from 7 to 8 but the maximum does not change. In contrast with maximal precision alone, determinant cost can penalize an erasure that does not cost an extra digit. No arbitrary wrong-value correction, repeated roots, or general positivity decision is asserted here.
