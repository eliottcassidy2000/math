# Binary Grassmann circuits have exactly m−2 precision reversals

In the [two-plane image-circuit model](https://github.com/eliottcassidy2000/math/blob/2f84386da7963096cae69c80d92e987a271fe4c5/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md), put q=2 and m≥3. Write L_a for the log₂ norm-image size, smaller chart minus larger chart, modulo 2^a. Then
```
L_1=0,
sign(L_a)=(-1)^(m+a) for 2≤a≤m,
L_a=(2m−3)(2^(m−1)−1)−1 for a≥m.
```
Hence the strict comparison reverses exactly m−2 times, unbounded with the bank. This differs from the [triangular Artin examples](https://github.com/eliottcassidy2000/math/blob/648a3469efe011d08e6ff49a1fc0f8d457a892c2/research/triangular_artin_full_norm_smith_three_precision_reversals_20261214.md).

## Signed Smith polynomial

Let G=2^(m−1)−1. The orbit-count difference polynomial O(t), where t^i stands for Smith entry 2^i, is
```
O(t)=2^(m−1)(−1)^(m−1)
     [(2t−1)(1−t)^m+(1−2^(1−m)t)(1−2t)^m]
     +G(2t²−t).
```
To obtain it, substitute q=2 in the cited circuit orbit polynomial and provisionally take the independent rank h for full support h=m. For h=1,…,m the orbit-count contributions then are
```
2^(m−1)(−1)^(h−1) binom(m,h)
[(2−2^(1−h))t^(m−h+1)+(2^(m−h)−1)t^(m−h)].
```
The line-count difference after canceling rank-two projections is 1−2A₁(E_h)=(−1)^(h−1). Reindex by i=m−h and binomial-sum; extension to i=m affects only degree m. The true circuit rank on the original side at h=m is m−1, so the altered split contributes G(2t²−t). The only left-over term can be at degree m (rank zero and the formal h=0). The displayed terms already sum to zero at t=1. Since Burnside and equal single-element fixed counts give equal total orbit counts, O(1)=0 and the leftover coefficient is zero.

## Signs and sharp count

An orbit contributes max(0,a−i), so the generating series for L_a is t O(t)/(1−t)^2. The constant of O is zero. For a=j+1 and 1≤j≤m−2, transform t to −t and extract the positive scale 2^(m−1) and intended sign (−1)^(m−1+j). The main term is the degree-j coefficient of
```
(1+2^(1−m)t)(1+2t)^m/(1+t)^2 − (1+2t)(1+t)^(m−2).
```
For j=1 this is m−2+2^(1−m)>1. For j≥2 expand (1+2t)^m=Σ_i binom(m,i)t^i(1+t)^(m−i). The i=0 term cancels the first part of the subtrahend. Every i≤j has nonnegative coefficients after division by (1+t)^2. Keep the i=j term alone for a lower bound binom(m,j)−2binom(m−2,j−1) ≥ m(m−2)/4 > j−2. The separate G(2t²−t)/(1−t)^2 term has absolute coefficient G|j−2|, strictly smaller than the scaled main bound. This proves the signs through a=m−1. Finally O(1)=0 and O'(1)=1−(2m−3)G, so L_a=−O'(1)>0 for every a≥m. The sign at a=m−1 was negative, proving the final reversal and no later reversals.

At m=3 the sequence begins 0,−8,+8. The ordering of the two norm images is not monotone in the precision, even though each image grows separately. This is an exact finite return-bank result, not an absolute shtuka.
