# Small CRT moduli carry negligible mass in the two-mark twin test

The [fixed digit-histogram theorem](https://github.com/eliottcassidy2000/math/blob/fbf4449433855ead2fcb53d17de1c1c1c9e1bd66/research/hardy-littlewood-fixed-digit-histograms-marked-crt.md) evaluates *integer* carriers for two marked radix congruences on a subpower modulus range. The [off-diagonal twin reduction](https://github.com/eliottcassidy2000/math/blob/9815c96a91daa71ac4554855c4a6ea7b62739114/research/hardy-littlewood-two-mark-off-diagonal-carry-test.md) needs the corresponding sum on *actual twin starts*. Here is a quantitative separation: **even perfect prime estimates throughout any subpower modulus range would control a negligible part of this particular positive carry test.**

Let L=log X and let S_H be the sum of log ℓ log r over actual twin starts n≤X and all ℓ≠r prime, ℓ,r≥5, i,j≥1 satisfying
```
ℓ^i | n+1,   r^j | n+3,   ℓ^i r^j ≤ H .
```
For any fixed 0<θ<1 and 2≤H≤X^θ, uniformly in H,
```
S_H ≪_θ (X/L²) (1+log H)² .
```
In particular S_H/L²=o(X/L²) for H=X^o(1). At the histogram range H=exp(c√L), the bound is **O(X/L³)** after normalization, versus the required twin main-term scale X/L². For X^ε with 0<ε≤1/2 there is a common constant, giving a bound O(ε² X/L²) after normalization when εL≥1. The same inequalities hold on restricting either mark to middle prime radices.

## Proof

For each q=ℓ^i r^j, CRT gives one residue class a mod q. In it the two tested integers are the linear forms qt+a and qt+a+2. At ℓ, their values are −1 and 1 modulo ℓ; at r they are −3 and −1 modulo r. Thus neither form vanishes at either prime dividing q. At all other primes the number of forbidden residues is the usual twin value (one at 2, two otherwise). The standard two-form upper-bound sieve, in an interval of length ≍X/q and with local factor bounded uniformly by ∏_(p∈{ℓ,r})(1−2/p)^−1, counts ≪_θ X/(q L²) starts. Equivalently one can use only the sieving primes below a small fixed power of X/q; primes dividing q that lie above that limit contribute no loss to the upper bound. Twin starts with either form itself among the sieving primes add at most O((X/q)^{1/10}/q+1) per progression, absorbed by X/(q L²) uniformly here for large X. Neither the digit conditioning nor an assumption of independent prime values is used.

The remaining normalized arithmetic weight is at most
```
Σ_(ℓ^i r^j≤H) (log ℓ log r)/(ℓ^i r^j)
 ≤ (Σ_(p^k≤H) log(p)/p^k)² ≪ (1+log H)² .
```
Dropping the distinctness restriction only at this final positive majorization is harmless.

## Consequence for where the hard arithmetic lives

The full one-start two-mark test uses weight C_1(n)C_3(n), with all powers from each middle radix kept. For Y=exp(√L), its sum divided by L² differs from A(X) by O(X/L^(5/2)). Therefore for *every* H=X^o(1) the same approximation, with the additional error just bounded, holds **after deleting every product ≤H**. If the twin asymptotic is true, its normalized mass must come overwhelmingly from moduli *outside* the subpower range. This is not an obstruction to methods that couple a smooth digit model to much larger moduli, and it does not exclude other sign-changing carry tests. It identifies why extending the finite histogram model alone does not yet give the triangle bound through this positive pooling route.
