# Every fixed smooth-center bank repairs at most polylogarithmically many excluded shells

For either solid-number law, take the [excluded shell with defect 24a−48](https://github.com/eliottcassidy2000/math/blob/20ee52bf4edf972aaeb2ec9ef4c8684af5ded15d/research/pollock-ceiling-gap-center-jump.md), with old center a≥12. Fix any finite set S of primes, including 137 if desired. Among a≤X, the number of starts admitting a repair in this same 1:3 chart at a center b supported on S is O_S((1+log X)^|S|). The estimate also holds if we count ordered pairs (a,b). Thus almost every start defeats each fixed bank, even inside any fixed progression imposing arbitrary compatible old-shell split depths. This extends [Euler's power-of-two construction for banks omitting 137](https://github.com/eliottcassidy2000/math/blob/5cc94e499fa5069e110103a235a0dc125d8c7291/research/euler-pollock-fixed-smooth-center-bank-obstruction.md); it does not assert a result specifically on powers of two or exclude unrestricted moving centers.

## Proof

The scaled targets are H_T(a)=4a(28a²−18a+35) and H_O(a)=8a(56a²−36a+73). A repaired center necessarily divides the corresponding H(a). By the stated excluded shell and ceiling, it exceeds a; the Q≥0 inequality makes it smaller than 2a. Both H are squarefree as polynomials over Q: their quadratic factors have nonzero discriminant and nonzero constant term.

For any squarefree polynomial H over Q with integer coefficients, choose integer polynomials A,B and a nonzero integer R satisfying AH+BH'=R by clearing denominators in the polynomial Bézout identity. Fix p and let d=v_p(R). If k>2d+1, then every root modulo p^k has derivative valuation at most d. In a fixed residue modulo p^(d+1), any two roots r,t therefore have v_p(H(r)−H(t))=v_p(r−t)+v_p(H'(r)), unless r=t, by the integer Taylor remainder of order two. Thus all roots of that residue agree modulo p^(k−d), giving at most p^d lifts. The total root count is bounded by p^(2d+1), uniformly in k; for k≤2d+1 the same bound is immediate. CRT now bounds the number of roots modulo *any* S-supported b by a constant depending only on H and S.

There are at most a bounded number of valid a per b: the possible a lie in (b/2,b), shorter than a full residue period b. Finally the number of S-supported b<2X is at most the product over p in S of (1+floor(log(2X)/log p)), by individually bounding its exponents. These two counts prove the estimate.

## Transfer and limit

The atlas's [fixed-coordinate obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/890bdbab47ddf6f518e8f6a0b36a91628312cb29/concepts/pollock-local-vs-global/fixed-coordinate-ellipses.md) removes separate slices by local density. Here the stronger count comes from the short comparable-height interval: fix the proposed divisor first and each local root occurs at most once. The same argument applies to any squarefree height polynomial and an interval of O(b) allowed old coordinates. It is not a count for a changing bank of primes and not a restriction on Pollock representations outside the chart.

## A growing bank: all primes up to a power of log X

The same proof also excludes almost all starts when the bank grows with X. For every fixed C>0, allow all primes up to y=(log X)^C. The number of candidate pairs is at most
```
X^(max(0,1−1/C)+o(1)).
```
Again the statement holds in either chart. It bounds candidate pairs before the norm or positivity test.

For primes not dividing the fixed Bézout integer R, every mod-p root is simple, so each prime-power factor contributes at most three roots. For the finitely many other primes use their previous uniform bounds and absorb them into one fixed constant. Thus each center b contributes O(3^ω(b)) starts, where ω counts distinct prime factors. For any fixed 0<σ<1, the sum over b≤2X with all primes ≤y is bounded by
```
(2X)^σ ∏_(p≤y) (1+3/(p^σ−1)).
```
The logarithm of the product is O_σ(∑_(n≤y)n^−σ)=O_σ(y^(1−σ)). Whenever σ>max(0,1−1/C), that quantity is o(log X). Taking every σ above that threshold proves the exponent. In contrast to the exact fixed-modulus residue periods, this count varies the modulus and sums only over centers predicted by its size.

### A larger bank still gives density zero

For y≥e² take σ=1−1/log y in the same product. Since p^(-σ)≤e/p, the logarithm of the product is O(log log y). One can see the requisite prime reciprocal bound without a prime-distribution theorem: p^(-1)≤e p^(-1−1/log y) for p≤y, and the sum of the latter powers is at most log ζ(1+1/log y)≤log(1+log y), by the Euler product and the integral bound for ζ. The number of candidate pairs is consequently at most
```
O(X exp(−log X/log y + O(log log y))).
```
In particular, with any fixed δ>0 one may allow every prime up to exp(log X/(log log X)^(1+δ)) and still miss a density-one set of starts. This cutoff is larger than every fixed power of log X.
