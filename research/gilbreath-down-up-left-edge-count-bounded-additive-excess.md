# The sharp down/up count is pinned to bounded additive error

2026-12-16. Suppose every quadruple of a K-label increasing integer catalogue starts down on the left, with no constraint on its second comparison. Let F(K) be the maximum number of down/up quadruples. The [sharp leading density 8/K](https://github.com/eliottcassidy2000/math/blob/e7e16be4d9ce90bdeb46fa122cb676f392636fbc/research/ramanujan-gilbreath-left-edge-six-label-cutoff-and-sharp-density.md) can be made an additive-constant count:
```
 B(K) = binom(K−1,3) + binom(K−3,3),
 B(K)+4 ≤ F(K) ≤ B(K)+28      (K≥10).
```
In particular the leading two density terms are 8/K−24/K², with error O(K^−4). This is a deterministic count of candidate subsets, not a distribution for which subsets a prime sieve selects.

Reflect and negate the first n=K−1 labels, translating the first reflected label to x_0=0. Since every triple of those original labels can be extended by the final label, the reflected sequence has strictly increasing gaps on every triple. Equivalently x_(j+1)≥2x_j+1 for j≥1. An interior down/up corresponds to a negative order-three signed difference here. By the [adjacency law](https://github.com/eliottcassidy2000/math/blob/206207ca4637f494dd0b0f5a1d4d669093b851fd/research/ramanujan-gilbreath-hereditary-reversal-sparse-sharp-density.md), it must have indices (a,b,k,k+1). Its difference is x_(k+1)−3x_k+3x_b−x_a.

Call b≤k−2 a baseline candidate. There are binom(n−2,3) such candidates over all pivots k. A gain is a negative difference with b=k−1; a loss is a nonnegative difference at a baseline candidate. The key is an **injection from gains at pivots k≥9 into losses**, even allowing losses two steps further back.

A gain at (a,k−1,k,k+1) implies
```
                     x_k > 3x_(k−1)−x_a+1
```
by x_(k+1)≥2x_k+1. Hence any baseline test at pivot k−1 with earlier indices a',b' and 3x_b'−x_a'≥x_a is a loss. Charge as follows.
* For a≤k−4 choose (a',b')=(0,a+1).
* For a=k−3 choose (1,k−3).
* For a=k−2, if 3x_(k−3)−x_2≥x_(k−2), choose (2,k−3).
* In the remaining case, x_(k−2)>3x_(k−3)−x_2. Charge to pivot k−3 with earlier indices (3,4). Its difference is greater than −x_2+3x_4−x_3>0. This is a baseline candidate because k≥9.

These are distinct valid targets: the near charges use distinct pairs with first index at most two, whereas the far charge has first index three and uniquely determines its source pivot. Thus only gains at k=2,…,8 can escape, at most 1+2+…+7=28. Quadruples using the final original label contribute at most binom(K−1,3), proving the upper bound.

For the lower bound choose reflected prefix
```
                0,1,3,11,23,73,147,370,741
```
and continue by x_(j+1)=2x_j+1 as needed. The prefix has gains of 2,4,1 at pivots 3,5,7 and three losses at pivot 4, for net +4. The continuation creates no new baseline losses: at a new pivot k, x_(k+1)=2x_k+1 and x_k≥4x_(k−2)+3, so every baseline test is negative. Reflect and negate back, then append a sufficiently large terminal fifth-role label (the first comparison never uses it), making all terminal-label quadruples down/up as in the original density proof.

The bound concerns finite shift catalogues. It supplies neither a realization of these gaps by consecutive primes nor a left-edge estimate at 2.
