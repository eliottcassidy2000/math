# The degree is the gluing defect for every companion size

The [cubic parity lift](https://github.com/eliottcassidy2000/math/blob/b6013e2525acfbea48636f01452d4f098303c6b2/research/gauss-cubic-parity-voronoi-petersen-square-sum.md) has an exact n-dimensional extension. Fix n≥2. Compare the sum-zero hyperplane H and diagonal line D in (Z/N)^n. For the companion with last column (a_0,…,a_(n−1)) and 1s on the subdiagonal, simultaneous preservation is equivalent to
```
(a_0,a_1,…,a_(n−1))=(1+λ,λ,…,λ),   nλ=0 mod N.
```
Indeed the coordinate sum condition is Σa_i=1, and on a diagonal vector the entries are a_0,1+a_1,…,1+a_(n−1). The chart comparison matrix, from (a_0−1,a_1,…,a_(n−1)) to (Σa_i−1,a_0−a_1−1,…), has Smith factors (1^(n−1),n): the last n−1 outputs solve for all a_i in terms of a_0, while their sum with the first gives n(a_0−1).

At p^h this gives p^min(v_p(n),h) possible common charts. At every modulus prime to n there is just the cyclic permutation. If k=v_p(n)>0, every branch at depth h that extends h+k depths must already be the canonical branch modulo p^h; this delay k is sharp, by taking λ=p^(h−1) at depth h+k−1. Thus even n first fails at 2, while n=3 has its failure at 3; neither is a generic lack of precision.

## Exact period for every near-canonical alias

Suppose λ≠0 mod p^h with v=v_p(λ)≥1 and nλ=0 mod p^h. Then the degree-n companion has exact order
```
n·p^(h−v).
```
This includes every common lift once h>v_p(n). Write T for the n-cycle coordinate permutation, d for the all-ones column, and C=T+λ d e_n^t. Expanding to first order gives C^n=I+λ J mod λ², where J is the all-ones matrix. Therefore C^n=I+p^v A with A mod p a nonzero scalar times J. For p odd, or v≥2, the usual binomial expansion raises the first nonzero p-adic digit exactly one level under raising to p. In the remaining p=2,v=1 case, n is even and J²=nJ is zero mod 2. The first squaring has C^(2n)=I+4(A+A²), with A+A² still nonzero mod 2. Subsequent squarings are in the v≥2 case. This proves the order of C^n equals p^(h−v) (if the first new level reaches h, the iteration is already the identity there). Since C mod p is the permutation of exact order n, the order of C is divisible by n and the formula follows.

For n=3 and p^h=27 the nontrivial common charts have v=2 and period 9, in agreement with the cubic calculation. For n=4 and p^h=16 there are four common charts: λ=0,4,8,12, with respective orders 4,16,8,16. Retaining only the common tests loses all four alternatives at precisely two additional binary levels. These are companion-matrix comparisons, not statements about prime counts or an equivalence of arithmetic and tournament graphs.
