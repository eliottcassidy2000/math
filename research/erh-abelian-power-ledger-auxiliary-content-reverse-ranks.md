# Auxiliary Smith content of every abelian p-power ledger

In the [first-unit compression](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d27a26fe5c78dd615b144d852555055e3df62357/research/erh-power-count-smith-first-unit-compression-all-heights.md), an auxiliary prime ℓ reduces the power-count problem to the position of the first unit in the normalized reversed-tail polynomial. For an arbitrary finite abelian p-group both the content at ℓ≠p and that position have a direct formula from the ranks of its layers.

Write G as a product of cyclic p-power groups of maximum height a. Let r_h be the number of cyclic factors of height ≥h, and put
```
D_j = r_a + r_(a−1) + ... + r_(a−j),  j=0,…,a−1,
g = gcd(r_1,…,r_a).
```
Then the non-p part of the **integer content** of the reversed-tail coefficients is exactly p^g−1. For ℓ≠p write c=v_ℓ(p^g−1) and d=ord_(ℓ^(c+1))(p). The compression size k is the first j with d∤D_j; equivalently
```
k = (number of initial reverse layer ranks r_a,r_(a−1),… divisible by d).
```
The equivalence holds because the first failure for the partial sums is exactly the first failure for their increments. In particular all a tail Smith valuations equal c iff d∤r_a. If d divides r_a but not r_(a−1), precisely one factor differs: a−1 valuations equal c and one is c+a(v_ℓ(p^r_a−1)−c). These statements include ℓ=2 for an odd p, with no special lifting lemma needed.

## Proof

With N=|G|, the coefficient at position j counts elements of order at least p^(a−j). The number of elements of order dividing p^(a−j−1) is N/p^D_j: in a cyclic factor of height h the quotient contributes p^max(h−a+j+1,0), and the exponents sum to the indicated cumulative rank. Thus the coefficient is
```
(N / p^D_j) (p^D_j − 1).
```
At ℓ≠p the first factor is a unit. Repeatedly using gcd(p^u−1,p^v−1)=p^gcd(u,v)−1 gives the common prime-to-p content, since gcd of the cumulative D_j is g. A normalized coefficient is a unit exactly when ℓ^(c+1) does not divide p^D_j−1, equivalently d∤D_j. The first-unit theorem then gives the claimed factorization in the k=0 and k=1 cases; v_ℓ(N)=0 adds only a unit for the total column.

For example, at p=2, ℓ=3, if the top layers consist of s consecutive even ranks followed by an odd rank, then g is odd, c=0, d=2, and the entire 3-primary calculation compresses to size s, independent of a. If all ranks are the same, every auxiliary prime is already settled without a compression matrix: all tail factors have the same prime-to-p part p^r_a−1. This is an integer count-ledger calculation, not an analytic zero assertion.