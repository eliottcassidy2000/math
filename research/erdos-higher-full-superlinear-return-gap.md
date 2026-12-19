# A named higher-full coefficient pair has a superlinear return gap

Fix two sites at distance h≥1. Suppose starts n<m share the same named representation
```
n=A u^r,  n+h=B v^r,   m=A u'^r,  m+h=B v'^r
```
with positive integer coordinates and r≥2. Then the following gap holds without any coprimality assumption:
```
m−n ≥ (r/h)(AB)^(1/r) [n(m+h)]^((r−1)/r),
m > (r/h)^r AB n^(r−1).
```
The earlier [dyadic coefficient-pair spacing](https://github.com/eliottcassidy2000/math/blob/f662cc30ffb42a6cf759c7fa1c5e4f76b8f47370/research/erdos-higher-full-retained-fraction-uniform-count.md) used only n,m in one band. The stronger form tracks *returns to the same pair* over widely separated bands.

Indeed p=u'v>q=uv', since AB(p^r−q^r)=h(m−n). With p and q integers, p^r−q^r≥r q^(r−1). Substituting q^r=n(m+h)/(AB) proves the first bound. Use m−n<m and m+h>m and raise to the r-th power for the second.

There is also a universal one-sided determinant gap: whenever the same two powers recur, AB divides h(m−n), so m−n is a multiple of AB/gcd(AB,h). This linear congruence by itself misses the superlinear scale. More generally the positive cross-determinant d=u'v−uv' gives the same two bounds with r/h replaced by rd/h. Thus an archived first return with large d prices every particular comparison, not merely the existence of a gap.

## Consequences in a fixed cofactor bank

For r≥3 and bounded h, a pair that occurs at n sufficiently large cannot occur again before c_(r,h) AB n^(r−1). In particular any window [X,X^s] with fixed s<r−1 contains at most one occurrence of each pair for X large, uniformly in A and B. Up to X a fixed pair occurs at most O_(r,h)(1+log log(3X)) times: after absorbing a constant depending only on r,h into the starting threshold, log n grows by at least a factor greater than one on each return.

Thus if two fixed sites of a block have bounded exponent-one or subthreshold cofactors and *both* weighted remainder heights at most Y, their starts through X number O(Y²(1+log log(3X))). This uses the [weighted remainder count](https://github.com/eliottcassidy2000/math/blob/f662cc30ffb42a6cf759c7fa1c5e4f76b8f47370/research/erdos-higher-full-retained-fraction-uniform-count.md), and works with different marked supports and cutoffs at the two sites (replace Y² by Y₀Y₁). The short-window largest-coordinate method counts visits within one band; the return estimate closes the same named pair across bands, rather than restarting the small-core budget at every scale. It does not exclude starts whose named coefficient pair keeps changing.
