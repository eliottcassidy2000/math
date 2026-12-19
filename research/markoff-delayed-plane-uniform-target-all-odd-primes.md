# Uniform-target delayed-plane law at every odd prime

Write X_(s,n) for p^n times the solution probability of W²−p^sUV=D modulo p^n, when D is uniform and the input coordinates are independent uniform. For odd p and n≥s≥2 the exact law is
```
Law(X_(s,n)) = [(p²+p−2)/(2p²)] δ_0
             + [(p−1)/(2p)] δ_2
             + p^(−2) Law(p X_(s−2,n−2)).
```
The two-digit restart in the [dyadic law](https://github.com/eliottcassidy2000/math/blob/7c6cc34a8de8dde291e260d0450f10659f11f1b0/research/markoff-dyadic-uniform-target-full-distribution-and-moments.md) is therefore not special to 2, but its entrance atom is. At odd p, a unit square has density 2 because the added plane does not change its class mod p and the two square roots lift regularly. Nonsquare units and targets of valuation one have no lifts. If p² divides D, W must be divisible by p and rescaling gains a factor p in normalized density while consuming two target digits.

Consequently, uniformly in n≥s, the law as s→∞ converges in total variation (error at most p^(−2 floor(s/2))) to
```
Pr(X=0)=(p+2)/(2(p+1)),
Pr(X=2p^j)=[(p−1)/(2p)] p^(−2j),  j≥0.
```
Its mean is one, and its support probability is p/[2(p+1)]. The normalized p-adic square obstruction, not a continuous distribution assumption, gives this inverse-square lattice tail. For real t>0 the finite moments obey M_(s,n)(t)=2^(t−1)(p−1)/p+p^(t−2)M_(s−2,n−2)(t). For 0<t<2 the limit is 2^(t−1)(p−1)/(p(1−p^(t−2))). At t>2 the growth is comparable to p^((t−2)s/2), uniformly in n≥s, by the bounded base densities in the [odd-prime valuation formula](https://github.com/eliottcassidy2000/math/blob/e782cbbad02eff652c73cdd40ee17cbe5539aabe/research/markoff-wild-odd-prime-square-product-density.md) and their mean one.

There is an exact second moment even without n≥s:
```
E X_(s,n)^2 = 1+(1−1/p) min(n,s)
                 + (1−p^(−2 max(n−s,0)))/(p(p+1)).
```
For a primitive additive character of conductor p^k, the product factor is p^(-max(k−s,0)) by orthogonality. The square factor has squared modulus p^(−k): expanding the squared modulus and shifting by the difference of the two square inputs forces that difference to be zero, since 2 is a unit. There are (1−1/p)p^k primitive characters. Parseval gives one constant mode plus the sum of these weighted energies. For example at p=3 each active pure-square conductor contributes 2/3, and the post-activation tail adds at most 1/12. This concerns local model targets, not a global prime or integer-solution distribution.
