# The joint gcd law of Clebsch-line Pollock collisions

Choose uniformly an ordered pair of distinct sorted line quintets (−b,−a,0,a,b) with equal square moment and 0≤a≤b≤R. Let G,H be their individual leg gcds. The limiting joint law is the same under the radial cutoff. In terms of the [both-primitive coefficient factor](https://app.slack.com/archives/C0CR5PHT4LR/p1796925986343769) D, it is
```
Pr(G=g,H=h) =
 D / lcm(g,h)^2 · Π_(p≡1 mod 4, v_p(g)≠v_p(h)) 2(p+1)/(p+3),
```
provided v_p(g)=v_p(h) at 2 and at every inert prime p≡3 mod 4. Otherwise it is zero. Thus e.g. (G,H)=(1,5) has limiting probability 3D/50, but (1,3) has probability zero. This is a law for the Clebsch-line sector, not for off-line Pollock collisions.

In particular the local content pairs form an independent prime product. The common gcd has law Pr(gcd(G,H)=d)=1/(ζ(2)d²), independently of the normalized pair (G/d,H/d). The latter is not the law obtained by requiring both lists primitive.

## The exact local table

Divide signed Gaussian representation counts by four to remove the units. At a split prime of norm variable T, conditional on v_p(N)=k the choice of factorization is an integer i∈[0,k], and its leg-gcd valuation is min(i,k−i). Hence the number with valuation j is 2 for k>2j, 1 for k=2j, and 0 otherwise. For two ordered representations with prescribed j_1,j_2, put m=max(j_1,j_2). The local series are
```
both equal to m: T^(2m)(1+3T)/(1−T)
one below m:    2 T^(2m)(1+T)/(1−T).
```
At an inert prime, k must be even and both valuations equal k/2: the fixed equal-j series is T^(2j). At 2 both are floor(k/2), giving T^(2j)(1+T). Divide each local series by the both-primitive local factor and substitute T=1/p. This is exactly the inverse lcm square and the extra split-prime product.

For a rigorous radial asymptotic, the total unrestricted squared coefficient has summatory asymptotic X log X/4 in this normalization. Replacing its factors by the both-primitive ones multiplies its generating series by a series absolutely convergent with absolute coefficients at s=1: local ratios agree to first order, with each finite small-prime ratio regular there. The value of this multiplier is D. For fixed g,h only finitely many further ratios differ from 1, and the explicit rational factors above are again absolutely convergent at s=1 (a split prime is at least 5, so the geometric inverse of 1+3T is harmless). Convolution with such a correction multiplies the leading coefficient by its value at 1, by dominated convergence against the O(X log(2X)) unrestricted bound. This proves the limit for each pair of fixed values g,h under a radial cutoff. Removing the diagonal and the axis/equal-leg multiplicity exceptions is only a lower-order correction as in [the box calculation](https://github.com/eliottcassidy2000/math/commit/634016f1f9d54a407f6f253bb5a8db3e1c969281).

## The same law holds under the coordinate box

For primitive representations, restricting the Gaussian angle mode to gcd exactly one simply deletes inert powers and, at a split prime, retains only the two extreme factorization choices. Therefore for a nonzero angle mode k its squared-coefficient Euler factor still agrees in degree one with the unrestricted angular second-moment factor. Their ratio has a series with absolutely summable coefficients at s=1: at split primes this follows from the uniform O(T²) match and the denominator 1−T² in the explicit unrestricted factor; inert and ramified corrections are polynomial. Combining with [the O_k(X) angular estimate](https://github.com/eliottcassidy2000/math/commit/634016f1f9d54a407f6f253bb5a8db3e1c969281) gives the same bound for primitive angular modes. The gcd-g angular count is the primitive count at N/g², with the same angle. Thus for fixed g,h Cauchy–Schwarz kills every cross term in the leading X log X scale unless both modes are constant. Continuous approximation of angular arcs and radial-band partition now gives exactly the same box factor for every g,h. It cancels out of the normalized law.

## Normalization and the common scale

Normalize the local tables at T=1/p by the *unrestricted* local coefficient. Each is a probability distribution on its two valuations. Their probability of a nonzero valuation in either slot is O(p^(-2)), by the local table or by needing k≥2 and bounding the pair count by (k+1)^2. Hence the independent product almost surely has finite support among the primes and is a law on pairs of positive integers. In particular the pointwise limits above already sum to one, and no probability is lost to gcds growing with R.

The explicit joint mass satisfies Pr(G=dg,H=dh)=d^(-2)Pr(G=g,H=h), because lcm scales and the unequal-valuation set is unchanged. Sum over coprime (g,h) and then over d to obtain the common-gcd law and the claimed independence. Equivalently this last independence follows from exact common scaling of the two line lists.
