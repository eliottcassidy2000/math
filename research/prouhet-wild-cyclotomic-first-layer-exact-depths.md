# Wild cyclotomic depth for divided step products

In the [wild cyclotomic Smith calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/96c8c676abac5a671f71c2f5f6b2f4c4d93068ee/abstract-concepts/prouhet-wild-cyclotomic-smith-and-root-tube.md), an exact Smith staircase is determined by the valuation h of the test polynomial at a marked primitive root. For the divided jump of any step product, that *input* now has a closed formula. Moreover it tells when all marked wild factors can be forgotten after only one scalar specialization.

Let ζ have order mp^s, where p∤m and s≥1; write ζ=αξ with α of order m and ξ of order p^s. Put A=W(F_(p^d))[ξ], n=φ(p^s), and normalize v(ξ−1)=1, v(p)=n. For a step list a_1,…,a_k put Q(T)=∏ [a_i]_T, with [a]_T=(1−T^a)/(1−T). If a step is divisible by mp^s then Q(ζ)=0. Otherwise
```
v(Q(ζ)) = Σ_(i : m|a_i) p^v_p(a_i) − k·1_(m=1).
```
All terms of the sum have v_p(a_i)<s by the excluded zero case. Hence **every tame Frobenius orbit has the same h**, and the local Smith staircase on each one is explicit by writing h=an+r. No named orbit-depth metadata is required for these symmetric step products, unlike for general test polynomials.

## Proof

If m does not divide a, then 1−ζ^a reduces to 1−α^a≠0 and contributes no valuation. Otherwise ζ^a is a primitive p^(s−v_p(a))-root, so its distance to one has valuation n/φ(p^(s−v_p(a)))=p^v_p(a). The denominator 1−ζ is a unit unless m=1, when its valuation is one. Multiply the factors. The resulting h is independent of α or choice of primitive ξ because the two conditions depend only on orders.

## A first-layer test and example

For pure wild order m=1 the formula reads
```
h = Σ_i (p^v_p(a_i)−1).
```
Thus **no** p-divisible step is equivalent to a unit test on the entire wild block, for every s. This is also detected by the single scalar Q(1)=∏a_i mod p. When s=1, any p-divisible step kills the factor outright. At s≥2 the same first-layer flag splits further: the number of affected Smith layers depends on the step valuations, not just on whether Q(1) vanishes mod p.

For p=3, s=2 and primitive ninth roots, use a=(1,3,3,3,3). Here n=6 and h=8, so the six Smith losses are (1,1,1,1,2,2), derived from a step product rather than a general test polynomial. By contrast a=(1,3) has h=2, with losses (0,0,0,0,1,1). Both have a nonunit scalar at T=1, but the lift data differ.

For two families with pairwise coprime steps across families, if a prime-power order creates a nonunit in one pure wild block, the other remains a unit there. For mixed order m>1 a nonunit in each would force m to divide some step in each family, which is impossible. This is the explicit local companion to the [integral polynomial Bézout recovery](https://github.com/eliottcassidy2000/math/blob/591ebeee8c7af331e4737723b0300a436ab4293d/research/prouhet-universal-erasure-bezout-before-radix-specialization.md). It computes local losses but is not a global comparison object or an estimate on primes.
