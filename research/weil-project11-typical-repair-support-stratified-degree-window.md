# Support stratification extends the typical radial degree window

Let K=F_(2^m), with m tending to infinity through odd integers, and V=K²/F₂² of binary dimension n=2m−2. Draw an admissible radial palette as in the [typical nearest repair theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bff20f2d8231b28331bc84ece30910eac4dcb32e/research/shannon-project11-typical-nearest-repair-degree-window.md). Let K_s=Σ_(j≤s) binom(n,j) and d_s be the dimension of the invariant scalar degree-≤s tests. Write H₂ for binary entropy.

**Result.** For any fixed ρ with 2H₂(ρ/2)<1, with probability tending to one the exact nearest-repair fractions at Boolean correction degree ≤n−s−1 are simultaneously
```
without Frobenius: 2^(−2K_s),
with Frobenius:    2^(−2d_s),
```
for 0≤s≤floor(ρm). Thus the sufficient slope rises from approximately 0.16795 to **0.2200557**. Neither is asserted to be the true threshold. The proof also reaches s=floor(ρ_*m+c log₂m), where 2H₂(ρ_*/2)=1 and
```
h=log₂((2−ρ_*)/ρ_*),
c < −(1/2+1/h)/h  ≈ −0.27573       without Frobenius,
c <  (1/2−2/h)/h  ≈ −0.05410       with Frobenius.
```

## Match the number of tests to their actual support

For a Boolean polynomial f on V of degree ≤s, use a bin a with 2^(−a−1)<Pr(f=1)≤2^(−a). The minimum nonzero support 2^(n−s) implies 0≤a≤s. As in the [free-square proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bff20f2d8231b28331bc84ece30910eac4dcb32e/research/shannon-project11-typical-nearest-repair-degree-window.md), after removing O(m·2^m) unclean squares, the support of f contains Ω(2^(m−a)/m) squares using pairwise disjoint sets of projective line orbits. Each is all-distinct with probability 3/32, independently. Thus the probability that this test misses every free square is at most exp(−Ω(2^(m−a)/m)). The bound is uniform in a here since s stays a fixed amount below m. Conditioning on the palette parity event costs at most a constant.

The old union bound priced every test as if a=s. Instead count how many can have each a. Use the elementary derivative-majority argument of [Kaufman, Lovett and Porat, Lemma 8](https://conference.iiis.tsinghua.edu.cn/ICS2010/content/paper/Paper_33.pdf#page=5), in the following coarse form. Put k=max(0,a−2). For any x, the k-fold binary finite difference along independent uniform directions agrees with f(x) with probability at least 3/4: each of the other 2^k−1 terms is read at a uniform argument, so the union bound is at most (2^k−1)2^(−a). Take O(n) independent such derivatives. A majority is wrong at a fixed x with probability exp(−Ω(n)) with an arbitrarily large constant in the exponent. A union bound over x gives some list whose majority is exactly f everywhere. Each derivative has degree ≤s−k. Consequently the base-2 logarithm of the number of eligible polynomials is at most
```
min(K_s, C m K_(s−k))
```
for an absolute C. For invariant polynomials the first bound tightens to d_s; the derivative terms need not themselves be invariant.

## Sum the failure bounds

Write r=s/(n−s+1) and h_m=−log₂ r, so near ρ_* one has h_m→h>1. Termwise binomial comparison gives K_(s−k)≤r^k K_s. The ratio of the log test count in bin a to its failure exponent is therefore at most a constant times
```
(m K_s / 2^m) · 2^a · min(1, C m r^max(0,a−2))
```
without the clock. Uniformly in a the last two factors are O(m^(1/h_m)): the multiplier grows as 2^a up to the crossover and then falls because 2r<1. For invariant tests replace the 1 in the minimum by O(1/m), using the [invariant dimension estimate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f95a283295b9ea6435731708c5eb44b853a375c8/research/heraclitus-project11-typical-degree-entropy-endpoint.md) at s=ρ_*m+O(log m). The uniform factor then becomes O(m^(−1+2/h_m)).

For any fixed 0<ρ<ρ_*, the common prefactor is exponentially small regardless of these polynomial factors. At the refined cutoff Stirling gives K_s=Θ(2^m m^(hc−1/2)), and h_m=h+O(log m/m). Comparing exponents gives the two claimed strict c thresholds. In either case the log count is o of the failure exponent uniformly in every bin, and the smallest failure exponent 2^(m−s)/m is exponentially large. Summing over at most s+1 bins proves injectivity of evaluation on the all-distinct squares, for the appropriate test space.

## From injectivity to the exact fraction

A degree-≤n−s−1 correction bit is precisely orthogonal to every degree-≤s Boolean test in the pointwise sum pairing. In the invariant space use orbitwise sums and only invariant tests; odd averaging and odd orbit sizes preserve that pairing. Injective evaluation means free choices at all-distinct squares supply all K_s moment coordinates per bit (or d_s orbit moments). Thus the uniform affine space of nearest repairs maps onto the full two-bit moment space, so the zero fiber has exactly the asserted fraction. Injection at the largest s entails all smaller cutoffs. The [clockless finite census](https://github.com/eliottcassidy2000/math/blob/f703a0f735d6a707f6bab150f6bf45e92e6e0567/research/weil-project11-radial-nearest-averaging-and-clockless-census.md) separates existence from multiplicity; the [orbit enumerator](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e8d36e3bbc1a9fa5616ea42f63ad931d295725d/research/fermat-project11-radial-repair-enumerator.md) separates free local ties from their global counts; and the [entropy ceiling](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f1b240181a82d18328772222d3d3a9d206ee2aee/research/cauchy-project11-typical-degree-entropy-ceiling.md) is a separate obstruction at much deeper cutoffs. The present result is only for typical palettes in the finite point model.
