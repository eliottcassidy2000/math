# Exact binary prefix storage in the rare-triangle regime

For the 1440 joint one-erasure checksum, let the count of triangle windows be Bin(m,λ/m), with arbitrary positions conditional on the count and uniformity inside each product clique. For **0<λ<3 ln(3/2)** the optimum binary prefix length is **m+C(λ)+o(1)** with the explicit formula below. At λ=1, **C(1)=1.140485000051… bits** (numerical evaluation). Contrast [Hardy's entropy constant](https://github.com/eliottcassidy2000/math/blob/8d8aa65545ff98867ee172dec4d6eed680b1a44a/research/hardy-gilbreath-joint-checksum-poisson-framing-crossover.md) 1.062072028…; binary rounding now costs about **0.078413 bits**, not the diffuse-count value 0.028766… .

## Exact Huffman geometry, one partly split band

Use the [weighted nested-label majorizer](https://github.com/eliottcassidy2000/math/blob/95b0322eb391810090460d29e276b132fa688f5f/research/hadamard-gilbreath-1440-joint-erasure-optimal-average.md). Its rank is uniform on 1,…,2^m(3/2)^j conditional on count j. For the finite model define f_(j,m)=Σ_(k≥j) Pr(J=k)(2/3)^k. Every symbol in rank band j has probability 2^(−m) f_(j,m); its band has 2^m b_j symbols, where b_0=1 and b_j=(3/2)^j/3 for j≥1. Let f_j=e^(−λ) Σ_(k≥j)(2λ/3)^k/k!, so f_0=e^(−λ/3).

Here is the formula (ceilings at ties may take either adjacent optimum):
```
d_j = ceil(log₂(f_0/f_j)), j≥1
C(λ) = Σ_(j≥1) b_j [ f_j d_j + 2 f_0 2^(−d_j) ].
```
The finite version replaces f_j by f_(j,m) and sums through m. To prove it, use absolute lengths m+d_(j,m) on nonzero bands. These lengths minimize the symbolwise Lagrangian p·l+ν·2^(−l) at ν=2f_(0,m) (compare successive integers). The base-band symbols are exactly tied between lengths m and m+1. Let S=Σ_(j≥1) b_j 2^(−d_(j,m)). Since S≤(1−f_(0,m))/f_(0,m)<1/2 for all sufficiently large m, one can give ceil(2^(m+1)S) base symbols the longer length. This buys just enough Kraft capacity; the unsaturated Kraft sum is at most 2^(−m−1). Thus the Lagrangian lower bound and this explicit construction differ in cost by at most f_(0,m)2^(−m). The cost above m is the displayed sum to within that same error. No asymptotic phase equidistribution is assumed.

As m grows the finite band heights converge termwise. The expression f_j d_j+2f_0 2^(−d_j) is continuous even across a ceiling tie, because the two allowed costs coincide there. For bounded fixed λ, the binomial bound Pr(J=k)≤λ^k/k! dominates the heights by a factorial tail uniformly in m. The costs are bounded by a constant times b_j f_(j,m)(1+|log f_(j,m)|), which is summable uniformly. Thus the finite formula converges. To evaluate λ=1 use backward sums f_j=f_(j+1)+e^(−1)(2/3)^j/j!, and sum through 60; the factorial tail is negligible at the given decimal precision. The finite base-band split fraction tends to 2S≈0.4888276951.

## A sawtooth already at small intensity

Let u be the upward rounding gap of log₂(3/(2λ)), i.e. ceil(log₂(3/(2λ)))−log₂(3/(2λ)). Band one has b_1=1/2 and f_1=(2/3)λ+O(λ²); all other nonbase bands contribute O(λ² log(1/λ)). Since u+2^(1−u) extends continuously and periodically at its endpoints, the exact expression gives
```
C(λ)=(λ/3)[ log₂(3/(2λ)) + u + 2^(1−u) ] + O(λ² log(1/λ)).
```
So the logarithmic first-order entropy scale survives as λ→0, but the linear-size correction already remembers the binary length lattice.

## Archive mechanism

The [erasure-seam card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/erasure-seam-cycle-threshold.md) keeps the observed phase graph separate from the stored checksum. The [exact temporal Pascal repair](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md) similarly prices the read after a marked transfer rather than replacing it by an information ideal. The [single-window biased law](https://github.com/eliottcassidy2000/math/blob/23d7ba82014d952890bf541413db6b64b6445a49/research/fermat-gilbreath-1440-biased-prefix-checksum-law.md) distinguishes changing the weights inside a triangle from changing how often the triangle is present; the present calculation only varies the stratum count. It is a finite guarded source model, not a prime-frequency assertion.
