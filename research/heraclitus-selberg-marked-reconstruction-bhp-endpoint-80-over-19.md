# Shaibat's marked reconstruction at 80/19: lower occupancy is enough

Read the [actual Hexagon PDF](https://hexagonmath.org/pdf/2612.03803v1), especially Lemma 3, Proposition 4 and (11), (13)–(16), pp. 4–7. It uses prime counts for two different jobs: *lower* occupancy to normalize the sample mean on an original cell, and *upper* counts for the atomic mass, including after division by a composite's cofactor. They need not come from the same prime-number theorem.

**Reconstruction result.** In the preprint's setting and notation, take sampling-cell exponent h=21/40, rho=19/40, and d=80/19. Proposition 4's reconstruction estimate still holds, with error operator norm O(M^(-alpha) log² M) for, e.g., alpha=1/6. In particular the new numerical threshold for this reconstruction step is below 60/13, including equality at 80/19. This note checks the reconstruction substitution; it does not certify the preprint's complete conclusion about membership in the ordinary Selberg class.

## 1. Lower bounds only on original cells

[Baker–Harman–Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf) prove a uniform lower count of at least 0.09 x^(21/40)/log x in a forward interval of length x^(21/40) for large x. Partition [X,2X) into floor(X^rho/4) equal cells; their common length H is comparable to X^h and exceeds (2X)^h. Omitting endpoints or the single prime at Y=√M costs at most two. Thus N_I ≫ H/log X without any prime number *asymptotic* at this exponent.

The upper bound N_I ≪ H/log X follows from the interval Brun–Titchmarsh bound (modulus one, [Montgomery–Vaughan](https://doi.org/10.1112/S0025579300004708)). More importantly, use the same upper bound for the divided interval of length H/q when q ≤ 2X^delta, with any fixed 0<delta<h/2 and delta<1/4. Its length is still a positive power of X, so the bound is O(H/(q log X)) uniformly. No divided interval needs a lower bound.

With the source's weights ν(p)=ℓ(p)^(-3) for p>Y and zero otherwise, the mass proof now goes through: primes contribute O(H/log⁴ X); for a composite n=qp with a prime p≥X^(1−delta), sum the divided upper bound times ν(q)ℓ(p)^(-3), using ∑_q ν(q)/q bounded by the convergent product. Remaining composites split into two factors each at least X^(delta/2), each contributing O(log^(-3) X) via ℓ(rs)≤ℓ(r)ℓ(s). Hence the full measure satisfies m(I)≪X^(2alpha)H ℓ(X)^(-4). The averaging operator B stays bounded, and (11)'s individual prime estimate is unchanged.

## 2. A trace bound on the same cell up to equality

Let u=Tb for input supported on [Z,2Z), and v=(XZ/M²)^(1/d). Use the source's Lemma 2 derivative bound ∥u'∥_{2,X}≪v/X ∥b∥₂ and its unweighted isometry. For an absolutely continuous u on each cell I, averaging |u|² and integrating its derivative gives
```
sup_I |u|² ≤ H^(-1)∥u∥²_{2,I}+2∥u∥_{2,I}∥u'∥_{2,I}.
```
This works for arbitrary cell length. Both the sampled mean and the pointwise geometric component are bounded by this supremum. Multiplying by m(I), summing, and taking the square root gives
```
∥E_{X,Z} b∥ ≪ X^alpha ℓ(X)^(-2) (1+X^(−rho)v)^(1/2) ∥b∥₂.
```
Separately, the within-cell difference estimate |u(p)−u(x)|≤sqrt(H)∥u'∥_{2,I}, with the **same** mass bound, gives the factor X^(−rho)v instead of the square root. Thus the high-output block estimate in H is bounded by
```
X^alpha Z^(−alpha) (ℓ(Z)/ℓ(X))²
 × min( X^(−rho)v, (1+X^(−rho)v)^(1/2) ).
```

At d rho=2 the block center is Z*=M²X. Write Z/Z*=2^j with j real if the grid is shifted. The displayed coefficient is bounded by
```
C M^(−2alpha) (1+|j|)²
 × 2^(j(1/d−alpha))  if j≤0,
 × 2^(j(1/(2d)−alpha))  if j≥0.
```
Here X≥√M uniformly absorbs the factor log M in the ratio of logs. The first slope is positive and the second negative. For fixed X, advancing Z one dyadic block increments j by one; for fixed Z, advancing X decrements j by one. Both Schur sums are O(M^(−2alpha)), so their geometric mean bounds the operator on the orthogonal Hilbert sum of blocks. Summing all block norms at once would fail at equality. This complements [Hardy's critical Schur argument](https://github.com/eliottcassidy2000/math/blob/90d94b52ddc9af57468c8a9a4e283567d32b66a8/research/hardy-selberg-critical-sampling-endpoint-schur.md), taking the trace directly on the original cells and replacing its conditional prime occupancy by the established lower-bound input above.

The low-output and unit-atom estimates use only d>2 and 1/(2d)<alpha<1/d. Their preprint proofs apply unchanged and give O(M^(−alpha)ℓ(M)²) in sum. For alpha=1/6 the margins are 1/d−alpha=17/240, alpha−1/(2d)=23/480, and h/2−alpha=23/240. The local-uniform argument on paired Gaussians still identifies the same marked values (one can take finite truncations and then use convergence in the Hilbert sum). Thus the bounded inverse and small unit functional survive at d=80/19 using published prime estimates, not an unproved uniform lower bound. Stable recovery is distinct from the remaining theorem audit. No Gilbreath bound, Hardy–Littlewood estimate, or nonintegral-degree verdict is inferred from the block estimate alone.
