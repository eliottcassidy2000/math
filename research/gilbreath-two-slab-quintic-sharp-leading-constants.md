# Sharp leading constants for the two-slab fifth-moment resonance

In the [common-lower-fiber model](https://github.com/eliottcassidy2000/math/blob/fbb6ec27b114f91383bf25e60613344d0dcdcae1/research/gilbreath-two-slab-quintic-resonance-quartic-cutoff.md), let L be even and D the difference between slab starts. The largest fifth binomial-moment difference between two distinct-slot choices with the same quotas and the same moments through degree four is
```
(1/2304 + o(1)) D²L⁴   if L ≪ D ≪ L⁴,
(1/6144 + o(1)) DL⁵    if D ≫ L⁴.
```
Here A≪B means A/B→0. Both constants are attained asymptotically with **half-full slabs and distinct slots**. This concerns the diameter, not contiguous coverage, and not the prescribed half-center fiber. It parallels the [sharp quartic constants](https://github.com/eliottcassidy2000/math/blob/f3af6882f5ef404d7e019be9da05b85fb48e4c71/research/gilbreath-two-slab-quartic-sharp-leading-constants.md).

## Upper bounds: Chebyshev sign profiles at two different grades

Use local centered coordinates y=j−(L−1)/2 on the right slab, whose center lies at d=D/2 from the whole board's center. Antisymmetrize the signed difference across the board center; this preserves the odd moments and gives right coefficients in {−1, −1/2, 0, 1/2, 1}. Write b_k for their right local power sums. The lower moments force b₀=b₁=0 and b₃=−3d b₂. The fifth power difference, divided by 120 for the binomial read, is
```
[(40/3)d² b₃ + 10d b₄ + 2b₅]/120.
```

Near resonance the b₄,b₅ terms are o(D²L⁴). Subtract the linear term from the normalized cubic, giving the monic polynomial P₃(x)=x³−x/2. This does not change b₃ because b₁=0. Its absolute integral on [−1,1] is 1/4, so |b₃|≤(1+o(1))L⁴/64. The coefficient of b₃ in the binomial read is D²/36, giving 1/2304.

Far from resonance |b₂|=O(L⁴/D)=o(1). It lies in (1/8)ℤ since y is half-integral, so b₂=b₃=0. Subtract the lower terms of P₄(x)=x⁴−3x²/4+1/16. Its absolute integral is 1/8, giving |b₄|≤(1+o(1))L⁵/256. The coefficient of b₄ is D/24, giving 1/6144.

For both integrals, P_m=2^(−m) U_m, where U_m(cos θ)=sin((m+1)θ)/sin θ. Substitution shows ∫|U_m|=2. The signed profile sgn U_m is also orthogonal to every polynomial of lower degree for Lebesgue measure on [−1,1]: sin θ times a polynomial in cos θ of degree less than m is a linear combination of sine waves of frequencies 1,…,m, all orthogonal to sgn(sin((m+1)θ)).

## Integer lift without reducing the leading constant

Let B_k denote the right slab's *uncentered binomial* moment differences. We treat the two right selections as separate integer lifts and then reflect their difference antisymmetrically.

In the near regime prescribe B₀=B₁=0. Choose B₂ to be the nearest even integer to −(1−η)L⁴/(192D), with η→0 slowly. Put
```
B₃ = −((D−L+1)/2 + 1) B₂.
```
This is integral and gives the exact constraint b₃=−3d b₂, with b₂=2B₂ and b₃=−3D B₂. In particular b₃=(1−η)L⁴/64+O(D), while b₂=O(L⁴/D)=o(L³). The target normalized jet differs from that of f=(1−η)sgn U₃ on the discrete right slab by O(1/L+L/D+D/L⁴) in each grade, using scales L^(k+1); this includes the Riemann-sum error for the finitely many sign transitions.

In the far regime prescribe B₀,…,B₃=0 and round B₄ to the nearest integer to (1−η)L⁵/(24·256). With f=(1−η)sgn U₄, normalized errors are O(1/L); multiplying B₄ by 24 gives b₄.

For either case, start with the two fractional vectors (1+f)/2 and (1−f)/2. For each grade choose a pair of integer targets with prescribed difference B_k and mean within 1/2 of half the full slab moment. For grade zero both equal L/2. Correct each fractional vector to its target: the normalized binomial column Gram matrix divided by L tends to a strictly positive definite integral Gram matrix, so a normalized moment error of size δ changes each weight by only O(δ). Choose η to dominate δ and log(L)/L while still tending to zero. This leaves enough interior margin to apply the [distinct-subset saturation theorem](https://github.com/eliottcassidy2000/math/blob/99f2a300886d17db1ae9ab1718197cdca803438f/research/contracted-newton-zonotope-exact-distinct-subset-saturation.md) separately to each right target. The output is two genuine half-full subsets; using the opposite choice under reflection gives the corresponding left halves. Their difference cancels every even centered moment, and the prescribed odd equations cancel the other lower moments exactly. This preserves the two leading constants and does not allow weighted or repeated sites in either subset.
