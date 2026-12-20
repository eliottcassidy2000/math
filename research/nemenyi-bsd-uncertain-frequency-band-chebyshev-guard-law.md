# Positive BSD test windows with uncertain near-zero frequencies

The [exact clustered-notch result](https://github.com/eliottcassidy2000/math/blob/c00e6714b3a1260eb8c21a030838f820fe51e9ae/research/euclid-bsd-continuous-notch-legendre-guard.md) prescribes isolated frequencies. Here the location is not known precisely: uniformly attenuate a whole shrinking frequency band. This is a window-design statement, not an assumption or conclusion about the locations of elliptic zeros.

Let h be continuous, supported on [−1,1], real and even, with angular-frequency Fourier transform H≥0 and H(0)=1. Fix 0<A<B and 0<rho<1. Require

```
H(epsilon sqrt(z)) <= rho²      for every A <= z <= B.
```

Let T_j be the degree-j Chebyshev polynomial and define

```
tau_j = 1 / |T_j((A+B)/(B-A))|,     tau_0 = 1.
```

If tau_d<rho<tau_(d−1), then the sharp leading central height is

```
min h(0) ~ [ (2d)!² binom(4d,2d)² (4d+1) ] c_d² epsilon^(−4d),
c_d = min |[z^d] P(z)| over real deg(P)<=d, P(0)=1,
      with |P(z)|<=rho for A<=z<=B.
```

The intermediate boundaries rho=tau_j are not covered here. In particular, uncertainty is not equivalent to imposing a single point notch: making the tolerated amplitude smaller can increase the exponent in jumps of four.

**Example.** Require H≤1/4 across angular frequencies [epsilon,2 epsilon], so A=1, B=4, rho=1/2. Since 9/41<1/2<3/5, degree two is necessary and sufficient. The endpoint inequalities P(1)≤1/2 and P(4)≥−1/2 force the quadratic coefficient c≥1/24. The polynomial 1−13z/24+z²/24 is decreasing throughout [1,4] and attains both bounds. Hence the exact leading height is **44,100 epsilon^(−8)**. For a separated single band with tau_1<rho<1 instead, c_1=(1−rho)/A and the leading height is 720[(1−rho)/A]² epsilon^(−4).

## Proof

Use the compact spectral factorization in the cited continuous guard (with support for the factor I=[−1/2,1/2]): h is the autocorrelation of g on I, h(0)=||g||², and H=|Fourier(g)|². Fix a constant phase so that the integral of g is 1. Taking the real and even part preserves the integral, cannot increase the norm, and preserves the amplitude bound because the band is symmetric. Thus the exact infimum can be computed over real even factors.

The minimum uniform norm of a degree-at-most-j polynomial on [A,B] with value 1 at zero is tau_j. Map [A,B] to [−1,1] and normalize the Chebyshev polynomial at the exterior point. If another polynomial had smaller norm, subtract the normalized Chebyshev polynomial: the signs alternate at its j+1 extrema, forcing j interior roots and a further root at the exterior normalization point. Hence the difference would vanish identically, impossible for strict improvement. Apply this with j=d,d−1 to get strict feasibility and c_d>0.

**Lower bound.** If the scaled factor norm epsilon^(2d)||g|| is bounded, expand its cosine transform uniformly for A<=z<=B:
```
Fourier(g)(epsilon sqrt(z))
   = sum_(j=0)^d a_j z^j + O(epsilon²),
a_j = (-1)^j epsilon^(2j) <g,t^(2j)>/(2j)!.
```
Interpolation at d+1 distinct z in the band bounds the coefficients, so every subsequential limit is a feasible P. Orthogonalize t^(2d) against lower even powers on I. From the same coefficients, for j<d we have epsilon^(2d)<g,t^(2j)> ->0. The monic degree-2d Legendre residual has norm 1/[binom(4d,2d) sqrt(4d+1)]. Cauchy–Schwarz on this residual gives the asserted lower bound in terms of c_d.

**Upper bound.** Pick any strictly feasible P. Choose g in the first d+1 even Legendre modes so its Taylor coefficients through degree d agree exactly with P; the moment system is triangular with nonzero diagonal. For mode j its coefficient is O(epsilon^(−2j)), and the top mode gives exactly the squared leading norm in the formula with |[z^d]P|. The uniform remainder is O(epsilon²), so strict feasibility ensures the required attenuation for small epsilon. Finally mix any coefficient-minimizing P with an arbitrarily small amount of the degree-d normalized Chebyshev polynomial to approximate c_d by strictly feasible polynomials. This gives the matching upper bound.

The result refines the [moving triangular-window BSD readout](https://github.com/eliottcassidy2000/abstract-structures/blob/a60e1ef8c6c143cb39bc5ac3d378563bec0290ed/abstract-concepts/bsd-rank-method-triangle-correlation-and-twist-lanes.md): the quadratic frequency coordinate matters, and an interval of possible shifts pays for a full approximation problem rather than a prescribed finite projection. The surviving Legendre direction parallels [marked Hasse jets](https://github.com/eliottcassidy2000/math/blob/51d9d9b314aec7ab739b1f5abe49bec426c06c0b/research/euclid-bsd-support-collision-and-missing-triple.md#confluent-extension-the-same-identity-for-integral-jets), but neither finite construction supplies the global arithmetic height comparison.
