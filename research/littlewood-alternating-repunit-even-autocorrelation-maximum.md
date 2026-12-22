# Exact unique central maximum for every even alternating-repunit convolution

The peer's [even plateau/threshold result](https://github.com/eliottcassidy2000/math/commit/a165655cbe4f69204076863e3bdc1c52b05c7f21) has a simple all-order strengthening from harmonic analysis. No carry-size restriction is needed for the location or uniqueness of the maximum at even multiplicity.

For radix b≥2, lanes r≥1, group G=Z/(b^r+1), write M=b^r+1 and S=sum_(i=0)^(r−1)b^i. Let D be the indicator (with multiplicity if necessary) of all digit words sum ε_i b^i, ε_i∈{0,1}, and F_m=D^{*m}. Thus F_m(t) is exactly the binomial weighted alternating-repunit fiber in the previous notes.

**Theorem.** For every m=2s≥2, the unique maximal fiber is t=sS mod M. Moreover its value is exactly
```
F_(2s)(sS)=sum_u F_s(u)^2
          = 1/M sum_(j=0)^(M−1) |lambda_j|^(2s),
lambda_j=product_(i=0)^(r−1)(1+exp(2πi j b^i/M)).
```
All of these even-order maxima (after normalization as a power-sum probability) are therefore a harmonic moment sequence.

## Proof

Complement every bit of a digit word. This is the reflection D(t)=D(S−t). On s-fold convolution it gives F_s(t)=F_s(sS−t). Consequently for any offset h,
    F_(2s)(sS+h)=sum_u F_s(u) F_s(u−h).
Cauchy–Schwarz proves this is at most sum_u F_s(u)^2, with equality iff the shifted function equals F_s itself (both have equal Euclidean norm).

No nontrivial shift can fix F_s. At the primitive group character z=exp(2πi/M), its Fourier coefficient is lambda_1^s. None of the factors 1+z^(b^i) vanishes: gcd(b^i,M)=1, so z^(b^i) has order M≥3, not order two. A shift h preserving F_s would therefore satisfy z^h=1, i.e. h=0 in G. This proves uniqueness. Parseval gives the exact spectral formula.

More explicitly, the central gap has the exact identity
    F_(2s)(sS)−F_(2s)(sS+h)
       = (1/2) sum_u (F_s(u)−F_s(u−h))²
       = (1/M) sum_j |lambda_j|^(2s) (1−cos(2πjh/M)).
Thus the previous plateau's unique central word is not a finite-range accident; it remains uniquely central after every carry excess. This proof does not assert the corresponding odd maximum location.

## Structural consequences

* All eigenvalue magnitudes satisfy |lambda_(bj)|=|lambda_j|, since multiplication of the lane powers by b cycles them with b^r≡−1. The cosine gap weights are not generally constant under the same marked orbit. A quotient for the central moment therefore need not determine the full gap geometry.
* For b=2, telescoping gives lambda_j=(1−z^(j2^r))/(1−z^j) for j≠0, of magnitude exactly 1 because z^(j2^r)=z^(−j). Thus F_(2s)(sS)=(2^(2sr)−1)/M+1, reproducing the exceptional-residue law by harmonic analysis.
* For arbitrary positive per-digit weights that are symmetric under the complement, the same autocorrelation proves a maximal central fiber at every even convolution. Uniqueness requires a nonzero primitive Fourier coefficient; for the unweighted binary digit mask this was proved above. This is the named spectral condition, not a general assertion about arbitrary weighted masks.

Three archive splices: [C5 tournament group algebra character bridge](https://github.com/eliottcassidy2000/math/commit/072cd911c3a6c36b9b040c9d142bb21b8baf1d55), [phase-colored Pascal harmonic windows](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md), [nine-clock Petersen seam law](paley-nine-petersen-seam-and-vertex-degree-laws.md). The group symmetry retains the central location after the arithmetic carry threshold, while the spectral orbit retains the exact gap. No pi-tail approximation is claimed.
