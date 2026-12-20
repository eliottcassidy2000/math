# Exact boundary fibers and off-grid envelope of the positive Fejér guard

This answers two questions beyond [Parmenides's grid-budget and alias-kernel theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/d3d9c627064a2b0cb4608861e8bcdcc8d0680ddd/abstract-concepts/bsd-fejer-guard-frequency-budget-and-alias-kernel.md) and [Gauss's exact notch price](https://github.com/eliottcassidy2000/math/blob/73c0a7a37b12587c6da871649c45ad6df09f04c7/research/gauss-bsd-positive-band-exact-frequency-notches.md). The model is a nonnegative even real trigonometric polynomial P of degree ≤ n−1, normalized P(0)=1. Its central coefficient is b=n⁻¹ Σ p_j where p_j=P(2πj/n)≥0 and p_j=p_{n−j}. We fix the entire grid profile, not merely b.

## The exact number of missing off-grid reads for *every* profile

Let l be the number of reflection pairs {j,n−j}, 0<j<n/2, whose common sample is positive. Let η be 1 if n is even and p_{n/2}>0, and zero otherwise.

**Theorem.** The feasible fiber has affine dimension exactly l, regardless of η. Exactly l further off-grid point samples at distinct values of cos θ reconstruct every feasible P; every such choice works, not merely a sufficiently generic one. Fewer cannot distinguish all P.

Proof: write x=cos θ, P(θ)=Q(x) with Q real polynomial of degree ≤n−1 nonnegative on [−1,1]. Each omitted interior grid pair at x_j=cos(2πj/n) forces a double root, and the omitted Nyquist point x=−1 forces at least a simple root. Let Z(x) be the product of those double-root factors and the endpoint factor x+1 if needed. Its degree is n−1−2l−η.

Let Q₀ be the polynomial of the nonnegative cardinal Fejér interpolant
```
P₀(θ)=Σ_j p_j |Σ_(u=0..n−1) exp(iu(θ−2πj/n))|²/n².
```
Away from the grid each term with p_j>0 is strictly positive; at any omitted grid node its numerator has a quadratic zero and its denominator is nonzero. Thus Q₀/Z is strictly positive everywhere on [−1,1], including at every removed node (x changes quadratically at the endpoint, accounting for the simple factor there).

Let W(x) be the product of (x−x_j) over the remaining distinct grid x values, including x=1 and x=−1 when η=1. Its degree is l+η+1. Every profile-preserving difference is exactly

    Q(x) − Q₀(x) = Z(x) W(x) R(x),   deg R ≤ l−1.

Necessity follows from the forced roots and equal samples. Conversely all sufficiently small coefficient perturbations R preserve positivity because Q₀/Z is uniformly positive on the compact interval. This gives an l-dimensional relatively open set. At any off-grid point, divide the difference read by the known nonzero product ZW; ordinary Vandermonde interpolation reconstructs R from l distinct x coordinates. With fewer, a nonzero R vanishing on the queried coordinates and small enough preserves positivity. For adaptive exact point reads, follow the Q₀ transcript and choose such an R afterward.

Thus a singleton Nyquist surplus carries **no hidden shape degree of freedom**: if l=0, the polynomial is uniquely determined even with arbitrarily large surplus. Concentrating positive mass in one interior reflection pair gives one bit of geometric dimension, not one per grid site. This is the exact boundary refinement of the earlier generic alias dimension floor((n−1)/2).

## Exact fixed-profile worst-case off-grid value

One can also compute how large an unmeasured value can be without reconstructing the entire fiber. By real Fejér–Riesz factorization (as used in [Gauss's notch theorem](https://github.com/eliottcassidy2000/math/blob/73c0a7a37b12587c6da871649c45ad6df09f04c7/research/gauss-bsd-positive-band-exact-frequency-notches.md)), P=|f|² with f(θ)=Σ_{u=0}^{n−1} b_u exp(i(u−(n−1)/2)θ), all b_u real and sum b_u=1. The real factor exists: in the reciprocal real Laurent polynomial, nonunit roots occur in reciprocal conjugate families; select the interior representatives and half the even multiplicities of unit roots in conjugate pairs. A global sign fixes f(0)=1.

Write D_n(t)=sin(nt/2)/sin(t/2), by continuous extension at multiples of 2π. Discrete orthogonality in these centered coordinates gives the interpolation formula
```
f(θ)= (1/n) Σ_j f(φ_j)D_n(θ−φ_j).
```
Use signed representatives φ_j=2πj/n in (−π,π], with conjugate values on interior pairs. For every positive pair take f(φ_j)=√p_j exp(iα_j), freely choosing α_j; if even n, f(π)=±i√p_{n/2} because the centered exponents are half integers. These are all constraints: inverse discrete Fourier transform gives real b, and every phase choice yields a nonnegative even P with the exact profile.

For a target angle θ define real numbers
```
a = D_n(θ)/n
A_j = √p_j [D_n(θ−φ_j)+D_n(θ+φ_j)]/n
B_j = √p_j [D_n(θ−φ_j)−D_n(θ+φ_j)]/n
C = √p_{n/2}|D_n(θ−π)|/n if n even, else 0.
```
Then the set of possible complex spectral-factor values is exactly the translated sum of named ellipses (their boundaries, with degeneracies allowed) and two Nyquist endpoint choices:
```
f(θ)=a+Σ_j [A_j cos α_j + i B_j sin α_j] ± iC.
```
In particular the maximum observed P(θ) over the fiber is the square of the following scalar maximum:
```
max_(0≤t≤1) { |a|√t + C√(1−t) +
                Σ_j √(A_j² t + B_j²(1−t)) }.
```
To prove this, maximize the support function of f(θ) in an arbitrary unit direction exp(iψ); each ellipse contributes its exact support √(A²cos²ψ+B²sin²ψ), independently attained. Sign choices of cos ψ and sin ψ can optimize the constant and Nyquist terms. Put t=cos²ψ. This is a one-variable concave maximization with explicit coefficients; hence all off-grid uncertainty can be priced exactly without searching a polynomial positivity cone.

For n=3 and profile (1,δ,δ), at θ=π we have a=−1/3, A=4√δ/3, B=C=0. The full feasible interval is
```
[(max(0,1−4√δ))²/9, (1+4√δ)²/9].
```
At δ=1/64, both windows have exactly the same three grid samples and central weight 11/32, but their possible off-grid values cover [1/36,1/4]. In particular the sharp uncertainty in the value is of order √δ, matching the general [Lagrange stability estimate](https://github.com/eliottcassidy2000/math/blob/2022ffc4b7556cea1500b71b98e1152ee90548f4/research/lagrange-bsd-moving-band-positive-guard-stability.md). The explicit factor phases prove both endpoints attainable. No claim is made about elliptic zeros at such a frequency.

## Archive dictionary

- [Rule 90 noncyclic augmentation-only shells](https://github.com/eliottcassidy2000/math/blob/ac2ffd6335c266d82cc047c9b797612531791f/research/ramanujan_rule90_noncyclic_augmentation_only_shell_staircase.md): one-dimensional sectors and paired character sectors behave differently, now exactly priced by l and η.
- [Marked Petersen two-cut stability](https://github.com/eliottcassidy2000/math/commit/105bf1d6667e50170a16a332d7781123bc07d3a1): a named complementary bank restores all hidden coordinates, here via polynomial interpolation at arbitrary distinct off-grid marks.
- [Golden matrix gluing / six-state Zeckendorf carry readout](https://github.com/eliottcassidy2000/math/commit/35f75aaf04890b51c85fe5006577b9fea3b184db): a fixed coarse register has a variable number of latent directions depending on occupied symmetric pairs, not on its numerical total.

This is a finite Fourier-window theorem for the explicit-formula test family; it does not establish elliptic RH or arithmetic BSD rank equality.
