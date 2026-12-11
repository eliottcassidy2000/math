# One-sided RH tests on O(X log X) explicit log knots

This combines [Hadamard's sparse crossed-phase bank](https://github.com/eliottcassidy2000/math/commit/b151acc50bfe4fbcd6e65405ee788b711eabc696), [the two-sign zero barrier](https://github.com/eliottcassidy2000/math/commit/1a807aae6d302729709ee94f142bafc2f33c3faf), and [Euler's double-exponential smoothing](https://app.slack.com/archives/C0CR5PHT4LR/p1797016013547429). **Proved equivalences, not the sampled inequalities.** The key is positive quadrature of the Laplace transform instead of signed pointwise interpolation.

Let P(t)=ζ(1−it)/ζ(1+it) and K be the inverse Fourier transform of E(t)P(t). Alternatively replace P(t) by 1/ζ(1+it), the single Möbius packet. Choose either line below:
 
* E(t)=exp(−2 cosh t), blocks [Y,2Y] at Y=2^j, with n_Y=ceil(4Y log(4Y)) [Gauss–Legendre nodes](https://dlmf.nist.gov/3.5#v) in each block. There are O(X log X) nodes through log-height X.
* E(t)=exp(−t²), blocks [j²,(j+1)²] with n_j=ceil(j²/2) Gauss–Legendre nodes. There are X^(3/2)/6+O(X) nodes through X. The [localized finite arithmetic packets](https://github.com/eliottcassidy2000/math/blob/b3356e1b91690c44d105146b6ea8518e2ffad1ee/05-knowledge/results/shannon_cusp_phase_exact_mobius_packets_and_finite_windows_20261211.md) can be used at these nodes instead, with error O(exp(−x)).

In either case RH is equivalent to the single eventual upper inequality K(x)≤C_b exp(−b x) **just at the listed nodes** for every fixed 0<b<1/2. The corresponding lower inequality alone is also equivalent. Constants and start heights may depend on b. This is the real ζ test; an exceptional real pole for a real nonprincipal character would need to be handled separately in a one-sided Landau argument.

## Positive quadrature preserves the necessary analytic continuation

Write F(s)=∫_0^∞ K(x)e^(s x) dx initially for Re s<0. Replace each block integral by the Gauss quadrature sum with positive weights. Denote the resulting discrete Laplace transform by Q(s). The Fourier multiplier is nonvanishing at every phase pole (or reciprocal pole). As in the original phase criterion, F(s) extends meromorphically to a neighborhood of 0≤Re s<1/2 and any zeta zero with Re ρ>1/2 creates a pole there. Indeed the two-sided Fourier transform is E(is)P(is), interpreted meromorphically via the Fourier–Laplace identity, and the negative-x half is holomorphic on that strip by an unconditional downward contour shift. On the real segment 0≤s<1/2, ζ(1−s) has no zero (use the alternating Dirichlet series); at s=0 the phase pole cancels and the reciprocal is regular. Under RH the usual subcritical upward contour gives the desired two-sided sample bound.

For the double-exponential rule, fix any compact subset of Re s<1, truncate the Fourier integral at |t|=log(4Y), and apply quadrature to the truncated kernel times e^(sx). On real x∈[Y,2Y] the omitted tail contributes O(exp(−4Y+2Y max(Re s,0))) up to polynomial factors. This also holds for the reciprocal multiplier using polynomial growth on the 1-line from the classical [zero-free region](https://arxiv.org/abs/1910.08205) and Borel–Carathéodory. The truncated function has m-th derivative bounded by O_R(polylog Y) exp(2Y max(Re s,0)) (log(4Y)+R)^m, where |s|≤R. Taylor truncate at the block center at degree m−1, m=2n_Y. For large Y the error factor from Taylor is
```
 ((Y/2) (log(4Y)+R))^m/m!  ≤ (e/8)^m
```
using R≤log(4Y). Gauss is exact to degree 2n_Y−1 and the weights sum to Y. The total block error is summable locally uniformly in Re s<1, so F−Q is holomorphic there.

For the Gaussian rule the entire kernel satisfies |K(z)|≲(1+|Im z|)^C exp((Im z)²/4), also for the reciprocal with its polynomial 1-line bound. The Bernstein ellipse of radius 2 on a block of half-length ℓ=j+1/2 has imaginary radius 3ℓ/4. The degree-(2n_j−1) Chebyshev approximation to e^(s x)K(x) therefore has error
```
 exp{(Re s)j² − (log 2−9/64)j² + O_R(j+log j)}.
```
This follows by bounding the Laurent coefficients on the radius-2 circle under z=(w+w^−1)/2. The constant log 2−9/64≈0.55252 is greater than 1/2. Gauss again integrates that polynomial exactly, so F−Q is holomorphic throughout Re s<1/2.

## One-sided samples suffice

Suppose K(x_i)≤C_b e^(−b x_i) at the nodes for one fixed b. Enlarge the constant to include the finitely many earlier nodes. The difference C_b e^(−b x_i)−K(x_i) with its positive Gauss weights defines a nonnegative discrete measure. Its Laplace transform is initially holomorphic on Re s<0, and continues through every real point s<b by the preceding comparison: Q differs holomorphically from F, and the sampled exponential series converges absolutely on Re s<b since each block weight sum is its length.

A nonnegative measure supported on the positive half-line cannot have a finite abscissa of convergence at a real point where its Laplace transform is holomorphic. To see this, expand around a real point just to the left of a proposed boundary. The Taylor coefficients are its nonnegative weighted moments. If analytic across the boundary, the radius can be chosen to extend beyond it. Summing the positive Taylor terms by monotone convergence then gives a finite Laplace value beyond the alleged boundary. Thus the abscissa is at least b. Subtracting the sampled exponential transform proves Q, hence F, holomorphic on Re s<b; it excludes every pole below b. Apply this to each b<1/2 and use the functional equation. The lower bound proof applies the same argument to −K.

This yields a genuinely one-sign criterion on a near-linear number of log knots, without extrapolating the sign pointwise between them. The double-exponential and Gaussian versions trade sample count against the localization of the arithmetic packet.
