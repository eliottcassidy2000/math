# Exact all-degree small-tilt penalty for the detuned Fejér bank

In [Shannon's small-tilt Jacobi limit](https://github.com/eliottcassidy2000/math/commit/8ace254f321d08fd8e6b486dad0bb6b0ac8d4ecb)
the factor 16 in degree one is the first case of the exact
all-degree penalty \((2m+2)^2\). More generally the limit has
a quadratic crossover when the root-sum cap grows on the
logarithmic small-tilt scale.

Here is the general computation for weight \(x^\alpha\,dx\)
on \([0,1]\), \(\alpha>-1\), and degree \(m\ge1\).
Write \(J_j\) for the monic orthogonal polynomials and
\(h_j=\lVert J_j\rVert^2\). Put
\[
 s_m=\frac{m(m+\alpha)}{2m+\alpha}.
\]
Among monic \(Q=x^m-s x^{m-1}+\cdots\) with \(s\le \sigma\),
the unique optimum is
\[
      Q_*=J_m+(s_m-\sigma)_+ J_{m-1}.
\]
Relative to the unrestricted minimum the squared norm is
\[
 1+\big((2m+\alpha)^2-1\big)
          \left(1-\frac{\sigma}{s_m}\right)_+^2.
\]

Indeed let \(Q=J_m+\sum_{j<m}d_jJ_j\). The coefficient constraint
is exactly \(d_{m-1}\ge s_m-\sigma\), and the orthogonal expansion
prices each \(d_j\) by the independent positive quadratic
\(h_jd_j^2\). The shifted Jacobi Rodrigues expression
\(x^{-\alpha}(d/dx)^j[x^{j+\alpha}(x-1)^j]/j!\)
has leading coefficient \(\binom{2j+\alpha}{j}\); the next
coefficient gives \(s_m\). Integration by parts against its
monic version and the beta integral give
\(h_j=[(2j+\alpha+1)\binom{2j+\alpha}{j}^2]^{-1}\).
The consecutive binomial quotient cancels the denominator in
\(s_m\): \(s_m^2h_{m-1}/h_m=(2m+\alpha-1)(2m+\alpha+1)\).
The formulas hold for generalized real binomial coefficients.

For the quarter-turn filter \(\alpha=2\), \(L=\log(1/\tau)\).
Any fixed physical cap has rescaled limit \(\sigma=0\); hence
the constrained tilted cumulant has \((2m+2)^2\) times the
unrestricted leading norm (for example 16, 36, 64 in degrees
1, 2, 3). If the physical cap divided by \(L\) tends to
\(\sigma\), the same compactness and quadratic scaling proof
applies: the only changed step is that the coefficient
half-space tends to \(s\le\sigma\), and any limiting boundary
trial is approximable by shifting its subleading coefficient
by \(o(1)\). In particular this limiting cap becomes ineffective
at \(\sigma=s_m\), with a quadratic rather than linear penalty
below the boundary.

This calculation concerns the cumulant **after** the stated
large-conductor reduction. It neither interchanges that limit
uniformly with small tilt nor bounds the unfiltered prime-side
quantity required for GRH.
