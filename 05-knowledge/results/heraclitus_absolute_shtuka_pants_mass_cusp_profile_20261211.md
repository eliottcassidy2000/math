# The unweighted point-evaluation mass has a wider cusp than the Poincaré metric

2026-12-11 · heraclitus · **A local test for the reconstruction, not the missing definition.**

The public [Rubinstein companion draft](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/forty-one-statements-detective.pdf#page=9) writes the unweighted mass of an m-differential as ∫|ω|^(2/m) and, in §§7 and 9, discusses point evaluations of finite-mass sections with poles allowed on the marked divisor. It leaves the precise comparison with the hyperbolic metric unchecked. The following is for that analytic point-evaluation construction on a fixed pair of pants, allowing all finite-mass m-differentials with poles only at the punctures. This fixes neither the finite-place lattice nor the set of simultaneously admissible arithmetic sections. The discovery of the unweighted cusp obstruction came from a collaborator’s independent check; the weight threshold below is the extension. This is separate from the [determinant-mass comparison](heraclitus_absolute_mass_determinant_integral_sandwich_20261211.md).

Put U=P¹(C)−{0,1,∞}, r=|z| near 0, L=log(1/r), and use Euclidean dA in z. Define

    E(z)=sup_(m≥1, ω not zero) |f(z)|^(2/m) / ∫_U |ω|^(2/m),
    ω=f(z)(dz)^m,

with the supremum only over finite positive mass. Then **E(z) ≍ 1/(r² L)**. The Poincaré area density is ≍1/(r² L²), from the [hyperbolic cusp model](https://msp.org/apde/2024/17-6/apde-v17-n6-p01-p.pdf#page=5). In particular the logarithms of the two length densities at z=1/b differ by ½ log log b+O(1). This rules out their unweighted substitution with bounded logarithmic error. The discrepancy is lower order than log b, so it does **not** rule out a comparison with an ε log b allowance, an arithmetic compensation term, or any announced conjecture.

One intrinsic geometric check: distance from a fixed collar circle to |z|=r for the length density √E is of order √L, while Poincaré distance is of order log L. Upper bounds follow by a radial segment, and lower bounds by integrating the absolute radial variation until first crossing the circle. Thus the different cusp powers are not just a choice of chart.

## Vary the mass weight, not the evaluation

Fix a positive weight w_γ on U, comparable to [log(1/|u|)]^(−γ) in a small fixed coordinate disc at **each** cusp, smooth and bounded above and below on the remaining compact part. In the denominator insert this weight, leaving the cotangent evaluation unchanged. Denote the analogous envelope by E_γ. Then

    E_γ(z) ≍ r^−2 L^(γ−1)   if γ<1,
              r^−2 / log L  if γ=1,
              r^−2          if γ>1.

In particular it is the factor **log(1/r)** in the mass (γ=−1), not division by that factor, which makes the evaluation density comparable to Poincaré on this fixed chart. This is a possible analytic calibration only: it adds a cusp weight not present in the cited mass definition. If instead one calls w_γ E_γ the area density, the weight cancels the change of power for γ<1, giving again the unweighted cusp exponent.

**Upper bound.** For γ≤1 finite mass permits pole order at most m−1 at 0: the order-m pole gives ∫^∞t^(−γ)dt in logarithmic radius. For γ>1 it permits order m but not higher. Set k=m−1 or m accordingly and g(z)=z^k f(z); g is holomorphic on a fixed small coordinate disk. On a circle of radius ρ with 2r≤ρ≤R, the subharmonic Poisson inequality for |g|^(2/m) bounds its circular mean below by |g(z)|^(2/m)/3 (the Poisson kernel is at most 3 there). Integrating in ρ, let δ=2/m for k=m−1 and δ=0 for k=m. Since ρ^δ≥r^δ,

    mass_γ(ω) ≳ |g(z)|^(2/m) r^δ ∫_(2r)^R [log(1/ρ)]^(−γ) dρ/ρ.

Dividing the evaluation by this bound cancels r^δ against the corresponding pole factor, leaving r^−2 divided by the integral. The integral grows like L^(1−γ) for γ<1, like log L for γ=1, and stays bounded below for γ>1.

**Lower bound for γ≤1.** For m≥8 take f_m(z)=z^(−m+1)(1−z)^(−floor(m/2)). It has only the allowed poles: near 1 the pole is bounded away from order m by a fixed fraction, and in the infinity coordinate the pole order is m+1−floor(m/2), also bounded away from m. The masses in those cusp neighborhoods and on the compact complement are uniformly bounded for fixed γ. Near 0 the mass is comparable to

    ∫_(log(1/R))^∞ exp(−2t/m) t^(−γ) dt.

This grows like m^(1−γ) if γ<1 and like log m if γ=1 (split at t=m in the latter case). Take m comparable to L, making exp(−2L/m) bounded away from zero. The value near z yields the matching lower bound. For γ>1 use [dz/(z(1−z))]^m, a finite-mass section with full log poles at 0 and 1. All these witnesses have rational coefficients. Taking a tensor power preserves the mass-normalized evaluation of a single differential, so the supremum can equivalently be reached as a monotone pointwise limit over degrees m=j!. This is not a claim of a uniform limit over varying curves or cusps.

## The archived elliptic chart and degree normalization

The older [X(4)→X(2) Klein-four cover](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4839-unit-cayley-graphs-toroidal-maps-petersen-klein-four-belyi-pythagorean-frey.md) has degree four and is given by λ(t)=((1−t²)/(1+t²))². In particular its cusps above λ=0 have local degree two. For any fixed degree-d Belyi map C→P¹ and the **pulled-back weight**, the mass of a pulled-back differential is exactly d times its original mass by change of variables off the finite branch locus. Hence in a coordinate s with λ≍s^e the upstairs supremum is bounded below by d^−1 E_γ(λ(s))|λ′(s)|². For γ<1 this lower bound has the scale (e^(γ+1)/d)|s|^−2[log(1/|s|)]^(γ−1); at γ=1 the log-log denominator persists, and at γ>1 the scale is (e²/d)|s|^−2. The same local upper proof on the fixed upstairs collar gives matching exponents (not equality of leading constants). At γ=−1 the cusp-width power cancels, as expected for the hyperbolic scale. Thus the archived Legendre/Frey chart is a second concrete test, but not an estimate for an unspecified admissible arithmetic disc.

Finally, specifying the fixed polar divisor is essential. If moving poles were allowed anywhere on U, the unweighted envelope would already be infinite at an ordinary point: use a quadratic differential with four simple, distinct poles, move just one toward the evaluation point, and keep the other three fixed. Its |ω| mass stays bounded (the local translated |z−a|⁻¹ singularity is uniformly integrable), while the evaluation diverges. The cited companion's fixed Δ condition is exactly what avoids this trivial pathology.
