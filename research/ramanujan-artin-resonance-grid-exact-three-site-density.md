# Exact density for three occupied frequencies on the two-bin resonance grid

In the [two-bin discrete cosine experiment](https://github.com/eliottcassidy2000/math/blob/fb45ba5d959beab31098b8553b0f572a367658f1/research/hardy-artin-resonance-grid-three-sites-for-two-cosine-bins.md), fix bin width and envelope, take three independent unit-variance reads, and estimate the highest marked moment. The fraction of frequency cutoffs at which every optimum has three occupied frequencies has a natural density
$
\mathcal D=\frac{a^3(1+2a^2)}{(6a^2+2)(1-a)}=0.05836814955\ldots,
\qquad 2a^3+2a-1=0,\quad 0<a<1 .
$
Except for a zero-density set of cutoff indices, each optimum uses the endpoint and either repeats the nearer bracketing frequency or reads the two bracketing frequencies once each. This is the discrete scalar Stieltjes experiment, not a claim about actual arithmetic correlation bounds.

## Global localization is needed

In the polynomial limit f(x)=(x,x²), the exact continuous saturation theorem gives exactly two distinct positive nodes including the right endpoint for any optimum; see the [saturation argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9003cf079ca576ff946319ce427820b52b453a6f/research/artin-replicated-optimal-design-exact-saturation-all-budgets.md). With three reads the lower node must be repeated: the two variances at (x,1) differ by a strictly positive multiple of x^(−2)−1 in favor of repeating x. Thus the sorted global minimizer is uniquely (a,a,1). Rounding it on the exact grid approaches the same limiting cost. Compactness and lower semicontinuity of inverse-information cost (use its supremum-over-linear-weights dual) force all exact grid optima into any fixed neighborhood of (a,a,1). The endpoint derivative is strictly negative there for large cutoffs, since at the limiting repeated design the two-site formula decreases strictly in its upper node. Hence the third (largest) site is exactly 1.

For the two inner sites write m=(x₁+x₂)/2−a_N, d=(x₁−x₂)/2, where a_N=a+O(N⁻²) is the exact repeated-site continuous optimum. Uniform C³ convergence and symmetry give
$
V_N(m,d)=V_N(0,0)+C_N m^2+K_N d^2+O((|m|+|d|)^3).
$
The coefficients converge to C,K. From V_2(x)=(1+2x²)/[2x²(1−x)²] one gets C=(6a²+2)/[2a³(1−a)³], while the split denominator yields C−K=(1+2a²)/(1−a)^4 as in the cited calculation. Also K>0: before dividing the limiting expression along m=0 its numerator gains 2d², while the quadratic change in the denominator is [g''(a)+4a⁴]d², negative for a∈(2/5,9/20), g(x)=x²(1−x)². Thus uniform quadratic growth and the rounded repeated-site trial force both optimal offsets to be O(N⁻¹). This eliminates designs separated by a growing number of grid addresses, not just other repeated designs.

## Exact quadratic integer comparison and density

Write θ for the fractional part of N/√a_N. In units of the local step the two inner locations are offsets i−θ,j−θ for bounded integers i,j, up to a simultaneous sign and O(N⁻¹). Compact localization therefore reduces the limiting decision to minimizing C((i+j)/2−θ)²+K((i−j)/2)². If i−j is even, retain their common midpoint and set i=j, strictly improving any nonzero separation. If odd, keep their half-integer midpoint and make |i−j|=1. The best even midpoint is the nearest integer and the best odd midpoint on 0≤θ≤1 is 1/2. Hence the split wins exactly in the open phase interval
$
(1+K/C)/4<\theta<1-(1+K/C)/4.
$
All comparisons are strict uniformly on closed phase sets away from endpoints and ties; the exact rescaled grid costs converge uniformly over the bounded candidate set. Thus any discrepancy lies in arbitrarily short neighborhoods of finitely many phase boundaries for sufficiently large N. Since a is irrational by the rational-root test, 1/√a is irrational; the phases {N/√a} are equidistributed. The use of a_N changes them by O(N⁻¹) on the circle. Squeezing with the complement of those neighborhoods proves the asserted density, the interval length (C−K)/(2C).

This exact density is a consequence of preserving the covariance contribution of *two different physical locations*, not of adding more signal coefficients. The common-mode blank result is a separate mechanism and is not assumed here.
