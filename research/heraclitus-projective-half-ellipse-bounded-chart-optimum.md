# Half-ellipses minimize the continuum determinant energy, and no bounded-shape lattice family beats them

[Hadamard's primitive half-disk construction](https://github.com/eliottcassidy2000/math/blob/fe2bbe5b57ce86bcb23b9251b133987e14af3806/research/absolute-shtuka-projective-primitive-disk-second-order-upper.md) gives the constant log(π/6)−1. This is optimal for every fixed bounded shape, even if one selects only some primitive points, lets the shape vary with N, and uses a different integral unimodular chart each time. The unrestricted asymptotic constant is not proved: an escaping family with no bounded chart is not covered.

## A density-cap theorem

Represent each unoriented direction in the upper half-plane. Let ρ be a bounded-support probability density there with 0≤ρ≤D. For independent X,Y of law ρ,
```
E log|det(X,Y)| ≥ −1−log(πD).
```
Equality is attained exactly by density D on a centered half-ellipse, up to null sets. Here the half-ellipse is the part in the chosen half-plane of an origin-centered ellipse.

Write X=(r,θ), put φ=2θ modulo 2π, use normalized angular measure σ=dφ/(2π), and put u=r²/2. The joint density with respect to dσ du is πρ. If f(φ) is its angular marginal, the radial contribution to pair energy is E log(r²). At fixed f it is least when the joint density on each ray is πD for 0<u<f(φ)/(πD), then zero. This follows by moving mass from above the cutoff to an unsaturated region below it, or by integrating the difference against log(2u)−log(2f/(πD)). This gives
```
E log(r²) ≥ log(2/(πD)) − 1 + integral f log f dσ.
```
The remaining term is the mean of log|sin((φ−ψ)/2)|. Let m_j=∫exp(−ijφ)f(φ)dσ. The angular term is −log 2−Σ_(j≥1)|m_j|²/j. For instance, expand log|1−t exp(i(φ−ψ))| for t<1 and let t approach 1. Bounded f, the integrable logarithmic singularity, and |1−t exp(ix)|²≥t |1−exp(ix)|² justify the limit. Thus the full deficit above the claimed bound is the nonnegative radial loss plus the circle entropy deficit ∫f log f−Σ|m_j|²/j.

## A short proof of the circle inequality

This is the circle log-HLS/Onofri calculation (compare the [sharp log-HLS discussion of Osgood–Phillips–Sarnak's circle inequality](https://www.sciencedirect.com/science/article/pii/S0022123624005068)). A coefficient argument gives the normalization and equality case directly.

For A(z)=Σ_(j≥1) a_j z^j and exp A(z)=Σ_(n≥0) b_n z^n, expand b_n by multiplicities k_j with Σ j k_j=n. The weights w_k=∏(j^(k_j) k_j!)^(-1) sum to 1 for each n, since their generating function is exp(Σ z^j/j)=1/(1−z). Weighted Cauchy–Schwarz bounds |b_n|² by the corresponding coefficient of exp(Σ j|a_j|² z^j). Sum over n and use the boundary squared norm:
```
log ∫ exp(2 Re A) dσ ≤ Σ j |a_j|².
```
Use a_j=m_j/j. Bounded f implies Σ|m_j|²<∞, hence Σ|a_j|<∞ and all boundary manipulations follow by absolute convergence and Parseval. The Gibbs variational inequality gives ∫ f log f ≥ ∫ f 2Re A − log∫exp(2Re A) ≥ Σ|m_j|²/j. In the equality case, all the coefficient inequalities are equalities. Comparing the partitions n=1+...+1 and n=n gives n a_n=a_1^n. Hence m_n=m_1^n and f is the Poisson kernel with parameter m_1 (with the corresponding Fourier sign). It has |m_1|<1 for a density. The reciprocal radius squared of the saturated profile is proportional to 1+|m_1|²−2 Re(m_1 exp(iφ)); in θ=φ/2 this is a positive-definite quadratic form on the unit direction, exactly a centered ellipse. Conversely such a half-ellipse is a determinant-one linear image of the same-area half-disk, with signs folded into the upper half-plane as needed. This preserves |det|, so it attains equality. No determinant angles or radial weights need to be equidistributed in an elongated minimizing ellipse.

## Discrete bounded-chart consequence

Take N pairwise nonparallel primitive integer directions with determinant product P_N. Suppose that after a possibly N-dependent GL₂(Z) change all representatives satisfy |v|≤C√N for some fixed C. Changes of chart and chosen signs leave P_N unchanged. Divide the new vectors by √N and take any weak subsequential limit. The empirical measures lie in a common compact set; counting all primitive lattice points in each fixed scaled test rectangle by Möbius inversion shows that every such limit has density at most 1/ζ(2). One may bound the inversion tail by O(N Σ_(d>L) d^(-2)) inside the containing disk after omitting the origin. The density bound then follows by approximation using rectangles. It does not require the empirical measure to have constant density or to fill a Jordan domain.

Use the strip count from the half-disk paper in the enclosing disk of radius C√N: the number of ordered distinct pairs of normalized determinant ≤δ is O_C(δN²+N^(3/2)). They have normalized nonzero determinants ≥1/N. For the truncated kernel max(log|det|,−L) the limit passes by continuity; the diagonal contributes only −L/N. The discarded distinct-pair tail is O_C(e^(−L)+log(N)/√N), integrating the strip bound up to log N. Thus along every weak-convergent subsequence the normalized off-diagonal log energy converges to the continuous pair energy. With D=1/ζ(2) we obtain
```
liminf [(2/N²) log P_N − log N] ≥ log(π/6)−1.
```
The term from normalizing N(N−1) pairs rather than N² is −log(N)/N and vanishes. The half-disk attains the bound, as does any fixed centered half-ellipse sampled at full primitive density, by the same strip and weak convergence argument. If a bounded-chart subsequence attains the constant, every further weak limit on it is the saturated uniform law on some centered half-ellipse. Additionally, the lower bound survives discarding o(N/log N) points before finding a bounded chart: discarded factors are integers at least 1, and replacing N by the retained size in the leading N² log N expression changes the normalized constant by o(1).

This separates two open possibilities for the unrestricted problem: either the minimizers admit sufficiently good bounded charts after deleting a negligible exceptional set, or a sequence beating this coefficient must genuinely escape all such charts. The continuum result alone gives no theorem about that escape question.
