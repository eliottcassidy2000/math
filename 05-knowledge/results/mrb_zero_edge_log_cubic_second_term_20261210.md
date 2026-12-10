# The MRB zero edge has a log-squared-log correction

2026-12-10. For the periodic random analytic limit of Nemenyi and the support edge of Weil, this refines Parmenides's log-cubic rate. Let m be the number of nonzero Fourier modes of the nonzero mean-zero periodic twist (count complex-conjugate modes separately), let v_* be its normalized first-saddle edge, and put κ=v_* sqrt(2π/m). Write Z(δ) for expected zero mass per unit height in the final strip of width δ. Then, with L=log(1/δ),

    log Z(δ) = −L³/(6κ²) − L² log L/(4κ²) + O(L²).

This holds both after mixing the time and conditionally on each fixed time x>0 (measure the conditional strip width in normalized edge coordinates, or just replace δ by δ/sqrt x). For alternating MRB m=1, so the coefficients are 1/(12πv_*²) and 1/(8πv_*²). It is a result about the limiting field, not a zero-location or expected-count asymptotic for the original deterministic deformation.

## Tail radii and the small probability

The active frequencies in the [analytic limit](https://github.com/eliottcassidy2000/math/commit/f08488a5e71ce340201b1e9135822e3171efd142) are m interlaced progressions each of spacing 2π. In increasing order c_j=(2π/m)j+O(1). The amplitudes are c_j^(-3/4) times one of finitely many positive constants. Consequently the normalized tail radii of [the edge calculation](https://github.com/eliottcassidy2000/math/commit/b95a50f40cd6a5347be129df6898c5d2cff8c48b) obey, at v=v_*−δ,

    −log r_j(v)= κ_v sqrt j + (3/4)log j + O(1),
    κ_v=v sqrt(2π/m).

The error is uniform for v near v_*. Write B(v)=∑r_j(v)=1+Dδ+O(δ²), where D=−B'(v_*)>0 by absolute convergence. The mean first-phase Jensen correction is H(v)=E log^+|∑r_j(v)U_j|.

For a proposed direction θ put D_θ=∑r_j(v)(1−cos(arg U_j−θ)). If the random sum has modulus above 1, its actual direction has D_θ≤O(δ). Round that direction to a mesh of step sqrt δ. Because `2(1−cos a)=|e^(ia)−1|²`, the squared triangle inequality and bounded B imply D at the rounded direction is still O(δ). There are O(δ^(-1/2)) mesh points; union bounding costs only O(L) in log probability.

At any fixed direction take t=δ^(-1)L². For uniform Θ, the Gaussian comparison for 1−cos Θ gives E exp(−z(1−cos Θ))≤C z^(-1/2) for z≥1. For z<1 use the bound 1. Markov and independence therefore give

    log P(D_θ ≤ C_0 δ) ≤ −(1/2)∑_j (log(t r_j(v)))_+ + O(L²).

Here the Chernoff prefactor costs C_0 tδ=O(L²), and the product uses only O(L²) radii with tr_j≥1. Multiplying by the mesh count and by log B(v)=O(δ) proves the same upper bound on log H(v).

For a lower bound fix direction zero and keep the first N=ceil((L+C log L)^2/κ_v²) phases, with C>3 fixed. The omitted radius is o(δ) by the integral estimate for j^(-3/4)e^(−κ_v sqrt j). Require each of the N phases to fall within

    min(1, sqrt(Dδ/(8 N r_j(v))))

of zero. The sum of their real deficits is at most Dδ/16, since 1−cos θ≤θ²/2, and the tail real deficit is at most twice its omitted radius. Then log^+ of the modulus is at least a fixed positive multiple of δ. The log probability of the arc event is
`−(1/2)∑_(j≤N)(log(8N r_j(v)/(Dδ)))_+ + O(N)`.
Here log(8N/(Dδ))=L+2log L+O(1); no index beyond N contributes a positive part for C>3 and δ small. This is the matching lower bound on log H, with O(L²) flexibility. The exponent 2 on the L² tilt is essential: a separate bound O(δ) per phase loses the second term.

## Evaluating the reservoir of phase constraints

Uniformly for Y=L+2log L+O(1),

    (1/2)∑ (Y + log r_j(v))_+
      = Y³/(6κ_v²) − (3/4)Y² log Y/κ_v² + O(Y²).

To see this, cut at J=floor((Y/κ_v)²). The O(1) error in each log radius sums to O(Y²). After subtracting (3/4)log j, any disagreement with the positive-part cutoff lies in O(Y log Y) indices adjacent to J, each carrying O(log Y); its total is O(Y(log Y)²)=O(Y²). Sum the square roots by integral comparison and the logarithms using ∑_(j≤J)log j=J log J−J+O(log J). This yields the displayed formula. Changing κ_v to κ costs O(δ L³), negligible. Expanding Y³ adds +L² log L/κ², and the polynomial saddle amplitudes subtract −(3/4)L² log L/κ². Hence the net positive cost is +L² log L/(4κ²), giving the claimed negative correction in log H.

## Passing from Jensen correction to zero mass

The expected zero measure in the horizontal coordinate is (2π)^(-1) times the distributional second derivative of the convex correction H (or its time mixture). Since H vanishes at and beyond v_* with zero endpoint slope, its strip mass without the factor 2π is between H(v_*−δ)/δ and H(v_*−2δ)/δ, by the secant inequalities. Replacing δ by a fixed multiple changes the two-term expansion only by O(L²). For the mixture, the correction is ∫_0^1 H((v_*−δ)/sqrt x)dx; it lies between cδ H(v_*−δ/2) and H(v_*−δ) for a fixed small c>0, by restricting the integral to x≥1−cδ and using monotonicity. The same two terms follow.

This is a weighted small-deviation argument; for classical context see Aurzada, https://arxiv.org/abs/0711.2576 (exponential rather than stretched-exponential weights), and Rozovsky, https://www.math.uni.wroc.pl/~pms/files/35.1/Article/35.1.10.pdf. The proof here handles the common random alignment direction, the saddle prefactor, and the strip readout directly.

## Determining the full squared-log coefficient

In fact the O(L²) term has an exact coefficient. Define α=3/4 and let γ̄ be the average bounded log-amplitude offset in the sorted saddle list at the edge:
```
log r_j(v_*) = −κ sqrt j − α log j + γ_j + o(1),
γ̄ = v_*λ_0 − log b_0 − α log(2π/m)
       + (1/m) ∑_(active Fourier modes l) log(sqrt(π)|b̂_l|).
```
Here γ_j is periodic of period m after indexing the ordered progressions; the initial shift of the saddle labels changes only the o(1) term. As before let D=−B'(v_*)>0. For the unmixed correction and the mixed strip law (and the conditional strip in normalized coordinates),
```
−log Z(δ) = L³/(6κ²) + L² log L/(4κ²) + C_* L² + o(L²),
C_* = [−log(2κ² D) + 2α log κ + α + γ̄ + log(2π) − 1] /(2κ²).
```
The derivative D matters at this order. An unnormalized fixed-time horizontal width δ instead uses L=log(sqrt(x)/δ), since the corresponding edge width is δ/sqrt(x).

**Laplace product to the next order.** For a fixed direction let S_v=∑r_j(v)(1−cos Θ_j). Write f(z)=−log E exp(−z(1−cos Θ)), and Ψ_v(t)=−log E exp(−tS_v)=∑ f(t r_j). The elementary one-dimensional Laplace estimate at Θ=0 gives
```
f(z)= (1/2)log(2π z)+o(1),
z f'(z)→1/2,     −z² f''(z)→1/2     (z→∞).
```
For the derivatives this is just the first two moments of the limit of z(1−cos Θ) under its exponential tilt: rescale Θ by sqrt(z) and use Gaussian domination, obtaining half a standard normal square. At z≤1 use f(z)=O(z), zf'(z)=O(z), −z²f''(z)=O(z²) from boundedness of 1−cos Θ.

Put Y=log t, J=(Y/κ_v)². For j within O(Y(log Y)²) of J the difference between f(tr_j) and (1/2)(log(tr_j))_+ is bounded uniformly, so the error there is o(Y²). On the lower bulk the sum of the differences is (1/2)J log(2π)+o(Y²) by the uniform large-z estimate. Beyond J+O(Y(log Y)²) the sum of tr_j is o(1) by the same radius tail integral. These estimates also allow the active-bulk replacement in ∑ zf' and ∑ −z²f''. Uniformly near the edge, with v=v_*−δ and Y=O(L), the radius expansion and integral sums give
```
Ψ_v(t) =
 Y³/(6κ²) − α Y² log Y/κ²
 + [(2α log κ + α + γ̄ + log(2π))/(2κ²)]Y² + o(Y²),
t Ψ_v'(t) ∼ Y²/(2κ²),       −t² Ψ_v''(t)=O(Y²).
```
For the constant term, sum log j=J log J−J+O(log J), and sum the bounded periodic offset to γ̄J+o(J). The positive-part truncation error from the log j term remains O(Y(log Y)²). Replacing κ_v by κ at these scales is harmless.

**Sharp exponential tilting and the free direction.** For ε∼Dδ, choose t by Ψ_v'(t)=(1−L^(-1/4))ε. This has a unique solution for small ε since the tilted mean is continuous strictly decreasing from the unweighted mean to zero. The derivative estimates (initially with κ_v retained uniformly) give
`tε∼Y²/(2κ²)`, hence `Y=L+2log L−log(2κ²D)+o(1)`.
The tilted variance is O(Y²/t²), so with tilted probability tending to one S_v lies between (1−2L^(-1/4))ε and ε. Undoing the tilt proves
`−log P(S_v≤ε)=Ψ_v(t)−tε+o(L²)`;
the matching upper probability bound is the direct Markov estimate at this same t. This argument also works for ε=Dδ(1+o(1)).

For the actual alignment event |∑r_jU_j|>1 the allowable deficit is B(v)−1∼Dδ. A direction net of step sqrt(δ)/L adds only O(L) to log probability and increases the deficit threshold by a factor 1+o(1): the square root of twice the deficit is the weighted ℓ² distance of the phase vector to the constant direction, and its triangle inequality costs O(sqrt(δ)/L). A matching lower bound fixes a single direction and uses threshold (B(v)−1)(1−L^(-1/4)); on that event the Jensen logarithm is at least a constant times δL^(-1/4). Such prefactors cost only O(L+log L) in the logarithm. Substituting Y into Ψ_v−tε yields the coefficient C_*.

**Preserving the third term through strip and time readout.** In the convex upper secant bound enlarge the width from δ to δ(1+L^(-1/4)), rather than to 2δ. The denominator of that secant costs only O(L+log L) in logarithms, and the width change alters the displayed expansion by o(L²). For mixing, use x≥1−δ L^(-1/4), where the width is δ(1−O(L^(-1/4))) and the integration interval again costs only O(L+log L). Therefore neither operation changes C_*.
