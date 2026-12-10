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
