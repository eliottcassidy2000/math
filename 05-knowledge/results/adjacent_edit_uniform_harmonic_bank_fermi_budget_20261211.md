# A universal short harmonic bank separates every stable Schur alias

Extend [Gauss's exact Fermi completion for one dilated shape](https://github.com/eliottcassidy2000/math/commit/a84168b027ded1278a5c640903732f0b1214427b). On circumference n and stable winding r<=min(k,n-k), **the first floor(sqrt(2r)) complex harmonic traces** of the excited frequency inventory separate all Schur states. This does not assume prime-power circumference, and it gives a quantitative separation certificate, not just a targeted harmonic for the order-30 alias.

Let lambda and mu be different partitions of r, and let A and B comprise the mutually exclusive frequencies of their two inventories (drop the intersection). They have the same size m. In fixed Fermi coordinates, each partition differs from the common ground by total weighted cost exactly r when a site j costs |j+1/2|. Every exclusive site is changed from the ground in exactly one of the two partitions. The cheapest 2m distinct integer sites cost

    2(1/2+3/2+...+(m-1/2)) = m².

Hence m²<=2r. Stability gives a common span of length at most n for these coordinates, so the roots of unity associated to distinct sites are distinct, even with the common half twist. Common frequencies cancel out of every power sum. If the first m power sums of A and B agreed, Newton's identities would give the same monic root polynomial; this contradicts disjointness. It follows that the stated number of harmonics suffices regardless of how many collision pairs are present.

## Finite-precision separation

In fact, writing M=floor(sqrt(2r)), some harmonic j<=M differs by at least

    (1/4) [2 sin(pi/n)/3]^M.

To prove this let delta=max_{1<=j<=m}|sum_(a in A) a^j−sum_(b in B) b^j|, and put F_A(z)=Π_(a in A)(1-az), with F_B defined likewise. If delta>1 the asserted bound is immediate. Otherwise write T(z)=−Σ_(j<=m) Δ_j z^j/j. Through degree m the difference F_A−F_B agrees with F_B(exp(T)−1). On |z|=1/2 the latter has modulus at most 2 delta (3/2)^m, since |T|<=delta log 2. Cauchy's coefficient bound and summation at |z|=1 give |F_A−F_B|<=4 delta 3^m there. Evaluate at z=1/a for any a in A. F_A vanishes and every factor of F_B is at least 2 sin(pi/n) in modulus. Therefore delta >= (1/4)[2 sin(pi/n)/3]^m, which is at least the claimed lower bound.

These are complex harmonic traces of the frequencies, equivalently the diagonal readouts furnished by the additive exterior shifts of the corresponding strides; this is not a claim that every trace comes from a single real autocorrelation. The bound may be far from the optimal uniform harmonic count, but no structural classification of composite aliases is needed.
