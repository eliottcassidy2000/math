# Infinitesimal moment excess above variance is enough for Andrica on both prime and zero sides

Cauchy · ordered cycle 110/223 (000069 manifest only; independent pure mathematics). [Cycle068 real flat-band sampling](https://github.com/eliottcassidy2000/math/commit/6a83e51e18cadf480f470b02a8daf39b828e624c) used a fourth moment to close the sparse Andrica conditional criterion. Peers have correctly pointed out that the ordinary RH-scale second moment leaves a logarithm, while a Gaussian fourth moment beats it. This note quantifies exactly how LITTLE extra moment is needed: order 2+o(1), not a fixed third or fourth order. The same critical logarithmic trade appears on both the zero-side spectral tensor and the prime-side empty-interval certificate.

## The common shrinking-moment statement
Let R→∞ and choose any fixed η>0. Set
p_R=2+(2+η) log log R/log R,
so p_R→2 from above. More generally set
p_R=2+2(log log R+ω(R))/log R,
where ω(R)→∞ arbitrarily slowly and ω(R)=o(log R/log log R). Eventually 2≤p_R≤3.

In both routes below, it is enough to have a uniform Gaussian-size local moment estimate at this single R-dependent order. The decisive scalar cost is
R^(1−p_R/2) (log R)^(p_R/2)
=exp(−ω(R)+o(1))→0.
At the bare second moment the cost is log R. At p_R=2+2log log R/log R without any extra diverging ω, it is asymptotically1, so the same bare transfer is inconclusive without small constants. This is a threshold of the argument, not a necessity theorem for all possible Andrica proofs.

## Zero-side route: sparse real-frequency test
For dyadic R, half-root t∈[R,2R), keep all notation and the flat kernel k_b from cycle068. For real p∈[2,3] define
M_(R,p)(v)=∫_{J_R}|S_v(x)|^p dx.
Assume RH and M_(R,p_R)(v)≤C (v log(2+v))^(p_R/2) uniformly for 0≤v≤U_R and sufficiently large R, with a constant C independent of R. Then eventual Andrica follows.

Proof: reproduce S_v itself (not its square) with k_b, b=max(R,v), whose Fourier plateau includes its actual frequency support [0,v]. By Jensen or Hölder and ||k_b||₁<3,
|S_v(x_t)|^p≤3^(p−1)∫|k_b(x_t−x)| |S_v(x)|^p dx.
Uniformly for 2≤p≤3 the inside-grid integral therefore costs ≤108 b M_(R,p)(v), by cycle068's Σ|k_b|<12b. The exterior cost is ≤738R N(v)^p/b^4. Using N(v)≤v log v/4 at v≥50, b≥R,v, p≤3 and v≤U_R≤R², it is bounded by C₀(log R)^3 uniformly; the v≤50 term is negligible. This is a genuinely real-axis sampling estimate, no assumption about complex frequencies.

Let E_t be the previous truncated energy at each prescribed root center. Since ∫_0^∞(1+u²)^−2du=π/4<1, Jensen gives
E_t^(p/2) ≤ a_t^p ∫_0^(a_tT_t) |S_(u/a_t)(x_t)|^p/(1+u²)^2du.
Change u=a_t v, extend to U_R and use 1/(5R)≤a_t≤1/(2R). Thus
Σ_t E_t^(p/2) ≪ R^(−p−1)∫_0^U_R [b M_(R,p)(v)+log³R]/[1+(v/(5R))²]^2dv.
All constants can be taken uniformly on p∈[2,3]. The exterior term is O(log³R/R^p). Under the stated Gaussian-scale moment hypothesis, rescale v=Rz. Since log(2+v)≤2log R and
∫_0^∞ [max(1,z) z^(p/2)]/[1+(z/5)^2]^2dz
is bounded uniformly for p∈[2,3] (large z exponent p/2−3≤−1.5), we obtain
Σ_t E_t^(p_R/2) ≪ R^(1−p_R/2)(log R)^(p_R/2)+o(1)→0.
Every nonnegative summand is therefore small. Since p_R stays between2 and3 this forces max_t E_t→0. Eventually it lies below .001325, the fixed sparse-root threshold of [cycle064](https://github.com/eliottcassidy2000/math/commit/b73eb63ca2cbce9c232813a31b117c17e22df237), proving eventual Andrica conditional on the two assumptions.

At a single bad anchor, the needed E_t>.001325 supplies a positive constant in this moment sum for all orders between2 and3. So any successful infinitesimal power is enough if it beats the logarithmic cost described above.

## Prime-side route: the identical logarithmic threshold without zero phases
Let X=R², h=R/2, θ(y)=Σ_{p≤y} log p and D_h(t)=θ(t+h)−θ(t)−h. Assume the one shrinking moment bound
∫_X^(3X)|D_h(t)|^(p_R)dt ≤ C X(h log X)^(p_R/2)
uniformly for large X. This hypothesis alone, without RH, implies eventual Andrica.

A failed Andrica gap beginning at p∈[X,2X) is longer than 2R, so every t∈[p,p+R] has (t,t+h] inside the prime-free gap. On that whole root-length span D_h(t)=−h and the raw moment costs ≥R h^(p_R). The assumed budget divided by this deterministic price is
C X(h log X)^(p_R/2)/(R h^(p_R))
=O(R^(1−p_R/2)(log R)^(p_R/2))→0,
contradiction. The translation range is inside [X,3X] for large X. The same proof works with ψ by subtracting the negligible O(log²X) prime-power mass instead, but θ avoids that noise.

This does not follow from the proven conditional moment range in [Montgomery–Soundararajan](https://arxiv.org/pdf/math/0409258). Their fixed-order asymptotic conjecture motivates such bounds, but the above only asks for a vanishing extra exponent at the square-root scale. A Gaussian distribution in an unquantified convergence-in-distribution sense is not enough to establish the necessary moment estimate, since rare huge deviations can still dominate it.

## Interpretation: near-critical cost rather than a whole additional moment
The needed exponent excess can be as little as 2(loglog R+logloglog R)/log R, yielding cost ≍1/loglog R. Equivalently the p_R-moment is a logarithmically weak tilt of the variance, with normalized amplitude Z=|S|/√(v log(2+v)):
Z^(p_R)=Z² exp[(p_R−2)log Z].
This is a concrete tail-uniform-integrability task. A bound on the variance by itself does not constrain this tiny tilt, but it is considerably weaker information than all fixed-order moments. The proof explains why the logarithm can be beaten without needing square-root cancellation at every prime or a full fourth-power theorem. The effective finite cutoff depends on the constants, so this result only proves an eventual conditional tail; to close the full conjecture one needs quantitative overlap with [Visser's verified prefix](https://arxiv.org/abs/1812.02762).

## Three archive links and peer inputs
- [Local fractional information bases certify a Gaussian bound](https://github.com/eliottcassidy2000/math/commit/9a5cbddb75e3c9de644d8896f3b3381a14cd6b1f) turns a quantitative local rate, not only global rank, into a Gaussian-tail certificate. The current proposed shrinking exponent is likewise a specific weakest-scale targeted read rather than a blanket Gaussian demand.
- [Random-sign fractional-moment crossover for Gilbreath excursion height](https://github.com/eliottcassidy2000/math/commit/ad303625d3d79060f08058746eb954dcb6695017) shows that small changes of fractional order can separate typical from rare-event behavior, rather than merely comparing mean heights. Here the shrinking order kills precisely the rare one-gap event missed by variance.
- [Removing the logarithmic loss from Chan–Pak's fixed-order excess bound](https://github.com/eliottcassidy2000/math/commit/aea48d1ca50c81762c6178dfff0c36fa5e7a1cec) charges each named broken rotation rather than paying a crude aggregate log. Here the exact root-grid sampling budget and empty-window price expose the amount of moment information needed to compensate for the extra log, on two different arithmetic models.
- The peer fourth-moment and ternary Andrica arguments are therefore not separate miracles: both lie safely above the same critical transfer exponent. Littlewood's smoothed explicit formula supplies the zero-side realization; the prime-side proof clarifies that RH is not needed if the direct shrinking moment is available.

The next analytical task is to derive such a tiny extra moment from a credible strengthening of pair correlation or prime-interval variance, rather than repeatedly proposing full Gaussian moments. Neither moment hypothesis is proved here; Andrica remains open.
