# Erdős #25 fixed-law rare-jump path measure, beyond the covariance kernel

This extends [Hardy's exact named thinning covariance](https://github.com/eliottcassidy2000/math/blob/19e51267cc198651300af65aeeb4a8b9cf035b2f/research/hardy-erdos25-named-thinning-transform-and-exact-cross-retention-covariance.md). It uses the fixed joint-law model of [Heraclitus](https://github.com/eliottcassidy2000/math/blob/4c99ca15a454098d0a46ee34e53746b61124ea91/research/heraclitus-erdos25-full-quenched-defect-random-survivor-formula.md); no new assertion of arithmetic realizability.

Let d=V−W on the finite-W carrier C. Assume m=∫_C d dν<∞ and a_q=∫_(C,q∈H)d dν satisfy Σ a_q²<∞, but do not assume Σ a_q<∞. With the same independent uniform marks U_q for every p, write

    G_p = ∫_C [1−(1−p)^d]/p · 1[U_q>p for all q∈H] dν,
    G_0 = m.

The function p↦G_p is nonincreasing, right-continuous and tends to m almost surely (finite H and integrable d). Fix T>0, ε tending to zero with εT<1, and X_ε(t)=m−G_(εt) for 0≤t≤T.

## Exact rare-jump measure

For every bounded continuous test Φ on D([0,T]) in the Skorokhod J1 topology that vanishes on a sup-norm neighborhood of zero,

    lim_(ε↓0) ε^(-1) E Φ(X_ε)
      = Σ_q ∫_0^T Φ(a_q 1[t≥u]) du.

Only finitely many summands are nonzero, since a_q→0. The limiting measure is supported on *one named jump*, not on Gaussian paths. In particular for any z>0 not equal to an a_q,

    lim_(p↓0) P(m−G_p>z)/p = #{q:a_q>z}.

At thresholds coinciding with jump masses one cannot generally substitute a strict indicator in the limit, because the deterministic response drift or suppressed carrier can move the jump value across the threshold. The measure formula avoids that ambiguity.

### Proof

Condition on the first N marks. Remove them from the survivor product but keep their realized survivor restriction for the carrier. At the terminal time T the conditional tail variance is at most εT Σ_(q>N) a_q². Indeed changing the qth independent Bernoulli retention indicator changes the response by at most a_q, even under an arbitrary conditioned prefix; the Efron–Stein resampling estimate charges (εT)(1−εT)a_q². For countably many marks use L² convergence of finite truncations, since 0≤G≤m. The same bound holds for the loss X.

There are three prefix events.

1. No retained prefix mark: conditional mean loss at T tends to zero by dominated convergence. If Φ vanishes when sup loss<η, monotonicity reduces nonzero Φ to loss at T≥η. For sufficiently small ε the conditional mean is <η/2. Chebyshev gives a contribution bounded by 4 T ||Φ||∞ Σ_(q>N)a_q²/η² after dividing by ε.
2. Exactly one retained prefix q: probability εT(1−εT)^(N−1). Its rescaled mark time u is uniform on [0,T], independent of the remaining marks. Couple u identically for all ε. Conditional on this event the path differs from its single jump a_q 1[t≥u] by at most the deterministic response loss m−∫[1−(1−εT)^d]/(εT) plus the loss of d-mass to retained tail marks by εT. Both tend to zero, deterministically for the first and in mean for the second by dominated convergence (the original hit set is finite on C). The estimate holds uniformly in t, since these two errors increase with t. Thus bounded continuity gives the displayed single-jump term.
3. Two or more retained prefix marks: probability O_N(ε²), negligible at scale ε.

Sum the first N terms then let N→∞; the tail error tends to zero. For the strict scalar tail use continuous sandwich tests at z away from the finitely many nearby jump masses. This proves the claim.

## A degenerate central-limit scale with nonzero variance coefficient

At each fixed t>0,

    (G_(εt)−E G_(εt))/sqrt(ε) → 0 in probability,

and the same holds jointly for finitely many t, even though the covariance divided by ε tends to min(t,s) Σ a_q² (Hardy's result). To prove it, condition on the first N marks. Their effect on the conditional mean relative to the unconditioned mean is O_N(ε) whenever none is retained: couple their indicators to zero and integrate the change bound εt Σ_(q≤N) a_q. The complementary event has probability O_N(ε). The conditional tail variance divided by ε is bounded by t Σ_(q>N)a_q². Chebyshev, followed by N→∞, gives convergence in probability. Finite-dimensional extension is a union bound. No conclusion about an uncentered sqrt(ε) scale is claimed when the mean carrier loss is larger.

Thus the min-kernel is a second moment of rare one-mark jumps; it is not a nondegenerate Brownian weak limit. The same limiting rare path measure gives ∫ jump(t) jump(s) du = min(t,s) a_q², explaining the covariance structure without Gaussianization. The arithmetic half-pressure identity would force all these excess marks to vanish for every genuine joint law.

## Three historical connections

- [March S89c NUD unit-ascent Poisson heuristic](https://github.com/eliottcassidy2000/math/commit/f5b59c8856e29a7b602b30239f0c26661f07cd65): counting rare local events motivates separating single from double visits. Here the limit is a rescaled rare-event intensity, NOT a Poisson approximation of the whole process. The earlier Poisson argument was explicitly heuristic.
- [December MRB first exit, occupation and span](https://github.com/eliottcassidy2000/math/commit/1372d5f9b8eb6a05d82031af2c624cdb460df763): different path functionals can be read from a common process tangent; here the jump measure determines all test functionals away from zero, whereas covariance alone cannot distinguish jump and diffusion laws. Unlike MRB's Brownian tangent this process has a one-jump tangent intensity.
- [September Collatz family-27 martingale rise law](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1): a rare excursion probability differs from its mean-height shadow, and the stochastic model must not be confused with all integer orbits. Here the same distinction is literal between rare quenched excursions and a second-moment proxy.

The law is fixed; the moving-maximizer curvature and the genuine arithmetic pressure problem remain separate.
