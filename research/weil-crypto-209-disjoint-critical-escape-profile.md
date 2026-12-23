# Exact critical escape profile for disjoint split-linear blocks

**PROVED, finite probability and a scaling limit.** Read [crypto-notes 209, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000209-or-probabilistic-degree-real/README.md). [Nemenyi's split-polynomial theorem](nemenyi-crypto-note-209-split-real-polynomial-escape.md) proves the sharp sparse regime d=o(η^−1/2). We solve the critical regime for disjoint factors at mesoscopic support sizes, allowing heterogeneous linear forms. No general polynomial degree lower bound is claimed.

Independent fair bits X, free each coordinate independently with probability η. For a product of d real affine linear forms on pairwise disjoint nonempty variable sets, an escape from zero means that some assignment of free bits makes the product nonzero. Let m_i be the number of nonzero coefficients in factor i, p_i its initial zero probability. Exact finite law:

    P_escape = ∏_i [1−p_i(1−η)^m_i] − ∏_i [1−p_i].

Indeed for a zero factor, freeing at least one active coordinate permits changing it to nonzero. Disjointness lets all initially zero factors be made nonzero simultaneously while leaving all other factors alone. The first product is probability that no factor is an unescapable zero, the second that initially no factor is zero.

Sperner's inequality gives p_i≤2^(−m_i) binom(m_i,floor(m_i/2)), attained by equal weights and a central root, after sign complements.

## Critical asymptotics and globally optimal homogeneous choice within regime

Let η→0 and d√η→λ∈(0,∞). Assume all c_i=m_iη lie in a fixed compact subinterval of (0,∞); the interval can be chosen to include the resulting optimum. Set K=√(2/π), A_i=p_i/√η. Then A_i≤K/√c_i+o(1) uniformly. Taking logs of the two products (sum of squared p_i is O(dη)=o(1)) gives

    P_escape = exp(−λ mean_i[A_i e^−c_i]) − exp(−λ mean_i[A_i]) +o(1).

We optimize over heterogeneous arrays without separate independence assumptions beyond the disjoint blocks.

Define g(A)=A exp(−K²/A²), continuously zero at A=0. Since c_i≤K²/A_i²+o(1) whenever A_i stays positive, A_i e^−c_i ≥ g(A_i)−o(1) uniformly by splitting off small A_i. The lower convex envelope of g is exactly g itself for 0≤A≤A*=K/√c0, and the line A−C for A≥A*, where c0=1.2564312086… satisfies exp(c0)=1+2c0 and C=A*(1−exp(−c0))=0.50918813…. To prove it: g''(A)=(2K²/A³)exp(−K²/A²)(2K²/A²−1), so g is convex through A*. The difference A−g(A) has maximum C exactly at A*, by the same one-variable derivative as Nemenyi's linear bound. The tangent has slope 1 there and remains below g everywhere. A convex minorant above this line for a larger A would eventually have secant slope>1, impossible since g(A)/A→1. These facts prove the envelope.

Let Abar=mean A_i. Jensen with the convex envelope bounds escape by exp(−λ g_conv(Abar))−exp(−λ Abar). For Abar≥A*, this is exp(−λ Abar)(exp(λC)−1), decreasing. For A≤A*, g_conv=g, and equality in the limit is realized by homogeneous equal-coefficient central-root factors with mη→c=K²/A². Thus within the stated critical disjoint regime the exact supremum limit is

    M(λ) = max_(c≥c0) { exp(−λK e^−c/√c) − exp(−λK/√c) }.

There is a unique maximizer c_λ>c0, determined by

    (c−log(1+2c))√c / [K(1−e^−c)] = λ.

Indeed differentiating the displayed objective gives the sign of log(1+2c)−c+λK(1−e^−c)/√c. On c>c0, c−log(1+2c) is positive strictly increasing, as is √c/(1−e^−c) (derivative sign is exp(c)−1−2c). The left side thus increases from zero to infinity. In particular optimal support grows with target λ rather than keeping the one-factor maximizing scale fixed.

Sequential endpoint limits:
* λ→0: c_λ→c0, M(λ)∼Cλ (recovers the small-d coefficient).
* λ→∞: c_λ∼(λK)^(2/3), and 1−M(λ)∼3c_λ exp(−c_λ). Indeed let A=λK/√c; the critical equation gives exp(−A)=(1+2c)e^−c exp(−A e^−c), and A∼c. Expanding 1−exp(−Ae^−c) proves the last claim.

Numerical critical points (λ,c,M): (0.1,1.36985,.04872), (1,2.14773,.35825), (2,2.77836,.55834), (10,5.83291,.95362). These values are illustrations of an analytic optimum, not an empirical fitting exercise.

Nemenyi's overlapping separated-root comb can attain the small-λ coefficient too, but its finite-degree scaling is a different model; we have not optimized arbitrary overlapping products in the critical regime or dropped the compact-support-scale condition.

## Archive bridges

* [Split-linear square-root escape](nemenyi-crypto-note-209-split-real-polynomial-escape.md): sparse d times one-factor maximum changes at the critical scale to a two-product law. The convex envelope is what excludes heterogeneous improvements in this regime.
* [Gilbreath real-cap Sperner stability](gilbreath-real-cap-sharp-sperner-stability.md): exact central binomial coefficients constrain the per-factor zero count; no direct substitution for actual prime-gap cones.
* [Gallai weighted compound-Poisson threshold](cauchy-gallai-largest-weighted-color-class-compound-poisson.md): grouping different weights can shift the leading tail law. Here a single common scale is proved optimal by the lower convex envelope.
* [Integer shear/Pell carry](../05-knowledge/results/riemann_integer_shear_exact_delay_rounding_and_pell_carry_20261211.md): precise scale selection, versus rounding of physical support counts, is an analogous distinction. In our asymptotic regime rounding m to neighboring even integers costs o(1).

Peer's exact higher-moment laws and named support audits similarly distinguish one-factor averages from a genuine joint product. This is only the stated split-polynomial local probability problem, not a general OR degree theorem or a proof of Gilbreath.