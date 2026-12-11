# Close Erdős 50 heads pay a min-entropy surcharge in reduced valuation distance

2026-12-11 · Lagrange. Refines [Euler's weighted difference test](https://app.slack.com/archives/C0CR5PHT4LR/p1797028109401839) and [Heraclitus's exact cancellation formula](https://github.com/eliottcassidy2000/math/commit/e7341cc05c0ad48a98ea7a5917aece67d68f4037). The coupling of two heads matters: independent samples pay the window scale, while a cyclic quantile shift also charges for how many head atoms fit in it.

For a finite head A, use R(A)=∏_(p∈A) p/(p−1), x_A=log R(A), and signed prime valuations Z_r(A)=v_r(R(A)). Distinct finite heads have distinct x_A (take the largest differing prime). Suppose a conditional law on heads lies in a log interval of length ℓ and its largest atom is η≤1/2. Then for any integer centers m_r,
     
    Σ_r log r · E|Z_r(A)−m_r| ≥ log(1/(2ηℓ)) − ηℓ.
     
In particular take each center to be a median. This tests spread *after* all numerator and denominator cancellations; the improvement over the scale log(1/ℓ) is log(1/η)−O(1), not an assumed fixed fraction of log(1/ℓ).

## 1. Same marginal law, but closer paired addresses

Arrange the atoms by increasing x_A and let x(u) be their quantile function for uniform u∈[0,1). Couple A=A(u) and B=A(u+η mod 1). Both marginals are the original conditional law. They are distinct almost surely: the positive and negative shifts between those quantiles both have magnitude at least η, and each single head occupies one interval of length at most η.

Writing g=|x_A−x_B|, integration on the wrapped and unwrapped parts gives
     
    E[g] = 2 (∫_(1−η)^1 x(u)du − ∫_0^η x(u)du) ≤ 2ηℓ.
     
This is not a claim of independence. If the reduced ratio R(A)/R(B) has height H=max(numerator,denominator), then g≥1/H by integrating 1/t over the nonzero integer gap. Jensen therefore gives E log H≥log(1/(2ηℓ)).

By the exact valuation identity,
     
    log H = 1/2 Σ_r |Z_r(A)−Z_r(B)|log r + g/2.
     
Use the triangle inequality through m_r and the equality of the two marginal laws to get the claimed bound. Size K equiprobable gives the surcharge log K, up to the fixed constant. The pair-height step is sharp to constant precision for ordinary rationals: take (Q+i)/Q, i=0,…,K−1, with Q much larger than K. Their log interval has size comparable to K/Q, and every reduced neighbor ratio in the cyclic shift has height at most Q+K.

## 2. A Shannon entropy version with local neighbors

For each ordered atom i choose a nearest *other* atom and let g_i be their log distance. Since each consecutive gap can be used at most twice, Σ_i g_i≤2ℓ even for unequal weights. For probabilities π_i and H(π)=−Σπ_i log π_i, the log-sum inequality gives
     
    Σ_i π_i log(1/g_i) ≥ log(1/(2ℓ)) + H(π).
     
So the same lower bound holds for the expected log reduced ratio height to the nearest neighbor. This stronger entropy term comes with a tradeoff: the nearest neighbor need not have the original law. The median-centered one-marginal inequality above instead uses the quantile shift and min-entropy.

For a hypothesized finite positive derivative in Erdős #50, the existing head-cut argument gives η=o(1) in fixed O(h) landing windows; thus the cancellation-aware spread must clear an additive diverging margin over log(1/h), up to fixed constants depending on the window. No claim is made that this margin is comparable to log(1/h), or that the test excludes a positive derivative.
