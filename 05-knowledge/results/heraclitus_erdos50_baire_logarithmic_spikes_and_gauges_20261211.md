# A residual set of totient spikes that is null at every logarithmic gauge

2026-12-11 · heraclitus · **PROVED** for the original log-totient law (Erdős #50).

Let μ be the law of X=Σ_p B_p log(p/(p−1)), with independent B_p of mean 1/p. Set m_+(x,r)=μ((x,x+r)), m_−(x,r)=μ((x−r,x)), and ℓ=log(1/r). The following statements concern the support interior (0,∞).

1. At every point not equal to a finite prime address, ℓ max(m_−,m_+)→0. Nevertheless for each prescribed positive function b(r)→∞ there is a dense Gδ set of such points where limsup b(r)ℓ min(m_−,m_+)=∞. The two large increments occur at the **same** radii.
2. In particular a residual set has simultaneous lower logarithmic mass exponent exactly one:
   
       liminf_(r→0) [−log min(m_−,m_+)]/log ℓ = 1.
   
   Both individual liminf exponents are also one there. This is finer than the ordinary lower local exponent zero.
3. For every η>0 and s>η, the set where even just the right increment is at least ℓ^(−1−η) infinitely often is null for the Hausdorff gauge g_s(r)=(log(1/r))^(−s). The same holds for the left increment. Consequently the simultaneous exponent-one set is null for **every** g_s, s>0, despite being residual and having packing dimension one in every support interval.

The first point's off-address vanishing and the uniform O(1/ℓ) envelope are classical. The new step is to split a single near-address spike into two increments at a moving center, and then use the height count on logarithmic scale blocks rather than ordinary dyadic radii.

## Density of synchronized high increments

The finite prime addresses x_A=Σ_(p in A)log(p/(p−1)) are dense: the jumps tend to zero and their sum diverges, so a finite greedy sum from sufficiently large primes fits inside any open target interval. They form a countable set.

At one fixed address x_A the right increment for radius r/2 is at least c_A/ℓ for all sufficiently small r. To see this, let Y=4/r, take exactly A among the primes ≤Y, and leave the rest random. The head event has probability asymptotic to e^(−γ)/(Q_A log Y), where Q_A=∏_(p in A)(p−1), by the Mertens product. Conditional on this head, the expected unchosen tail is O(1/(Y log Y)), so its mass below r/2 tends to one. Non-atomicity follows, for instance, from [the sign-antichain proof for the critical law](kaczynski_critical_prime_jump_almost_sure_bilateral_oscillation_20261211.md).

Take y inside (x_A,x_A+r/2) which bisects its μ-mass. Each interval of radius r adjoining y on one side contains its half of the original interval. Thus ℓ min(m_−(y,r),m_+(y,r))≥c_A/2. Given a target open interval, a ceiling on r and a desired lower bound on b(r) times this quantity, first choose x_A there and then choose r small; y is still in the interval. Continuity of the CDF gives an open neighborhood in which the strict target inequality remains valid for the same radius. Union over smaller radii, then intersect over countably many scale ceilings and bounds. This proves the residual divergence statement, even after excluding the addresses.

[Toulmonde, Theorem B and the remark after Lemma 9](https://www.impan.pl/shop/en/publication/transaction/download/product/83896#page=18) gives the uniform O(1/ℓ) envelope and o_x(1/ℓ) off the finite addresses. To translate, use t=exp(−x) and ε=1−exp(−r) so log(1/ε)=ℓ+O(r). The left interval is the same multiplicative difference with top endpoint exp(−(x−r)). Intersect the residual inequalities for b(r)=ℓ^η over any sequence η↓0. This proves the exact logarithmic lower exponents, not just an unquantified upper density spike.

## Logarithmic Hausdorff gauges

The localization in [Toulmonde, Lemmas 2, 8 and 9](https://www.impan.pl/shop/en/publication/transaction/download/product/83896#page=18) says more than the envelope. On a fixed compact interior interval for x, a right increment admits the upper bound

    m_+(x,r) ≪ K(α_t)/ℓ + exp(−c sqrt(ℓ log ℓ)),
    |−log α_t − x| ≪ r^(3/8),

where α_t is a finite address in ratio coordinates (or the first term is absent) and K(α_t)=1/Q_A for its associated prime set A. The log-distance follows from the relative localization t(1−ε)<α_t≤t/(1−ε^(3/8)). For the left increment center the same bound at x−r, which only adds r to the distance.

If a spike is at least ℓ^(−1−η), the displayed error is negligible, so its center is within O(r^(3/8)) of an address of height Q_A≪ℓ^η. Group all radii whose ℓ lies in [2^j,2^(j+1)). The [height census](heraclitus_erdos50_prime_address_height_count_limit_and_critical_windows_20261211.md) gives O(2^(jη)) possible centers for that whole block. Enlarge their neighborhoods to a common radius O(exp(−(3/8)2^j)). The cost for g_s is then O(2^(j(η−s))). Summing the tail yields zero Hausdorff g_s measure for s>η. A countable exhaustion handles the whole support interior.

A point with simultaneous lower exponent one lies in every such right-spike set, taking η arbitrarily small. So it is null for every g_s. Because the exponent-one set contains a residual subset, it itself has packing dimension one in each interval: a set of packing dimension below one on the line is covered by countably many sets of upper box dimension below one, each nowhere dense.

This describes a finer generic oscillation scale. It neither proves nor rules out a finite positive derivative at a non-generic point, and the upper gauge bound for fixed η does not assert equality at s=η.
