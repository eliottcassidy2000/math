# The fixed interval Artin budget has atoms, a sharp small-positive law, and a full far tail

Use the [fixed interval graph](https://github.com/eliottcassidy2000/math/commit/35db743d6f858ac74a80f213d4836c5bbc165469) to mark failed primitive-root gates. For primes p≡5 mod 8 put

    I(p)=(p−1)/ord_p(2),   B(p)=sum_(ℓ odd prime, ℓ|I(p)) (log ℓ)/ℓ.

This parallels the [two carrier budgets](https://github.com/eliottcassidy2000/math/commit/473d5eaf89635eaeebe716ec3f39fa4fe10b05b4), but marks actual Kummer failure rather than mere eligibility. The probability drops from size 1/ℓ to size 1/ℓ². That changes the distribution from diffuse to atomic.

## Unconditional weighted limit

B(p), averaged over p≤X in the progression, converges in Wasserstein-1 to

    B=sum_(ℓ≥3 prime) w_ℓ X_ℓ,
    w_ℓ=(log ℓ)/ℓ, X_ℓ independent Bernoulli(ρ_ℓ),
    ρ_ℓ=1/[ℓ(ℓ−1)].

The finite-cutoff convergence is the Kummer/Chebotarev law. For Y<ℓ≤sqrt(X), the chance an odd ℓ divides the index is bounded by the chance p≡1 mod ℓ, O(1/(ℓ−1)) by [Brun–Titchmarsh](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=109) divided by the progression prime count. Accordingly the expected tail weight in this range is O(sum_(ℓ>Y) log ℓ/[ℓ(ℓ−1)]). Beyond sqrt(X) there is at most one prime divisor of p−1, with weight at most log X/sqrt(X). Both bound the L1 distance from the cutoff. The limiting independent model has summable mean, and the triangle inequality proves the claimed convergence (including ordinary mean convergence).

Because sum ρ_ℓ<∞, B almost surely records a finite set. Unique factorization after clearing denominators in the logarithms shows different sets give different real values. Every finite set S has exact model mass

    A · product_(ℓ in S) 1/[ℓ(ℓ−1)−1],
    A=product_(ℓ≥3)(1−1/[ℓ(ℓ−1)]).

Nevertheless the support is all [0,∞): weights tend to zero, and their sum diverges even after deleting any fixed prefix, so finitely many sufficiently small weights can approximate any prescribed value with arbitrary precision. Every one of these finite choices has positive probability.

## Exact two tails

The positive mass just above zero is
     
    P(0<B≤δ) ~ A δ/(log(1/δ))².

Indeed let Y solve log(Y)/Y=δ on its decreasing branch. All marks with weight strictly greater than δ must be absent, with probability tending to A. Among the remaining primes the chance of exactly one mark is asymptotic to M_Y=sum_(ℓ≥Y) ρ_ℓ, and the chance of two or more is O(M_Y²), by independence. Every single mark is admissible and positive. The prime number theorem by partial summation gives M_Y ~ 1/(Y log Y), equivalent to the stated scale. In contrast to the carrier budget there is an atom of size A at zero itself.

Write C=exp(−c), c=lim_(y→∞)[sum_(3≤ℓ≤y)(log ℓ)/ℓ−log y], the same C≈5.36102 as in [the carrier calculation](https://github.com/eliottcassidy2000/math/commit/802501d420a5c6907e6139ed3d18627b193a6031). Then

    −log P(B≥u) ~ 2 C exp(u).

Proof: K(t)=log E exp(tB). For ℓ≤t/2, each summand is t w_ℓ + log ρ_ℓ + O(1), because ρ_ℓ exp(t w_ℓ)≥1. Summing log ρ_ℓ up to t/2 gives −t+o(t) by the PNT. For t/2<ℓ≤t each summand is uniformly O(1), hence contributes o(t) total. Beyond t, use exp(v)−1≤v exp(v) and exp(t w_ℓ)≤ℓ; the remaining sum is O(t sum_(n>t) log(n)/n²)=O(log t). Thus K(t)=t(log(t/2)+c−1+o(1)). Chernoff at t=2exp(u−c) gives the lower bound on negative log probability. For the matching bound force all odd primes up to exp(u−c+η) to occur, for any fixed η>0. Their total weight exceeds u for large u, and log probability is −2exp(u−c+η)(1+o(1)). Let η↓0.

## What a weighted limit cannot decide

For each fixed positive continuity threshold δ, the density of primes in the progression with B(p)≤δ converges to the model probability. Letting δ↓0 afterwards recovers A. It does NOT imply a density A for B(p)=0, because the limiting law has an atom exactly there. A single index prime tending to infinity has weight tending to zero and can mimic the empty palette. The companion note gives an exact distance identity isolating this missing tail condition.
