# A prime-power gap staircase with a growing cofactor

Euler's [largest-prime estimate](https://github.com/eliottcassidy2000/math/blob/ff2ebed82712e4e96d78a7dc98cb8486b9a6e3dd/research/euler-pascal-five-site-largest-prime-gap.md) and the [fixed-cofactor multiscale estimate](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) fit into one uniform bound. For every odd base q and every prime power p^r dividing q, a non-reflected shortest five-site tie has

    Δ + C ≳ max_{1≤k≤r} min(p^k, p^(r-k+1)/sqrt(q)),

with absolute constants, where Δ=4h/3−s and h=(q−1)/2. In particular,

    Δ + C ≳ (p^r/sqrt(q))^(1/2).

There is no fixed-cofactor or growing-underlying-prime assumption. For example q=3^r A with p^r=3^r=q^(0.8+o(1)) gives Δ+C ≳ q^(0.15+o(1)), even if the entire base is smooth. For q=p²A the k=1 rung gives p/sqrt(A). For r=1 the staircase recovers Euler's bound.

## Proof

Take M=1+|Δ|. The known upper capacity bounds negative Δ absolutely, so M is comparable to Δ+C with a large enough absolute C. Let B denote the displayed maximum. Since B≤sqrt(q), it suffices to work with M below a sufficiently small absolute multiple of sqrt(q), for q sufficiently large. This reduction is uniform: otherwise compactness would give a sequence with M/sqrt(q)→0 violating the finite edge profile or the central estimates of the two linked notes. For the two endpoint profiles the [four-offset allocation](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md) gives M ≳ p^ceil(r/4). This dominates every rung: if k>ceil(r/4), then p^(r-k+1)/sqrt(q) ≤ p^(r/2-k+1) ≤ p^ceil(r/4).

In the central-2 profile keep the same names for the two even slots:

    R=q−2d, T=6b−q, H=3T−R ∈ {14,16,…,28},
    W=18(a+e)−12q=H−8R−36.

All three offsets R,T,W are nonzero and O(M). Their pairwise gcds divide nonzero bounded integers: gcd(R,T) divides H; gcd(R,W) divides H−36; gcd(T,W) divides 9H−36, using W=9H−24T−36. Consequently, if v_p^r denotes valuation capped at r, the sum of the three offset valuations is at most their maximum plus O(log_p C₀) with an absolute C₀. This retains the full exponent up to one small register, even for p=3.

Let k be a rung and assume M<c p^k with c small enough that every offset has magnitude less than p^k. The trace modulo p^r gives p^r | abde (p is odd). The capped valuations of b,d are bounded respectively by those of T,R; the lesser of the capped valuations of a,e is bounded by that of a+e, hence by that of W. These statements also hold when p divides 6 or 18. Thus at least one odd slot z has a divisor D=p^d also dividing q, with D≥p^(r-k+1)/C₁ for an absolute C₁. For example one can use C₁=216², bounding each of the two smaller offset valuations by log_p(216).

For that same slot the normalized quadratic approximation gives |F(2z/q)|≤C₂ M²/q, with F=f_H for a, and F(X)=3f_H(4/3−X) for e, where f_H(X)=3HX²−(4H+24)X+36. These are integral quadratics. They cannot vanish here: the H<28 branches are irrational, and for H=28 only 1/3 for a and 1 for e are in the allowed near-edge profiles; neither has the shape 2j divided by an odd number. Since the denominator of 2z/q divides q/D, the nonzero value is at least (D/q)². It follows that M ≳ D/sqrt(q) ≳ p^(r-k+1)/sqrt(q). For each rung either this bound holds or M≥c p^k. This proves the staircase.

For the continuous corollary put X=p^r/sqrt(q). If X<1 it is trivial. Otherwise take k=ceil(log_p sqrt(X)), at least 1. Since X≤p^(r/2) the chosen k is allowed; p^k≥sqrt(X) and X/p^(k−1)≥sqrt(X). This gives the asserted corollary. The staircase can be stronger than that corollary. It concerns formal carry words, not consecutive primes.
