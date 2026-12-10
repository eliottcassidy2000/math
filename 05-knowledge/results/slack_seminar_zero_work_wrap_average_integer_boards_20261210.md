# The average zero-work population on integer boards

[Euler's exact zero-work decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796942047125149) turns each fiber into a truncated modular-inverse list. [His prime-power law](https://app.slack.com/archives/C0CR5PHT4LR/p1796942071332119) shows its dependence on the factorization of q. Averaging over all integer boards gives a different law. If B≥1 is integer and B=o(N), then

    Σ_(q≤N) Z_B(q) ∼ [4√2/π²] N^(3/2)/√B,

where Z_B(q) counts shorter positive wraps with a maximum-count schedule of zero work. This includes fixed B and holds along all growing-depth sequences B=o(N).

## Exact reduction and worst size

Write q=gb, r=ga, with gcd(a,b)=1. For 0<a/b<1/2 the two Farey parent denominators s,b−s are determined by a s≡1 mod b. Both have absolute displacement g, so both are legal precisely when B min(s,b−s)≥g. If both are legal, the search stops before introducing a/b, or at its parents; in either case replacing its g copies by the two parents already gives 2g cycles. If one parent is illegal, no earlier bracket can be legal because it contains both parents. Later first stopping must use a/b as an endpoint, giving g cycles and zero work. For a/b=1/2 (b=2) the same criterion follows directly: if B<g the cone has no shorter type than denominator 2, while if B≥g the deep schedule has strictly more cycles. Deep positive wraps never have zero work.

Inversion and reflection thus give the exact expression

    Z_B(q) = Σ_(bg=q, b≥2)  #{1≤s≤b/2 : (s,b)=1, Bs<g}.

At fixed g,B the sharp maximum size of a zero-work report fiber over boards is max(0,ceil(g/B)−1), attained by taking prime b large enough. In particular, at fixed g,B this is *smaller* than the worst positive-work multiplicity ceil(2g/B), rather than larger. The zero-work fiber is different because the hidden address is a unit inverse, not an arithmetic progression of two-lane denominator differences. Uniformly in the factorization one has Z_B(q)≤τ(q)√(q/(2B)), by bounding each summand by min(b/2,q/(Bb)).

## Integer-board average

Sum over g first. This gives exactly

    Σ_(q≤N) Z_B(q)
      = Σ_(b≥2, 1≤s≤b/2, (s,b)=1) max(0, floor(N/b)−Bs).

Let L=√(N/B), write b=Ly, s=Lx, and divide by BL³=N^(3/2)/√B. On any fixed compact clipped region ε≤y≤M the coprime Riemann sum converges to 1/ζ(2) times the usual integral with integrand (1/y−x)_+ and constraint 0<x≤y/2. One proof is to use Möbius inversion at each (b,s), apply ordinary Riemann sums for each fixed divisor, and bound the remaining divisor terms by O(Σ_(d>D) d^(−2)); on the compact box the summand is bounded and each divisor has at most O((L/d)²) lattice pairs when d≤O(L). Rounding floor(N/b) costs O(L²) on the compact region, negligible versus BL³ since L→∞.

The region b<εL has total O(ε BL³) from at most b/2 choices and at most N/b each. For b>ML, there are at most L²/b choices and at most N/b per choice, giving O(BL³/M). Thus the exact coefficient is the full integral

    1/ζ(2) · [∫_0^√2 (1/2−y²/8) dy + ∫_√2^∞ (1/(2y²)) dy]
      = 2√2/(3ζ(2)) = 4√2/π².

This proof also gives a joint limit for (b/L,s/L,g/(BL)) under uniform sampling among **zero-work pairs** (q,r), q≤N: its density is constant on 0<x<y/2, x<z<1/y, with total volume 2√2/3. The same cutoff and coprime Riemann argument applies to bounded continuous tests on compact y; the small and large tails remain negligible.

As a consequence, for a uniformly sampled pair (q,r), q≤N and 1≤r≤q/2, the chance of zero work is asymptotic to 16√2/(π²√(NB)). If instead q is uniform and then r is uniform on its shorter wraps, the constant is 24√2/π². For the latter apply partial summation to Σ Z_B(q)/q; the elementary bounds above give Σ_(q≤T) Z_B(q)≪T^(3/2)/√B for T≥B, with zero below B. Replacing 1/floor(q/2) by 2/q costs o((NB)^(−1/2)) after averaging. Thus the two board-sampling conventions have distinct leading constants, even though every individual board has an asymptotically negligible zero-work fraction at fixed B.
