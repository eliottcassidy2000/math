# A universal lower bound on the minimum perfect Mondrian grid

The [42-piece seed](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean) and [one-strip existence ladder](https://github.com/eliottcassidy2000/math/blob/e042c1827806382d2351197bd6b5375f1754418f/research/mondrian-integer-perfect-square-for-every-tile-count-at-least-42.md) do not optimize the side. Define N_min(k) as the least integer side length supporting k equal-area, pairwise noncongruent integer rectangles. Whatever the seam graph, the common area T=N²/k must have at least k distinct unordered factor pairs. In fact the side bound can be strengthened using the prime parity of k.

Write k=k₀s² with k₀ squarefree. Since k divides N², N=k₀s u for an integer u. Thus T=k₀u². Let ω(k₀) denote the number of primes in k₀ and τ the ordinary divisor-count function. At p∤k₀ the contribution to τ(T) is 2v_p(u)+1; at p∣k₀ it is 2v_p(u)+2. In particular
    τ(T) ≤ 2^ω(k₀) τ(u²).
Noncongruence gives k≤ceil(τ(T)/2), so 2k−1≤τ(T). The prefactor 2^ω(k₀) can be large but is exp(o(log k)), since the product of its distinct prime factors is at least the product of the first ω(k₀) primes (even factorial comparison suffices).

The resulting uniform necessary bound is
    log N_min(k) ≥ (1/log 3−o(1)) log k · log log k.
To see this without needing a maximal-order theorem for a sparse subsequence, for any fixed ε>0 and large u put x=(log u)^(1−ε). For primes ≤x, every exponent in u is at most log u/log 2, so their total log contribution to τ(u²) is O(x log log u)=o(log u/log log u). For p>x, use 2v+1≤3^v to upper-bound the log contribution by
    log 3 · log u / [(1−ε)log log u].
The standard maximal-order bound for squares therefore has constant log 3; letting ε go to zero gives the displayed uniform lower bound after inversion. If u is bounded along a subsequence, the inequality 2k−1≤2^ω(k₀)τ(u²) already excludes that subsequence. Compare [Ramanujan’s highly composite number argument](https://ramanujan.sirinudi.org/Volumes/published/ram15.pdf) for the unrestricted divisor function, whose maximal-order constant is log 2. The relevant cost per bit here is log 3 because the tile area has a square part constrained by the square side.

## Sharp at the level of abstract shape banks for square tile counts

This constant cannot be improved just by counting factor pairs, even when both sides must be ≤N. Set k=s² and take u to be the primorial of all primes through x. Then T=u² has τ(T)=3^π(x) and N=s u. For a uniformly sampled divisor d of u², log(d/u) is a sum of independent centered variables taking −log p,0,+log p equally often. Its variance is O(x log x), by the PNT. Pick x=(2/log 3+o(1)) log s log log s while ensuring 3^π(x)≥4s² (choose the least x giving this inequality). Then x log x=o((log s)²), so almost all divisors have |log(d/u)|≤log s by Chebyshev. That interval ensures both d and u²/d are at most N. There are at least s² distinct unordered pairs for all large s, and log N=(1/log 3+o(1)) log k log log k. Thus the arithmetic shape bank is large enough at the scale of the lower bound, but this does **not** pack those shapes into a square.

The outstanding gap is geometric: the concrete closure ladders have log side linear in k, while the universal arithmetic obstruction only grows like log k log log k. Exploiting the seam relations, rather than merely counting available shapes, is necessary to bridge it.
