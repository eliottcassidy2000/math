# Endpoint singular weights with logarithmically many fixed sites

This extends the [fixed-k short-progression mean](https://github.com/eliottcassidy2000/math/blob/16518bca7be5de17a78fd2090a3b1a793283908a/research/heraclitus_gilbreath_endpoint_short_progression_singular_mean_20261215.md) to the growing [undilated Gilbreath endpoint tent](https://github.com/eliottcassidy2000/math/blob/ff0a831ada197abd1040d5408a29dfa182b1abb4/research/gilbreath_sharp_endpoint_tent_undilated_prime_admissible_near_ties.md).

**Theorem.** Fix A>0, let F be an admissible set of k≤A log H integer offsets, and take an arithmetic progression x_t=a+Lt, L≠0, of length H. Assume all nonzero |x_t−f|≤H^A. Write ν_p=|F mod p|, and let R_p be the local factor in S(F∪{x})/S(F). Omit collisions x_t∈F. Then
```
(1/H) Σ S(F∪{x_t})/S(F)
  = (Π_(p|L) R_p(a)) (1+O_A(k/(log H log log H))).
```
If a pinned factor vanishes, every summand vanishes. In particular the relative error is O_A(1/log log H) for logarithmically many sites. No assumption about the distribution of prime-tuple realizations is used.

## The absolute local error cancels the small denominator

Let ν=ν_p. On one residue cycle of an unpinned prime,
```
inside F:   R_p−1 = 1/(p−1),
outside F:  R_p−1 = −ν/((p−ν)(p−1)).
```
The ordinary mean is one. More importantly, the mean absolute deviation is **2ν/[p(p−1)]**, even if F occupies all but one residue and the final residue makes R_p zero. That exact average allows p near k, which the previous pointwise tail argument did not cover.

Take y=c log H for small absolute c and W the product of unpinned primes through y, so W≤H^(1/4). Their product A(t) is nonnegative, W-periodic, and has mean one over W. Since sup A≤W, averaging it over the progression and removing collisions changes the mean by O((k+1)W/H).

For each unpinned y<p≤√H, CRT gives on each fixed W-class an averaged sum of |R_p−1| with main contribution its full-cycle mean. More precisely, each of the p residues is counted H/(Wp)+O(1) times. Multiply by the W-class weights and sum to get at most
```
2ν/[p(p−1)] · (1+pW/H).
```
Summing over these primes gives O(k/(y log y)+kW log H/H) by the elementary prime-count bound and partial summation. For p>√H, the non-hit terms sum O(k/√H). A hit prime divides the nonzero product P(t)=Π_f (x_t−f), whose log size is at most A k log H. The sum of hit errors for p>√H is O_A(k/√H) pointwise (there are at most 2A k such primes). The weighted average of A(t) is bounded.

It remains to multiply these estimates without assuming the pointwise tail is close to one. After dropping pinned primes, all positive local gains are ≤(1−1/p)^−1 and occur only at hit primes. The product of these gains for y<p≤(log H)^3 is bounded by an absolute constant by the Mertens product. The larger hit primes have total reciprocal weight O_A(k log H/((log H)^3 log log H))=o(1). Thus the pointwise product of max(1,R_p) is uniformly bounded on the whole tail. Telescoping the product, valid even with zero factors, now bounds |Π_(p>y)R_p−1| by a constant times Σ_(p>y)|R_p−1|. This gives the stated error after weighting by A(t).

## Undilated endpoint tent

In the tent at depth h and scale M, write x=(2j+1)M+e for a fixed nonzero |e|<M, with H=2^(h−1) choices of j. After translating the fixed block to start at zero the new endpoint is −2x, so the progression step is −4M. The fixed block is admissible, has h+1 sites, and all differences are exponentially bounded in h for fixed M. The theorem therefore gives relative error O(1/log h). At 2 the pinned multiplier is 2. Every odd prime dividing M sees the fixed block in one residue and contributes p/(p−1) if p divides e, otherwise p(p−2)/(p−1)^2. In particular at M=2 the mean endpoint weight for each of the two original near-tie progressions is 2+O(1/log h), *including* inadmissible endpoints as zero-weight terms. The unweighted admissible count and the mean weighted count are different quantities.

See the [local-factor atlas calculation](https://github.com/eliottcassidy2000/math/blob/1668c70f3598dea688778fe4996b16d5248ba230/research/gilbreath_endpoint_tent_exact_per_prime_singular_factor.md) and [coarse residue-bank quantifier comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/379560e64a99dfc1d699f6d4f24835019032dae2/abstract-concepts/coarse-mesh-prime-menu-and-bounded-union-cover.md). This estimates singular weights in a named arithmetic progression; it does not turn any endpoint into actual consecutive primes, prove an asymptotic uniform in a translating prime, or give a prime-2 wall bound.
