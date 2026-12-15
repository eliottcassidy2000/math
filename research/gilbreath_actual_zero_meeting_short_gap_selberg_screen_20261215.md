# A uniform short-gap screen for actual guarded Gilbreath zero meetings

The [primorial menu sieve](./weil_gilbreath_actual_guarded_zero_meetings_primorial_menu_sieve_20261215.md) first counts integer left half-gaps passing the two reflected primality residue tests, then applies the joint actual-prime count. Direct inclusion–exclusion carries an error exponential in the number of wheel primes. The following elementary upper-bound sieve replaces that first step, including when the gap menu is much shorter than the wheel period.

**Theorem.** Let B≥1 and let g run over any B consecutive integers. For odd primes p≤y, forbid the two distinct classes a±2g≡0 mod p, with a a unit modulo the wheel. The number of survivors is
```
≪ B / log²(2+min(y,B)).
```
The bound is uniform in a and the interval, with an absolute constant. In fact the same proof works for any two forbidden classes per odd prime. This counts available gap values, not the distribution of true neighboring primes.

## Self-contained quadratic sieve

Set z=min(y,B^(1/12)) and restrict to odd squarefree d≤z composed of wheel primes. Write Ω(d) for the simultaneous forbidden residues. CRT gives |Ω(d)|=2^ω(d), so its interval count equals Bg(d)+O(2^ω(d)), with g(p)=2/p multiplicative on squarefree numbers.

Take weights λ_d supported on these d, with λ_1=1. A sifted g contributes 1 to the square of Σ_d λ_d 1_{g∈Ω(d)}, so summing the square gives the upper bound
```
B Σ_(d,e) λ_d λ_e g(lcm(d,e))
    + O((Σ_d |λ_d| 2^ω(d))²).
```
Put h(p)=1/g(p)−1, extend multiplicatively, and set Y_l=Σ_(l|d) λ_d g(d). Since 1/g(gcd(d,e))=Σ_(l|d,e) h(l), the main quadratic form is Σ_l h(l)Y_l². Möbius inversion turns λ_1=1 into Σ_l μ(l)Y_l=1. Taking Y_l=μ(l)/(h(l)G(z)) with G(z)=Σ_l 1/h(l) attains main term 1/G(z). Inverting gives
```
|λ_d| ≤ 1/(g(d) h(d)) = ∏_(p|d) (1−2/p)^(-1) ≤ d .
```
Indeed the exact expression has the additional ratio of the partial coprime sum Σ_(k≤z/d,(k,d)=1) 1/h(k) to G(z). Thus the error is O(z^6)=O(√B).

For a convenient lower bound, each 1/h(p)=2/(p−2) is at least 2/p. Count coprime odd squarefree factor pairs u,v≤√z, weighted 1/(uv); each contributes to the lower bound on G through d=uv, and the entire ordered factorization weight on a squarefree d is 2^ω(d)/d. The good pairs have a positive fraction of the independent odd harmonic mass. Indeed under harmonic sampling on the odd integers ≤√z, divisibility by any odd n has probability at most 1/n. A union bound for p²|u, p²|v, or p|u and p|v costs at most 3Σ_(odd n≥3) 1/n² = 3(π²/8−1)<1. Hence G(z)≫log²(2+z), absorbing bounded small z separately. Since log(2+z) is comparable to log(2+min(y,B)), this proves the claim.

## Application

In the [actual zero-meeting bound](./weil_gilbreath_actual_guarded_zero_meetings_primorial_menu_sieve_20261215.md), keep exactly the same even-left-loss and right-uniqueness hypotheses and the same joint prime sieve. Replace the wheel menu factor by the minimum of its old bound and the new O(B/log²(2+min(y,B))) bound. For example when y exceeds a fixed power of B, the new screen saves order log² B over the raw menu even if inclusion–exclusion is restricted to a subwheel with prime cutoff only about log B loglog B. The comparable one-neighbor dimension-one sieve is not needed for this conclusion. Neither a conditional frequency of true neighbors nor a transfer to the wall from 2 follows.

The [short congruent core count](https://github.com/eliottcassidy2000/abstract-structures/blob/dc53f2f5247695f2069fbbaa43e89d1abb79563b/abstract-concepts/gilbreath-short-congruent-prime-cores-uniform-sieve-upper-tail.md) and [actual composite exits](https://github.com/eliottcassidy2000/math/blob/36f7bab9e0a92f460ef55d2e0e6cc3a949976cb1/research/gilbreath_partitioned_actual_composite_exits_logarithmic_guards_20261215.md) remain distinct: an upper count of allowable tuples need not be a ratio to the actual guarded population.
