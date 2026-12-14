# A quantitative approach to the quarter-power fifth-ramp threshold

The [short-interval cap law](https://github.com/eliottcassidy2000/math/blob/16b76cbb79e7d1b6e04894d2809947f04aef2738/research/gilbreath_fifth_ramp_linear_sieve_short_cap_intervals_20261214.md) fixed the linear-sieve sifting ratio away from its threshold 2. A quantitative form reaches a moving threshold. For each fixed 0<α≤1/3 there is a constant C for this construction such that for large X and H_0≤H≤√X, every interval of caps of length H√X starting in [X,2X] contains
    ≫ H / (log H)^(1+α)
distinct caps with at least
    2B + c √H exp(−C (log H)^(1−α))
admissible cold comparisons before first hot half-height 4. In dyadic cap intervals this gives at least order √X/(log X)^(1+α) caps with bonus at least B^(1/4)exp(−C'(log B)^(1−α)). This is unconditional all-prime wheel admissibility, not consecutive-prime occurrence.

## Quantitative sieve choice

On the corresponding t interval use D=H/(log H)^7 and
    z=√D exp(−K(log D)^(1−α)).
Then s=log D/log z=2+4K(log D)^(−α)+O_K((log D)^(−2α)). The [Rosser–Iwaniec estimate as explicitly stated in J. Wu, Lemma 3.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/72EAECCAFD5999EB571250462322EF91/S144678871800023Xa.pdf/on_values_taken_by_the_largest_prime_factor_of_shifted_primes.pdf#page=5) gives the lower main factor f(s)+O((log D)^(−1/3)) uniformly here (the factor depending only on the fixed dimension constant and bounded s is absorbed). Its initial delay differential relation gives f(s)=(2e^γ/s)log(s−1) for 2<s≤3. Hence f(s)∼4e^γ K(log D)^(−α). Fix K sufficiently large to dominate the absolute sieve error. The Mertens factor V(z) is ≍1/log H, and the summed parameter CRT error is O(D log³D)=O(H/log⁴H), lower order. Thus ≫ H/(log H)^(1+α) parameters survive, uniformly under translation. The finite-wheel and large-prime Hasse tests from the preceding proof give L=105 floor(z/(32·105)), which is ≫√H exp(−C(log H)^(1−α)) after increasing C to absorb the prefactor (log H)^(−7/2).

At α=1/3 this gives the largest certified bonus, at least B^(1/4) exp(−C'(log B)^(2/3)), with ≫√X/(log X)^(4/3) caps per dyadic interval. This does not cross the half-level of a dimension-one lower sieve: s is still greater than 2. It does replace a fixed power loss by a stated subpower loss.
