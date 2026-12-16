# A mixed drifting unit word needs enormous span to repeat 61 times

Use the [wheel certificate through 61](https://github.com/eliottcassidy2000/math/blob/3807adadd99d2b08aad5bb2b3382407a033560a3/research/littlewood-gilbreath-periodic-drift-sparse-products-through-61.md). The divisibility bound on signed drift can be turned into a **finite span exclusion**, without assuming a cap on consecutive gaps or a known period length.

Suppose a mixed sign word of length q on {−1,+1}, with nonzero drift S, is repeated r times in the difference of consecutive positive half-gaps of a prime block. There are rq+1 half-gaps and rq+2 prime vertices. Reverse the whole block if necessary so that S>0; the signs then reverse order and negate, and still repeat. Set k=(q−S)/2≥1, the number of minus signs in one lap. Then the exact universal lower bound on the span, before imposing any wheel, is
```
3·2rk + rS(S+1) + qS r(r−1) + 2(1+rS).
```
The first term is 6rk. Equality is possible for positive integer gap tapes alone: start the half-gap at 1, take k up/down pairs, then take S up steps, and repeat the word. No claim is made that this equality tape passes all wheels.

**Proof.** In the first lap write the half-gap values g_0,...,g_q with g_q=g_0+S≥1+S. For the last S included values g_(q−S),...,g_(q−1), unit increments force the lower bound 1,2,...,S by looking backwards from g_q. The first 2k values can be paired consecutively. Each such pair consists of two unequal positive integers and sums to at least 3. Thus one lap contributes at least 3k+S(S+1)/2 to the half-gap sum, excluding its final vertex. Lap ℓ raises all q values by ℓS. Include the last half-gap g_(rq)≥1+rS once, sum the laps, and double to get ordinary prime span. The argument also gives maximum ordinary gap ≥2(1+rS).

For actual primes all above 61 and r≥61, the first 61 copies cover a complete period-index cycle at every prime ≤61, so the cited wheel obstruction applies. Thus S≥Q=58,644,190,679,703,485,491,635 (the odd primorial through 61), q≥Q+2, k≥1. Every term of the bound is increasing in these parameters. At the minimal values it gives the explicit necessary span
```
12797044034876484120226931521944894974265799107998
  ≈ 1.2797044 × 10^49.
```
No prime interval narrower than this can contain 61 full repeats of a **mixed nonzero-drift** exact unit sign word, even if no prior bound on q is imposed. The one-direction maximum-gap condition also has an exact necessary floor given by the formula above. The bound is unconditional once the finite wheel certificate is checked, but its numerical value is only a necessary condition. Alternating, four-phase balanced and nonperiodic patterns are outside the statement.

This is complementary to the [zero-drift periodic-gap primorial bound](https://github.com/eliottcassidy2000/math/blob/6d9398c27b8bf2de6b81c82b90d6e44a1b6b20ca/research/prime-runs-jacobsthal-dickson-and-periodic-gap-bounds.md). There the exact gaps repeat and one prime lane is an arithmetic progression. Here the sign word repeats but the gaps drift, and summing the laps gives a quadratic cost. The [quadratic-gap extension for live endpoints](https://github.com/eliottcassidy2000/math/blob/8899e1d5272d8daec82c457cfc378bbdeac17018/research/gilbreath-live-common-residue-endpoints-quadratic-gap-band.md) permits larger differences and a changing pattern, so it does not contradict this restricted obstruction.
