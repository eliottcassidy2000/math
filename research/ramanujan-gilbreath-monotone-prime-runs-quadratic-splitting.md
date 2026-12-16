# Exact unit half-gap runs: the quadratic splitting obstruction

The old [alternating unit band](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) has two arithmetic lanes and forces a primorial into their step. The constant-sign branch has the same absolute-difference row, but its obstruction is a least splitting prime of a quadratic field. This gives an upper bound on actual prime runs, not just on a synthetic wheel.

## The two-root bound (unconditional)

Write consecutive half-gaps as (g,g+s,\ldots,g+(N-2)s), with (s=+1) or (-1), and all half-gaps positive. The (N) sites are
```
f(i) = x + 2gi + s i(i-1),   0 <= i < N,
D = (2g-s)^2 - 4s x,
4s f(i) = (2s i+2g-s)^2 - D.
```
For an odd prime q with (D/q)=1 there are two distinct root classes in i modulo q. If N≥q, both appear. Since the sites are strictly increasing, at most one equals q, so the other is composite. Consequently **N<q** for every such q, even if x≤q and even without the assumption that the prime sites are consecutive. More precisely the second index among the two least nonnegative roots is already an upper bound on N. If x>q, the first suffices. For a ramified wheel prime q|D, one root suffices if x>q, and otherwise two periods suffice to show N<2q. These exceptions are why a bare sieve assertion that every small divisor kills a site would be insufficient.

For odd x, D≡5 mod 8. Thus D is nonzero and nonsquare and 2 is inert in Q(√D). An odd prime splitting in that field and not dividing the square factor of D has two roots for f. We can in fact allow splitting primes dividing the square factor by passing to the imprimitive quadratic character modulo 4|D| and requiring the witness to be coprime to that modulus. Equivalently, apply the abelian least-prime theorem to the index-two subgroup of units having quadratic character +1; see [Lamzouri–Li–Soundararajan, Theorem 1.4](https://arxiv.org/abs/1309.3595). It gives a coprime witness q=O(log²(2|D|)) under Dirichlet GRH. Since x≤X and 2g≤X when N≥2 and all sites ≤X, |D|≤(X+1)²+4X. Hence a constant-sign run below X has **O(log² X) points under Dirichlet GRH**. If a unit-magnitude signed-difference word has T sign changes, partition its N−2 entries into T+1 constant-sign blocks: each is supported by two additional sites, so N=O((T+1) log² X). This is a bound on runs with few turns, not on an alternating or unrestricted run.

## Exact wheel density, and a different converse

For fixed g,s and an odd-prime wheel Q, all q sites of a full period avoid zero at each q|Q exactly when (D/q)=−1. As x varies over odd residues modulo 2Q, the map x→D is a bijection modulo each q, so the surviving proportion is exactly prod_{q|Q}(q−1)/(2q). In particular a length-N run whose first prime is >y, N≥y, must satisfy this test through y. For an x-interval of length L the count of possible odd starts is at most (L/(2Q)+1) × ∏_{q|Q} ((q−1)/2). This is independent of g. It is a necessary count, not a prime occurrence estimate.

For each fixed g≥1 and finite N on the increasing branch, the offset set 2gi+i(i−1) is *admissible*: at 2 all offsets are even; at any odd q the image of a quadratic of leading coefficient 1 contains at most (q+1)/2 residues. Using the [same hole-forcing CRT argument as the alternating branch](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md#conditional-upgrade-to-actual-consecutive-primes), assign an unused prime greater than the diameter to each omitted offset and force it composite. Dickson then gives arbitrarily long actual consecutive-prime examples as the starting height varies, even with g fixed. There is no contradiction with the GRH height bound. Any absolute cap at fixed g would instead refute Dickson. Unlike the alternating case, long locally admissible ramps do not need the first gap to grow at all.

Both sign patterns fold to a row of ones in the absolute half-gap-difference array and then zeros. Thus the same cooled interior can come from two opposite arithmetic obstructions: forced divisibility of a *step* versus forced inertness of a *discriminant*. This does not settle Gilbreath’s leading edge.

## Replay

A sieve through 10^7 (664,579 primes) found largest constant-sign unit run of 8 points, at 128981,128983,128987,128993,129001,129011,129023,129037, versus 10 points for the first unrestricted-sign maximum (starting 55793 and ending 55843). For the 8-point run D=−515923 and q=23 is the least odd prime with two roots (the index residues are 8 and 14). For replay, for each i≥3 in the zero-based prime list, form d=(P[i]−2P[i−1]+P[i−2])/2, starting at i=3 to exclude the even prime 2. Reset the unrestricted start on |d|≠1; otherwise start a new monotone block at i−2 when d changes or the preceding entry was not a unit. Maximize i−start+1 in each case.
