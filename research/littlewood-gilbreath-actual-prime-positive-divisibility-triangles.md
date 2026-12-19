# Actual consecutive primes can have arbitrarily long interior divisibility runs

This is an unconditional restriction on a possible Gilbreath strategy. It replaces the screened/almost-prime inputs in the [carry chamber construction](https://github.com/eliottcassidy2000/math/blob/20402840c13e28b2a177425e0740176623508622/research/littlewood-zeckendorf-near-log-carry-chamber-sieve.md) by **actual consecutive primes**, but only for a special family of shapes. It gives no counterexample to the prime-2 wall.

**Statement.** Fix m≥2 and q≥2, and a finite nonempty set of marker primes ℒ. There is a fixed integer width H=H(m,q,ℒ), and infinitely many strings of m+1 consecutive primes within width H, whose half-gap board has these properties:

* Every entry in every nonempty row of its absolute-difference triangle is positive and divisible by q.
* All comparison signs point upward: every row with at least two entries is strictly increasing.
* For each ℓ in ℒ, the valuations in the first row strictly increase, and at every depth the valuation of a cell is exactly the valuation of the leftmost initial half-gap in its dependence interval.

The blocks can start arbitrarily high, and any fixed modulus can be included by putting it into q. Thus no absolute depth-and-width cap on such interior divisibility runs can follow from adjacency alone. For each fixed run length the local gap cap H is fixed even as the starting prime tends to infinity. A bound that grows with the allowed gap height, or a statement specific to the leading wall, is different.

## Proof: design every possible subset before applying the prime theorem

Use Theorem 1 of [Banks, Freiberg and Turnage-Butterbaugh, *Consecutive primes in tuples*](https://arxiv.org/pdf/1311.7003#page=2): every sufficiently large admissible fixed tuple has some subset of the desired cardinality that occurs infinitely often as consecutive primes. The same paper gives increasing ordinary gaps and same-residue prime strings. Here choose the offsets to make the *entire iterated triangle* and its valuation marks survive the unknown subset.

Take k sufficiently large for m+1, take W divisible by 2q and every prime ≤k, and choose an integer R≥2m+2 divisible by every ℓ in ℒ. Use offsets bⱼ=1+W R^j for j=0,…,k−1. The shifts x+bⱼ are admissible: modulo a prime ≤k all shifts are equal, and a prime >k cannot have all residue classes used by k shifts. The theorem gives infinitely many consecutive-prime strings with a fixed increasing set of selected exponents s₀,…,sₘ. If desired, take the common slope g=2q in Theorem 1 (coprime to all bⱼ), making the primes all congruent to 1 modulo 2q.

For each selected positive half-gap set
```
aᵢ = (W/2)·R^(sᵢ)·(R^(sᵢ₊₁−sᵢ)−1).
```
It is divisible by q; so are all its descendants. For each ℓ|R its valuation is v_ℓ(W/2)+sᵢv_ℓ(R), strictly increasing with i. The two parents of any lower cell have unequal ℓ valuations, hence the child inherits the smaller, left parent's valuation, regardless of the comparison sign. Induction both proves the named valuation rule and prevents zeros at every depth.

For the signs, aᵢ₊₁/aᵢ>R−1. In any signed forward difference of order d≤m−1 the rightmost term has coefficient 1, and the total absolute contribution of all earlier terms is at most
```
aᵢ₊d · [(1+1/(R−1))^d−1] < aᵢ₊d.
```
All signed forward differences are therefore positive. For consecutive values of Δ^d this also makes them increasing, by positivity of Δ^(d+1). The absolute triangle agrees with the signed one throughout. The width bound H=W R^(k−1) is finite and independent of the translating variable; it can be enormous as a function of the desired length. No simultaneous statement with a growing m at a prescribed X is asserted.

## What this removes from a proof attempt

The selected primes are consecutive by the theorem, not merely a tuple of prime values with possible unmarked primes between them. Thus keeping the full list of adjacency edges, the marked sign pattern and every fixed modulus still does not impose an absolute no-run bound in the bulk. Such dependent blocks can persist on actual primes even with bounded gaps *for each fixed run length*. An actual Cramér-scale cap, if established, would not exclude these fixed-length patterns at high enough starts. Its use has to control how length, depth and height grow together, or exploit the anchor at the prime 2. The construction provides neither that control nor arbitrary signed-shape realization on primes.


## The valuation-only version does not need widely separated numerical heights

The concurrent [right/left sign construction](https://github.com/eliottcassidy2000/math/blob/2b1ede7d2721fd1040a0b3e551d3623ff7be3a21/research/euler-gilbreath-actual-consecutive-prime-blocks-invisible-deep-height.md) also uses BFTB and geometric dominance. The independent distinction here is the exact valuation address and its cheaper construction when no prescribed orientation is needed.

For one marker prime ℓ, set bⱼ=1+W(1+ℓ+⋯+ℓ^(j−1)) for j=0,…,k−1 (empty sum for j=0). The span is W(ℓ^(k−1)−1)/(ℓ−1). Every chosen gap has valuation v_ℓ(W/2)+sᵢ, so the full positive q-divisibility triangle follows without the sign inequality. In particular ℓ=2 suffices. Among banks of k sites all congruent modulo W whose successive ℓ-valuations of gaps strictly increase, this width is optimal: the j-th successive gap must be a multiple of Wℓ^j and therefore at least Wℓ^j, and the displayed bank takes equality in each term. This is a sharp cost for the universal valuation construction, not a lower bound on the least possible span of actual prime divisibility blocks. It also shows why the valuation law and the real comparison signs should be treated as separate registers.
