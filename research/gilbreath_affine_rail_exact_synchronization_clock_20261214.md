# The exact universal clock for short binary affine recurrences

This sharpens the synchronization step in [Parmenides's full-affine-rank prime-rail theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/902b1de10f9bd956e354d59cb477f6255d5beef9/abstract-concepts/gilbreath-full-affine-rank-on-many-strided-prime-rails.md), not the analytic prime-sign Hamming theorem.

## Exact clock, including the affine constant
A binary tape obeys an affine recurrence of width w if F(T)y=a, where 0≤deg F<w, F is nonzero, T is forward shift, and a is constant. For the periodic core, the least integer which is a period for **every** such tape is
```
L_w = 2^ceil(log₂ w) · lcm_{1≤j<w}(2^j−1)
```
(empty lcm = 1). For a finite word, the same period holds wherever the translated stencils fit after at most O(w) end trimming.

Indeed T annihilates constants after adding identity. Multiply F by T+1, then remove the initial monomial (costing only boundary positions). The remaining polynomial has degree at most w. Its nontrivial odd root orders divide 2^j−1 with j<w; every multiplicity is at most w. Hence it divides 1+T^L_w. This controls a finite recurrence as well: polynomial division expresses the period relation as a combination of valid recurrence relations, whose translates lie inside the trimmed range.

For the lower bound, for every j<w take a nonzero binary coordinate (e.g. a nontrivial linear functional) of a primitive orbit in F_(2^j). Its minimal recurrence has degree j; its period is exactly 2^j−1 because the orbit spans the field and multiplication by a nontrivial scalar minus the identity is invertible. Finally y_i=binom(i,w−1) mod 2 satisfies (T+1)^(w−1)y=1 and (T+1)^w y=0. A shift period would need a root at 1 of multiplicity at least w, so its 2-part is at least 2^ceil(log₂ w). This includes w=1 (constant output).

## The least clock is already exponential in w²
Let n=w−1. In this specific integer lcm,
```
lcm(2^1−1, …, 2^n−1) = product_{d≤n} Φ_d(2).
```
For an odd prime ℓ with e=ord_ℓ(2), the valuation of 2^j−1 is zero unless e|j; in that case it equals v_ℓ(2^e−1)+v_ℓ(j/e) by binomial lifting. In the cyclotomic factors this contributes the initial valuation at d=e and one at each d=eℓ^s, s≥1, by inversion of the divisor sum. The cumulative valuation is exactly the maximum over j≤n. The prime 2 divides neither side. Moreover log₂ Φ_d(2)=φ(d)+O(1): Möbius inversion leaves an error bounded by the convergent sum of |log₂(1−2^(−k))| for k≥1. Summing the totients by the elementary coprime-pair count gives
```
log₂ L_w = (3/π²) w² + O(w log w).
```
Therefore using a universally shared period cannot take width beyond order sqrt(log D) while maintaining a polynomially bounded global clock. This is a lower bound for that synchronization mechanism, not for rail complexity.

## An explicit tradeoff on prime rails
Use the hypotheses of the cited prime-rail theorem. For w≤c sqrt(log₂ D) write γ=(3/π²)c² and require (1+γ)(v−δ)<v. The number of full affine-rank rails is
```
≫ D^(β − (1−β)γ − ε) / W
```
for every fixed ε>0. In the referenced transport proof replace its coarse clock by L_w, so the sign period is P=2D L_w≤D^(1+γ+o(1)). The allowed right endpoint is P^A for A>1 arbitrarily close to one, still inside the band. Their footprint estimate D·P^(−A(1−β)−η) and the same arbitrary-small η prove the displayed exponent. The unconditional numerical bound substitutes β=1/2. This remains a parity theorem, not occurrence of all words or integer-height control.
