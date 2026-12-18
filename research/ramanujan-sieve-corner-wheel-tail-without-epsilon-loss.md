# Removing the epsilon loss from pointwise wheel cancellation

The [mixed-corner theorem](https://github.com/eliottcassidy2000/math/blob/f7c9f68b8b373ce30872050ea3b3730d72dd3668/research/littlewood-sieve-lag-box-pointwise-wiener-coboundary.md) gives a uniform pointwise bound for the unnormalized box sum of the centered order-r sieve moment, after projecting out the invariant modes in **each** lag direction. If any one side length is divisible by the product of the allowed primes up through Y, its bound is O_(r,ε)(Y^(−1+ε)). Peeling and charging a **witness prime**, not the entire denominator of that lag, gives
```
O_r(1/(Y log Y)) for every fixed order r≥3,
O(1/Y²) at order 2,
```
uniformly in every starting phase, all positive integer strides, and the other side lengths. This applies both to the quadratic digit sieve and to the parallel-twin sieve. No optimality of these pointwise exponents is claimed, and this estimates only the sieve forecast.

## Local small divisors with one prime removed

Use the Fourier notation of the corner theorem. Let a be the nonnegative coefficient function of S, with a(0)=1 before centering. On prime p its nonzero local coefficients are ≤4/(p−2)²=O(p⁻²). Let a_(−p) be the same coefficient function on the group with the p factor deleted. Put ρ=r/(r−1)>1. For a stride s and k mod p, define
```
N_s(k) = || a_(−p)(λ) / |1−e(s(λ+k/p))| ||_ℓ^ρ(λ with no p in its denominator),
```
taking a zero summand wherever the divisor vanishes. Including coefficient 1 at λ=0 only enlarges the bounds. There are uniform estimates
```
N_s(0)=O_r(1),           (Σ_(k mod p) N_s(k)^ρ)^(1/ρ)=O_r(p).
```
The first is the standard denominator-first small-divisor bound. For the second, at each reduced denominator q of λ coprime to p, the pair (k,λ) ranges over distinct residues with denominator pq; enlarge to all those residues. If g=gcd(s,pq), the nonzero multiples of s have spacing 1/(pq/g) and multiplicity g. Their reciprocal-divisor ρ-powers sum to O_ρ(g(pq/g)^ρ)≤O_ρ((pq)^ρ), by summing inverse ρ-powers from the two ends of the residue circle. At each denominator q the numerator is bounded by ∏_(l|q)4/(l−2)². The sum over q of its ρ-power times q^ρ converges because ρ>1. This proves both estimates, including the case p|s. All constants remain uniform when any set of primes has been deleted.

## Charge one active prime

Fix p>Y in the reduced denominator of the lag controlled by the divisible side length. Divide all other frequencies into their p components and components off p. Neutrality is separate in the two parts. For each tuple of p components, [Young's inequality](https://math.colgate.edu/~jchristensen/texts/lpyoung.pdf) on the group off p bounds the absolute sum over the remaining neutral frequencies by O_r(∏ N_s(k)), one factor for each lag. The anchor factor has no small divisor and bounded ℓ^ρ norm. This bound discards the global nontriviality restriction and is therefore an upper bound for the centered moment.

At p let j be the number of nonzero components, counting the anchor. Neutrality forces j≥2, and the local Fourier coefficients contribute O_r(p^(-2j)).

* **Anchor trivial at p.** The j active lag frequencies have sum zero mod p. Apply discrete Young again, now on the p-coordinate, with exponent j/(j−1). Since j≤r, this exponent is at least ρ, and each local norm is at most O_r(p) by the preceding estimate. The sum costs O_r(p^j), giving net O_r(p^(−j)).
* **Anchor active at p.** Its value is fixed by the j−1 lag components, so one may just sum over those components without any remaining constraint. Each active lag has ℓ¹ norm at most p^(1−1/ρ)·O_r(p)=O_r(p^(1+1/r)). The net is therefore O_r(p^(−j−1+(j−1)/r)), also O_r(p⁻²).

Thus all perfect-neutral tuples using one marked prime p in a lag cost O_r(p⁻²) in absolute corner-potential mass, *including* all unmarked primes. On a divisible side length, every surviving mode has some p>Y in that lag: a denominator supported on small primes would divide the side length and be killed. Sum the marked-prime bound over p>Y and use the elementary prime-counting upper bound to get O_r(1/(Y log Y)). The corner multipliers have bounded absolute value and do not undo this estimate.

## Order two has stronger summability

There a neutral tuple is (−λ,λ). The divided coefficient is bounded by a(λ)² divided by one small divisor. At reduced denominator q the sum of inverse absolute divisors is O(q log(2q)) uniformly in the stride: as above write q'=q/g and use the harmonic sum, obtaining O(g q' log(2q')). Put B_p=p[4/(p−2)²]²=O(p⁻³). The uniform tail is at most a constant times
```
Σ_(q having a prime >Y) log(2q) ∏_(p|q) B_p .
```
Both the unrestricted squarefree mass and its logarithmic moment converge. Mark a p>Y in the summation and use log(2q)=log p+log(2q/p). The resulting upper bound is O(Σ_(p>Y) (1+log p)/p³)=O(Y⁻²), as claimed. This uses no forecast correlation on actual integers beyond the exact CRT model.

## What this measures

The previous proof already establishes the pointwise corner representation; the improvement here is removing the arbitrary epsilon in the wheel-length decay. Its two levels mirror the [CRT projection](https://github.com/eliottcassidy2000/math/blob/c1f58a573b9e68e54ee6cd208c87800f15c0895d/research/ramanujan-quadratic-twin-sieve-crt-phase-average-and-positive-polyspectra.md) and the [joint denominator tails](https://github.com/eliottcassidy2000/math/blob/0c28b60e7a69e5008a76714022090cc4ab25ae1b/research/ramanujan-higher-sieve-polyspectra-reduced-denominator-tail.md): the wheel kills frequencies according to a marked coordinate, so charging total denominators loses useful local information. The older [tournament overlap decomposition](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918) likewise changes the local estimate when a marked component is held out. It is an analogy for the bookkeeping, not a transfer of prime-count estimates.

AI-assisted proof.
