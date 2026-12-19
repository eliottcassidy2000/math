# The high wheel is exactly Poisson-binomial after conditioning on the low wheel

[Euler's high-wheel splice](https://github.com/eliottcassidy2000/math/blob/857906d0062211fbc3700d771aad66e221113fb6/research/euler-gilbreath-fence-all-order-mertens-polynomial.md) gives exchangeability and negative pair correlation after the wheel exceeds all offset collisions. In fact the **entire count of remaining holes is a sum of independent Bernoulli variables in distribution**, after conditioning on the low-wheel surviving set. The named hole indicators themselves are not independent.

Let A be the marks. Start with m named holes left after a wheel cutoff B₀ exceeding the offset diameter and |A|+m. At each new prime p let q=p−|A|. In a uniform mark-safe residue, each currently unguarded hole has its own residue, so among j current survivors there is one deletion with probability j/q, otherwise no change. Hence the count pgf P(z) obeys exactly
```
T_q P(z) = P(z) + (1−z)P′(z)/q,     P_initial(z)=z^m .
```

## Interlacing proof

For a polynomial P of degree m with distinct strictly negative roots s₁<⋯<s_m and positive leading coefficient, (T_q P)(s_i)=(1−s_i)P′(s_i)/q. The signs alternate, giving one root between each neighboring pair. The transformed leading coefficient is (1−m/q) times the original, positive because q>m. At −∞ its sign is opposite the sign at s₁; hence the last root lies to the left of s₁. These are all m roots, and all are negative. Approximate repeated or zero roots by distinct negative roots and pass to the coefficients; the leading coefficient remains nonzero. In the actual process the coefficients stay nonnegative and P(1)=1. Thus at every round
```
P(z) = ∏_{i=1}^m (1−π_i+π_i z),     0≤π_i≤1.
```
This gives a Poisson-binomial count with exact ultra-log-concavity from Newton's inequalities. It does not imply a factorization for events about individually named holes.

## Uniform Poisson error, including growing patterns

For q ranging over the high primes define
```
a = ∏(1−1/q),   b = ∏(1−2/q),   μ = ma.
```
With m≥2, the mean and second factorial moment are μ and m(m−1)b, since these are the survival probabilities for one or two named holes. Therefore
```
Σ π_i² = m a² + m(m−1)(a²−b).
```
The same formula is interpreted with the pair term zero for m≤1. Each pair factor satisfies
```
(1−2/q)/(1−1/q)² = 1−1/(q−1)²,
```
so the relative pair deficit is at most Σ(q−1)^−2. Couple each Bernoulli(π_i) with a Poisson(π_i): the total variation error per coordinate is π_i(1−exp(−π_i))≤π_i², by direct comparison of the probabilities at 0,1 and ≥2. An independent coupling and a union bound now give
```
TV(U_B, Poisson(μ) | low wheel)
 ≤ m a² + m(m−1)a² Σ_(B₀<p≤B) (p−|A|−1)^−2.
```
If B₀≥2(|A|+1), the second term is O(μ²/B₀), simply summing over all integers beyond B₀. Thus in a growing-pattern regime with m→∞, B₀→∞ and bounded μ, the approximation is uniform, with error O(μ²/m+μ²/B₀). A complete fence then has probability exp(−μ) up to that error, and at most exp(−μ) exactly (use the Bernoulli factors). The low-wheel survivor count may itself be random; without conditioning the approximation is to a **mixed Poisson** with mean parameter depending on that count, and the same error can be averaged. This is a distribution on CRT phases, not an assertion about actual prime gaps.

## The low wheel can permanently destroy the factorization

Euler's [two-hole {2,4}/{2,8} example](https://github.com/eliottcassidy2000/math/blob/3b0cb05e5f2b2a7bd725345dc4d99744a495d34c/research/euler-wheel-first-order-tie-248.md) gives a counterexample to extending Poisson-binomiality to the unconditional phase law. Euclid independently obtained the same [persistent two-hole obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/83cc0bd0b5d8d00fc2d6aa00385b8423be4f1e68/abstract-concepts/prime-wheel-poisson-binomial-fails-without-low-phase-conditioning.md). Mark 0 and use holes 2,8. At p=2 both holes survive with certainty. At p=3 the mark-safe residues leave both holes with probability 1/2 and neither with probability 1/2. For p≥5, the mark and the two holes are distinct. If s is the common individual survival probability and r the joint survival probability through any cutoff B≥3, then
```
r/s² = 2 ∏_(5≤p≤B) [1−1/(p−2)²]  ≥  2 ∏_(k≥3)(1−1/k²) = 4/3.
```
The unconditional factorial pgf is 1+2s t+r t²; its discriminant is 4(s²−r)<0 at every B≥3. The count therefore never becomes Poisson-binomial, no matter how far the high wheel is extended. The even-hole pair remains strictly positively correlated before conditioning on the low wheel, despite every subsequent prime introducing negative dependence. This explains why an averaged low count cannot simply be replaced by a deterministic panel of the same mean.

For comparison, with mark 0 and holes 2,4 the third prime acts in the opposite direction: one of the two holes must die and each can be the survivor. Subsequent primes can only remove that one survivor. The result is a single Bernoulli count (with a possible zero Bernoulli padding), although its individual hole hazards are identical to those of 2,8. Thus even real-rootedness can separate two wheels tied in all first-order hazards.

The [negative real roots in the visit-spectrum work](https://github.com/eliottcassidy2000/math/blob/eef44af43478978b7ec074471826d9b07b49df6b/research/gilbreath-bank-cubes-binomial-visit-law-and-log-concavity.md) fail for many reconfiguration spectra despite log-concavity; here the first-order survivor operator proves real-rootedness directly. The [five-fence ranking reversal](https://github.com/eliottcassidy2000/math/blob/f8c3546421f6e30282ffeb61a727c19aa759eecc/research/shannon-gilbreath-five-fence-asymptotic-ranking-reversal.md) keeps named low-wheel geometry, which remains necessary before conditioning. The [marked quotient distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/ac91f771c2529727018eeb05db00370fc872338f/concepts/exact-vs-noisy-traces/tree-broadcast-adaptive-variance-prefix-budget.md) supplies another context in which a count law is not a law for the named coordinates.
