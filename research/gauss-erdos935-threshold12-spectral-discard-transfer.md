# Spectral discard transfer for the threshold-12 pack

This is a **deduction using the announced Theorems 1.1 and 15.3**, not an independent verification of those theorems. Source: [OpenAI, The Erdős–Mollin–Walsh conjecture and gaps in powerful progressions, December 14 manuscript](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/paper.pdf). The relevant new deduction is pointwise in the discarded mass and does not depend on which of the four local orders the pack takes.

## Consequence for the current search

All three original integer sites are 12-full under unit discard, hence powerful. The announced Theorem 1.1 immediately excludes **all** unit-discard placements. In particular, local CRT realizability and upper counts of candidate starts do not provide a global example. This disposes of the unit-discard branch *assuming that theorem*; it does not settle the bounded- or growing-discard counts independently of the preprint.

The sharper point is that any fixed discard bound eventually fails, with an explicit power lower bound following from the center weight.

## Transfer from the center weight

Let P(t) be the product of primes dividing t exactly once, let B_r(t) keep the entire prime powers of valuation ≥r, and put N at the center. Write S=P(N−1)P(N)P(N+1). For r≥3 set
```
b=√3, R=8b/3−1/b, Y=2−2/b,
c=2Y/R−1/3 = (12√3−19)/21 = 0.0849814138…
γ_r = 1.801−2.313/r.
```
At b=√3 we have A=A₀ in Theorem 15.3. Use D=1 and multiply the inequality by 2/R. The coefficient 2Y/R of log P(N) is <1, and P(N²−1)≤P(N−1)P(N+1). The constant C₂(N,1) is at most 15.625 in this interval, so
```
log S > c log W*(N) − (2/R)·15.625.
```
The definition of W* weights a prime of valuation m≥3 by the extra exponent 1.801m−2.313, which is ≥γ_r m when m≥r. Hence
```
S > (1/2400) N^c B_r(N)^(cγ_r).
```
Thus if the center retains a fixed positive fraction in B₁₂, the simple-prime mass across the triple is at least order **N^0.22165**. No assumption on the remainder labels or the edge sites' retained fractions is needed for this deduction.

For a uniform consequence put Q_r=∏_(j=−1,0,1) (N+j)/B_r(N+j), the total discarded factor. Since Q_r≥S and B_r(N)≥N/Q_r,
```
Q_r^(1+cγ_r) > (1/2400) N^[c(1+γ_r)].
```
At r=12 this gives Q₁₂ ≫ N^0.1950016…, or equivalently product B₁₂ ≪ N^2.8049984… on every three-site block, conditional on the cited height theorem. This does not establish the exponent 2+o(1), nor the original r=2 problem. The main benefit for the present marked stratum is that it tells us how far polynomially growing discard must reach before an integer search can matter.
