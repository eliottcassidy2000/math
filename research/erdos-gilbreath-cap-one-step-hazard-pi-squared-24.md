# The one-step cap-survival hazard and its π²/24 edge term

Write ρ_n for the [density over 3-divisible caps](https://github.com/eliottcassidy2000/abstract-structures/blob/dc62691d70430092698d6cd99a1936b050724576/abstract-concepts/gilbreath-top-height-cap-density-dyadic-jumps.md) admitting a depth-n top-height template at all primes. The [binary-entropy expansion](https://github.com/eliottcassidy2000/math/blob/8d800c0fa7eccf00a45a4ccd66cd6d96af1647c4/research/erdos-gilbreath-top-height-cap-density-entropy-term.md) is not by itself precise enough to take a one-depth difference. The exact CRT product gives this separately.

Put x=2^floor(log₂ n), u=n/x, k=2x−n, L=log x, and assume x≤n≤2x−2, so the next depth is in the same block. With natural logs, the logarithmic hazard H_n=log(ρ_n/ρ_(n+1)) is exactly
```
Σ_(x+1<q≤n+1, q prime) log(1 + 1/(2q−3−n))
+ 1_(n+3 prime) log((n+3)/(n+2)).
```
An existing prime removes exactly one allowed cap class on a step that shortens its list; the only entrant is n+3, if prime. Classes at q=n+2 do not change. These losses are independent over primes under the CRT distribution. This formula is for survival of formal caps, not actual primes as a stochastic model.

For an absolute a>0, uniformly when k≥x exp(−a√L),
```
H_n = log(n/k)/(2L) − J(u)/L² + O(1/L³),
J(u) = ∫₁ᵘ log v /(2v−u) dv .
```
In the mesoscopic approach to the edge u→2, J(u)→π²/24. In particular H_n−log(n/k)/(2L) is asymptotic to −π²/(24L²) there. The 24 arises exactly from the half factor in the two-flank denominator and the alternating reciprocal-square sum, not from an independent group-theoretic occurrence of 24.

## Proof

For x+1<q≤n+1, replace the log summand by 1/(2q−n). Its difference is O((2q−n)^−2); summing over integers costs O(1/k). Move both ends to (x,n] at cost O(1/k); the entrant contributes O(1/x). With f(t)=1/(2t−n), the supremum and total variation on [x,n] are O(1/k). Partial summation with the [quantitative prime number theorem](https://arxiv.org/abs/2206.12557) therefore gives
```
H_n = ∫₁ᵘ dv / [(2v−u)(L+log v)]
      + O(1/k + (x/k) exp(−c√L)).
```
Choose a<c. Expanding the logarithmic denominator twice yields the claimed error uniformly: even as u→2, (log v)²/(2v−u)≤(v−1)/2 and is integrable. The leading integral is log(u/(2−u))/2. The first correction has uniform domination log(v)/(2v−u)≤1/2, so its limiting integral is
```
J(2) = (1/2)∫₀¹ log(1+y)/y dy
     = (1/2) Σ_(j≥1) (−1)^(j−1)/j²
     = π²/24 .
```
This proof does not give the same asymptotic at a fixed distance k from the jump: the exact hazard there samples individual primes close to the dyadic point. Nor does it apply to the cliff step itself, when a new group of primes is forced. At x=2^18 the exact sum gives 0.2485168 when k=x/256 and 0.6672480 at k=2; the latter is a finite wheel count, not a prediction of the mesoscopic estimate.
