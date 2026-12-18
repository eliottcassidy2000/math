# One lacunary zero controls both the fair first-hit tail and the Bayes rate

Combine the [explicit lacunary first-hit series](https://github.com/eliottcassidy2000/math/blob/46b3f0aa2af5d540ebc4ce051109910d4e96db11/research/gilbreath-prefix-first-hit-lacunary-series.md) with the [isolated automaton pole](https://github.com/eliottcassidy2000/math/blob/a5e308a74d4ebed49ae5d77ae3283f0f9e311bda/research/gilbreath-switching-prefix-bayes-exact-exponential-rate.md). Let Ψ_z be the former series, and ρ=1/Λ the latter pole. Then ρ is the smallest positive zero of Ψ_z(1), is simple, and gives the sharp fair live-fraction error
```
P(m < τ < ∞) =
   [K (Λ/2)/(1−Λ/2)] (Λ/2)^m + O((Λ'/2)^m),
K = −Ψ_ρ(ρ) / [∂_z Ψ_z(1)]_(z=ρ) > 0.
```
In decimals, Λ/2≈0.741073110523 and the coefficient is about 0.16785103. This improves the previous O((7/8)^m) bound to the exact decay. The same Λ appears in the Bayes factor Λ/3, because those prefix words are priced differently.

**Proof.** If e_1 is the indicator of state 1, first-hit paths require a final subtraction from 1, so F_n(z)=z[(I−zT)^(-1)e_1](n) for n≥1. The finite-block elimination behind the automaton pole applies in operator norm on the weighted function space, and shows a simple pole at ρ and no other pole of that modulus. Its core Perron vectors give a positive pole for n=1; from the tail, positivity of the same residue follows by the downward path into the core. The lacunary identity F_n(z)=z^n Ψ_z(z^n)/Ψ_z(1) holds formally, hence meromorphically on |z|<1 where the lacunary series is locally uniformly convergent. A hypothetical smaller positive zero would contradict analyticity by taking n large, since Ψ_z(z^n)→1 there. The same observation at ρ shows the denominator must have a simple zero. Taking the residue for n=1 now gives first-hit coefficients KΛ^j plus an exponentially smaller term. Fair bits multiply by 2^(-j); summing j>m gives the display.

The same operator formula gives a conditional statement. Start at 1, and condition on being unresolved after m bits *and eventually hitting 0*. If π is a positive left eigenmeasure of the isolated pole, the terminal-state distribution converges exponentially in total variation to weights proportional to π(a) F_a(1/2). Indeed any bounded terminal test f enters the resolvent as h_f(a)=f(a)F_a(1/2). The norm of h_f in the weighted space is uniformly bounded by a constant times sup|f|, from the lacunary formula at 1/2. The operator-norm remainder then gives the claimed uniform convergence after normalization. This distinguishes the fair prefixes that will eventually resolve from the positive fraction that remain unresolved forever.

This is the cap-three synthetic switching process, not a statement about primes.
