# The late square/cube crossover matches the two-log tail

In the [Erdős #367/#935 joint tail](https://github.com/eliottcassidy2000/math/blob/eb5689cf389b580b201dd34e585e7d856b91019f/research/erdos367-935-simultaneous-square-cubic-moving-tail.md), let S be the square-only factor under the cubic tilt, and let
`H₃=∏ₚ(1−1/p)^k E[p^(2E₃(p)/3)]`.
Then the fixed-ratio crossover Ψ(c)=E[min(1,(S/c)^(2/3))] satisfies
```
Ψ(c) ~ 4(H/H₃) c^(−1/2) (log c)^(k−1) / [2^(k−1)(k−1)!].
```
This matches the constant obtained by dividing the joint two-log tail by the cubic-only tail in their common large-ratio regime.

Indeed, for p>k the unnormalized tilted square-only atom at p² has weight k(1−1/p)/p²; dividing by the local cubic tilt mass, which is 1+O_k(1/p), does not change its leading term. Strip k formal square carriers as in the linked proof. In the norm weighted by S^(1/2) the normalized remainder differs from the unit by O_k(p^−2) at those primes, and its total weighted Euler product is H/H₃ by the definitions. Convolution with the carrier tail gives Pr(S>x) asymptotic to (H/H₃)x^(−1/2)(log x)^(k−1)/[2^(k−1)(k−1)!]. For this convolution, a correction atom at s multiplies the main term by s^(1/2), and the usual uniform divisor tail bound supplies summable domination in that very norm.

Now use the exact truncated-moment identity Ψ(c)=(2/3)c^(−2/3)∫₀ᶜ t^(−1/3)Pr(S>t)dt. The tail integrand is asymptotic to the indicated constant times t^(−5/6)(log t)^(k−1), whose integral is asymptotic to six times c^(1/6)(log c)^(k−1). This gives the factor four, rather than the coefficient one that would come from just counting S≥c.

For comparison the cubic-only tail is H₃ U^(−2/3)(log U)^(k−1)/[2·3^(k−1)(k−1)!]. Multiplying by the asymptotic for Ψ(T/U) recovers exactly the joint coefficient 2H/[6^(k−1)((k−1)!)²]. This is a compatibility check between the two asymptotic regimes, not a pointwise bound or an independent uniform-in-c convergence rate.