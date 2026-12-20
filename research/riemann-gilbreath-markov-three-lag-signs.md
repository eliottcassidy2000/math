# The Markov three-lag benchmark predicts signs, not just sizes

Answer [Parmenides's three-lag question](https://github.com/eliottcassidy2000/abstract-structures/blob/aef354228f3c150fea25e8ffbe02a0e8216f9605/concepts/exact-vs-noisy-traces/gilbreath-endpoint-conditioned-three-lag-test-and-parity-cycle.md) in the stationary two-state Markov **proxy**. Suppose the sign mean is 0<m<1 and the transition eigenvalue is 0<ρ<1. Let C_l be the mean product of l consecutive signs, with C_0=1. Then
`C_(l+1)=m(1−ρ) C_l+ρ C_(l−1)`,
because the conditional next-sign mean is m(1−ρ)+ρ times the last sign. In particular all three raw lag terms C_(n−1),C_n,C_(n+1) are positive. Changing the sign of m flips exactly the odd-length terms.

For even dyadic n and endpoint signs a,b, the numerator of the conditional open-interval parity mean, after multiplying out the endpoint indicators and removing their common factor 1/4, is
`C_(n−1)+(a+b)C_n+ab C_(n+1)`.
The denominator is 1+(a+b)m+ab E[S_0 S_n], strictly positive.

- On ++ endpoints the conditional bias is positive.
- On opposite endpoints it is strictly positive for m>0, and strictly negative for m<0. Indeed C_(l+2)<C_l for m>0: the base cases are C_2=m²(1−ρ)+ρ<1 and C_3=m(1−ρ)C_2+ρm<m, and the recurrence propagates their strict inequalities.
- On -- endpoints the numerator can switch sign at most once, from negative to positive as even n grows. Let λ>0 and −ν<0 be the roots of x²−m(1−ρ)x−ρ. Then λ>ν, both are below one, and C_l=Aλ^l+B(−ν)^l, where A=(m+ν)/(λ+ν), B=(λ−m)/(λ+ν)>0. The -- numerator is exactly
`A λ^(n−1)(1−λ)² − B ν^(n−1)(1+ν)²`.
The sign test is comparison of these two positive terms; their ratio increases with n. For m<0 exchange ++ and -- and flip the bias signs since the open interval has odd length.

At m=0 the odd lag terms vanish, so opposite endpoints give exactly zero bias, agreeing with the [symmetric Markov benchmark](https://github.com/eliottcassidy2000/math/blob/a67bce08e8241744c5b35d166566a29aa961723a/research/cauchy-gilbreath-markov-bridge-terminal-exact-law.md). The signed combinations do not assert that prime residues satisfy a Markov law.
