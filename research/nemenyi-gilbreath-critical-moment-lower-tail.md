# Lower tail of the critical random-shore moment

Let Y be the [random-shore limit](https://github.com/eliottcassidy2000/math/blob/f71cfe9589e6ea4ffb7042d62dd2645b0b8691fe/research/heraclitus-gilbreath-critical-moment-random-shore-limit.md) of the [trimmed second moment](https://github.com/eliottcassidy2000/math/blob/b041c95604d4063f144a395f9bfd43d34206cae5/research/nemenyi-gilbreath-thin-shore-critical-second-moment.md). The essential infimum 1 has a logarithmically thick lower tail. For ε tending to zero, put L=log(1/ε). Then

    Pr(Y ≤ 1+ε) = e^(−γ)/(L+log L) + O(L^(−2)).

In particular the coefficient of (log L)/L² after expansion is −e^(−γ). It is the extra harmonic weight on a single divisor that moves the relevant least-prime cutoff from ε⁻¹ to ε⁻¹ log(1/ε).

## One prime forces the obstruction

In the independent geometric valuation model V, put y=ε⁻¹ L, and let R_y be the event that no prime p≤y divides V. If p≤y divides V, its contribution at k=p in Y−1 is at least e h_{p−1}/(2p), because every finite or infinite product of the factors 1−p⁻² is at least the elementary telescoping product Π_{j≥2}(1−j⁻²)=1/2. Since h_{p−1}≥log p and log p/p decreases for p≥3, this is at least e log y/(2y)>ε for y sufficiently large. The case p=2 gives a positive absolute bound. Therefore {Y≤1+ε}⊆R_y.

## Conditional remainder after excluding small primes

Under R_y, the divisibility probability for a y-rough integer k is still 1/k by independence of the remaining valuations. The factor in the summand is at most one. Consequently the conditional mean excess is at most e Σ_{k>1, least prime factor >y} h_{k−1}/k². The prime terms sum to O(1/y): by Mertens' first theorem each dyadic block has Σ(log p)/p=O(1), and each block supplies an extra reciprocal factor. Composite terms start beyond y², so their contribution is at most the integer tail O(log y/y²). Markov's inequality yields

    Pr(Y>1+ε | R_y) = O(1/(εy)) = O(1/L).

Finally Mertens' prime product gives Pr(R_y)=e^(−γ)/log y·(1+O(1/log y)); these classical estimates are recorded in [Lichtman's Mertens paper, Theorem 1.1 and the quantitative product in Section 4](https://arxiv.org/pdf/2002.03361). The two event inclusions with their conditional error give the claimed expansion. The law describes uniform integer shore sizes in the finite matching model, not prime gaps.
