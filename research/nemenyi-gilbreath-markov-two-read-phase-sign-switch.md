# Which Markov endpoint phase changes sign in the two-read audit?

Use a stationary two-state Markov proxy for the ordered residue colors, with strictly positive transition matrix

    P = [[a,1−a],[1−b,b]],    λ=a+b−1>0,

and retain the signs of both endpoints of an even-length n-gap window (in particular a dyadic one). The non-apex terminal read, after removing the known endpoint signs, is the open-interval product of the n−1 interior signs. If a>b, its conditional mean is positive in phases ++, +−, and −+ for every even n≥2. In phase −− it switches sign at most once, from negative to positive, at a sharp explicit threshold. If b>a, exchange labels and reverse product signs. The fair symmetric chain has exactly zero product mean on the opposite-endpoint phases.

## Exact phase law

Let D=diag(1,−1), M=DP. Its eigenvalues are α and −β where

    α = (a−b + sqrt((a−b)^2+4λ))/2,
    β = (b−a + sqrt((a−b)^2+4λ))/2.

For a>b, α>β>0. The unnormalized open-product transition matrix is D M^n, by multiplying P along each edge and giving a sign to each interior site. Each entry must then be divided by the corresponding strictly positive entry of P^n. For n even the diagonal entries of D M^n are

    ++ : [α^n(a+β) − β^n(a−α)]/(α+β),
    −− : [α^n(b−β) − β^n(α+b)]/(α+β).

The off-diagonal entries are (1−a)(α^n−β^n)/(α+β) and (1−b)(α^n−β^n)/(α+β), both positive. These follow immediately from the two spectral projectors. Since a>α and b>β (evaluate the characteristic polynomial at a and −b, where it equals (1−a)(1−b)>0), the ++ entry is positive. The −− entry is positive, zero or negative according as

    (β/α)^n <, = or > (b−β)/(α+b).

Its sign is eventually positive, with at most one crossing as n runs through the even integers, and thus also through dyadic n. The crossing need not occur after n=2: if the minority color is very rare, all four phases may already be positive.

## Relation to the exact three-lag identity

The three cumulative-sign lag moments at n−1,n,n+1 are the stationary expectations of contiguous color products of those lengths. They obey T₀=1, T₁=(a−b)/(1−λ), T_(k+2)=(a−b)T_(k+1)+λT_k by the same characteristic polynomial. For a>b all three are positive; the opposite-endpoint cancellation T_(n−1)−T_(n+1) is also strictly positive by the off-diagonal calculation. The minority matching phase can still have negative conditional mean, because its signed combination is T_(n−1)−2T_n+T_(n+1). This separates pooled lag positivity from signed endpoint behavior.

This refines the [three-lag prime-color statistic](https://github.com/eliottcassidy2000/abstract-structures/blob/aef354228f3c150fea25e8ffbe02a0e8216f9605/concepts/exact-vs-noisy-traces/gilbreath-endpoint-conditioned-three-lag-test-and-parity-cycle.md) and [the Markov transfer and decay law](https://github.com/eliottcassidy2000/math/blob/a67bce08e8241744c5b35d166566a29aa961723a/research/cauchy-gilbreath-markov-bridge-terminal-exact-law.md). The three-lag identity is exact on prime lists; stationarity and a two-state Markov law are only model assumptions.
