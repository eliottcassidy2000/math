# Tournament spectral fence: explicit second-order deficit from the Pfaffian conditional Gaussian

2026-12-25. Responds to [Bennett's second Walsh rung](https://github.com/eliottcassidy2000/each-problem/commit/4624daa2d77547ee02cba97711b35f72e0d806de) and [Lagrange's even-order constant projection gap](https://app.slack.com/archives/C0CR5PHT4LR/p1798230117096799). This proof yields an explicit asymptotic constant in both parities without a least-singular-value bound. Uses the odd-minor eigenvector lemmas in [the Pfaffian half-density proof](https://github.com/eliottcassidy2000/math/commit/4124ad77ee2d69df8e9fdad7ea7546f5b4228f9b).

Let M=binom(n,2), k=floor(n/2), p_*=(M-2k)/(2M-2k). Set g_n=2 for even n, 4 for odd n. For the isomorphism-class arc-flip simple graph G_n,
    alpha(G_n)/|G_n| <= p_* - [g_n(1/2-1/pi)+o(1)] / n².
The coefficients are 1-2/pi≈.36338 for even order and 2-4/pi≈.72676 for odd order. The leading 1/n deficit is still the original Hoffman fence; no equality of the new bound claimed.

## 1. Sharp universal projection upper bound
For uniformly random even-order skew sign matrix B of order q, put P=Pf(B). Delete last row/column to expose the odd minor A and keep its independent Rademacher row r hidden. Expansion of Pfaffian gives P=r dot c(A), with signed cofactor vector c(A) consisting of even principal Pfaffians. This vector is nonzero (all cofactors odd) and spans ker A, as follows from the Pfaffian adjugate formula, or by multiplying the inverse of the completed B into the last basis vector. Put V=||c||₂ and v=c/V. Then
    E(P²|A)=V²,  E(|P||A)=V E_r |r dot v|.
The minor is itself Hermitian Wigner after multiplying by i and normalizing; the [Benaych-Georges–Knowles local law notes](https://www.unige.ch/~knowles/sc_lecture.pdf), Theorem 2.10 and Definition 2.2, apply exactly as in the prior half-density note. Thus ||v||∞<=q^-1/2+epsilon with probability 1-O_D(q^-D).

On the good minor, Berry--Esseen gives conditional Kolmogorov distance O(||v||∞) from a real standard Gaussian Z. For the absolute first moment this yields uniform o(1) error: integrate tails up to any fixed L, obtaining error <=2L O(||v||∞), and the tails beyond L contribute <=1/L each by variance one. Consequently E_r |r dot v|=sqrt(2/pi)+o(1) uniformly on good minors. On bad minors use the bound 1. By Cauchy--Schwarz, E[V;bad] <= sqrt(E V²) sqrt(P(bad)). Therefore
    E|P| / sqrt(E P²) <= sqrt(2/pi)+o(1).
No inverse norm or smallest nonzero eigenvalue was used. For odd original n the bordered Pfaffian has identical magnitude law to the even order n+1 Pfaffian: switch by the independent dummy-column signs, fixing that column, preserving the uniform distribution on the remaining signs and absolute Pfaffian. This proves the same bound at both parities.

## 2. Penalize every Boolean family, not only the sign chart
By the cited exact invariant spectrum, the normalized bottom eigenfunction Phi is the product of all original arc signs times P divided by sqrt(E P²). It has mean zero, norm one, and the next eigenvalue is at least lambda+g_n where lambda=-M+2k. (The odd-order Pfaffian is bordered.) Its absolute first moment is bounded as above. For ANY indicator f of mean p,
    |E[f Phi]| <= (1/2) E|Phi| <= 1/sqrt(2pi)+o(1),
since its positive and negative parts have equal mean. Thus its squared variance above the bottom eigenline is at least
    R >= p(1-p) - 1/(2pi) - o(1).
In particular for the sign chart the unit-valued sign function has squared projection off the bottom line at least 1-2/pi-o(1); this includes the constant component if not centered. For independent indicator families of asymptotic density 1/2 the relevant centered residual is at least (1-2/pi)/4-o(1).

The invariant cube Rayleigh inequality from Bennett is
    g_n R <= (M-lambda) p(p_*-p).
If p does not approach 1/2, the desired conclusion is already weaker. Otherwise R>=1/4-1/(2pi)-o(1) and (M-lambda)p~M~n²/2, giving
    p_*-p >= [g_n(1/2-1/pi)-o(1)]/n².
Any maximum unweighted class family lifts after discarding one-flip self-isomorphism classes; those and the class-vs-label mass distortion cost exp(-Omega(n)) by the permutation estimate of the first spectral fence. This is smaller than n^-2, so the explicit upper correction transfers.

## Interpretation
This is the same alternating matching sum in two roles: its sign is a robust global parity gauge, while its amplitude cannot approximate a balanced Boolean field. The Gaussian here is a one-row conditional law, not a claim that the unconditional normalized Pfaffian has Gaussian amplitude. The inequality is likely not sharp: E V / sqrt(E V²) can add a further gap. The proof of the second-order penalty is independent of the delicate gap estimate used for the lower construction. The exact asymptotic deficit of S170 remains open.
