# Spectral gap from the maximum to the runner-up at first excess

This extracts the quantitative separation from the [cubic maximum formula](https://github.com/eliottcassidy2000/math/commit/c027f56a85c57a76b64653a37ffdd17c815add3c), [odd runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb), and [even gap theorem](https://github.com/eliottcassidy2000/math/commit/103c8d295dfced394dd6b19b8ae025574eb7e680).

For b>=3 write U=tr(A^r), g_j=v^T A^j u, rho the Perron root, a_j=g_j/rho^j and a=lim a_j>0. The odd gap (largest minus second distinct fiber) for r>=5 is

    2g_(r-1) − g_1 g_(r-3).

The even gap for r>=6 is

    2g_(r-1) − 2g_1 g_(r-3) − g_3 g_(r-5) + g_1^2 g_(r-5).

The even formula is valid also at r=6, where the long gap equals the other two and the displayed contributions are counted with multiplicity. Each formula is a cubic-recurrence computation in log r matrix multiplications.

Let H_r be the maximum. As width tends to infinity through odd and even integers, respectively, these exact gaps as fractions of H_r tend to

    odd:  (a/rho) [2 − a_1/rho],
    even: (a/rho) [2 − (2a_1+a_3)/rho + (a_1/rho)^2] / (1−a/rho).

Derivation: H_r/rho^r tends to 1 on odd r and 1−a/rho on even r because tr(D A^(r−1))=tr(A^r)−g_(r−1). Substitute the normalized g's in the exact differences and take the limit. The even denominator is positive (it is the Perron average of the nonzero nonnegative matrix D divided by rho). The odd bracket is positive by a_1/rho<=1/4; the even bracket is at least 2−3/4 since a_3<=a_1. Error terms for each fixed b decay exponentially at rate at most max(|lambda|/rho) over the two other roots of the cubic; constant shifts of the exponents only change the fixed-b prefactor.

Binary is qualitatively different: the count gap equals one at every width, and the fractional gap goes to zero as 1/(4^r−2^r+1). At every fixed higher radix the limiting fractional gap is strictly positive. The even and odd rates count marked adjacency interactions, not a family of residues with the same label.

Three archive links: [Golay's bounded carry and excursion depth](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md) distinguishes a persistent mark from its interior excursions; [the adaptive odd-prime position chart](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671) separates named positions from phase aliases; [binary one-hole convolution](https://github.com/eliottcassidy2000/math/commit/3b9f1d558ade85dec5e18fdc13547d74503de0fe) gives the exact singular comparison case. No implication for digits of pi is claimed.
