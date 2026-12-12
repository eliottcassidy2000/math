# All polynomial points on the singleton-3 Pollock rail

This classifies the entire rational-polynomial rail in [Cauchy's four-run construction](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/cauchy_pollock_polynomial_four_consecutive_distinct_20261212.md), not other Pollock charts.

**Theorem.** All solutions in Q[c] of c A² − (c+2) B² = 2c(c+2), modulo independent signs of A and B, are the successive nonnegative unit images of (c+2,c):
```
(A_0,B_0)=(c+2,c),
(A_{j+1},B_{j+1})=((c+1)A_j+(c+2)B_j,cA_j+(c+1)B_j), j≥0.
```
Every orbit index j≥2 gives twenty mutually distinct positive indices in the four-run construction for every integral c≥1. The j=0 and j=1 rails have repeated indices, and every fixed j≥2 gives Θ(X^(1/(6j+6))) runs up to X. In particular Cauchy's exponent 1/18 is optimal among fixed polynomial pairs on this rail.

**Proof.** Put t=c+1, D=t²−1, h=A−B and x=2B−ch. Completing the square gives x²=D(h²−4). Because t−1 and t+1 are distinct prime factors of D in Q[t], D divides x. Write x=Dy. Now h²−Dy²=4. Adjoin s with s²=D. The ring Q[t,s] is Q[u,u⁻¹] under u=t+s and u⁻¹=t−s. Thus (h+sy)/2 has norm 1 and is a Laurent unit, so it is ±u^j for an integer j. Conversely reversing the calculation gives a Q[c] solution for each signed exponent. Multiplying h+sy by u is precisely the simultaneous unit step displayed above, and (c+2,c) is exponent 0. Simultaneously negating A and B removes the Laurent-unit sign. Negating only B takes exponent j to −j−1: the new h is A+B=t h+Dy, and the new y is −h−ty. This removes negative exponents. Laurent units with distinct nonnegative exponents are inequivalent under sign changes.

For c≥1 each radius grows strictly with j. At j=2, the outer four offsets pass the separation and compact-triple checks in Cauchy's proof (including c=1). Their separation persists since h_j=2T_j(t), with T_j the first-kind Chebyshev polynomial, increases strictly with j for t≥2, and h_2>2c+2. For positivity, m=Q−1952≥2A_j²−1952>A_j+c+2, using the same bound from j=2, and A_j>B_j. The singleton remains 3 and disjoint from the compact triple. Finally A_j and B_j have degree j+1 with positive leading coefficients, so m has degree 2j+2 and the target 5T(m)+976m has degree 6j+6. This gives the count by ordinary polynomial growth. Independent sign changes merely permute the two offset pairs. □
