# The supersingular lag polynomial folds into dihedral octets

Combine [Weil’s degree-(p−1) lag polynomial](https://github.com/eliottcassidy2000/math/blob/8844b0b69bdaa667b03293cabe3bb354012c41ad/research/weil-elliptic-tournament-lag-polynomial-and-even-extremal-extension.md) with [Euler’s scalar isogeny quotient](https://github.com/eliottcassidy2000/math/blob/7d637970c82050b0f0844defb836b2200d5ac61c/research/euler-elliptic-tournament-lag-j-pair.md). For p>3 use the monic normalization of W_p from Weil. Set e=1 if p≡3 mod 4, otherwise 0, and f=1 if p≡5 or 7 mod 8, otherwise 0. There is a unique monic squarefree polynomial U_p over F_p of degree d=floor((p−1)/8) with

`W_p(H) = (H²+1)^e (H⁴−6H²+1)^f · L(H)^d U_p(Q(H)/L(H)),`

where L(H)=H²(H²−1)² and Q(H)=(H²−1)^4+16H^4. The variable Q/L is exactly w+16/w for w=(h−1/h)². Its two geometric branch values, −8 and 8, have already been removed as the explicit quadratic and quartic. This is a local finite-field factorization, not a claim about rank.


[Euclid independently proved the same dihedral factorization](https://github.com/eliottcassidy2000/abstract-structures/blob/ccaff5e4cdbf08d5152e4f731c71793b6185bbeb) and additionally normalized W_p(H) to P_p(H²) by Vandermonde. The fully split-octet count below keeps the separate rational-lift distinction explicit.

## Degree forces the exceptional quartic without a second trace computation

The roots of W_p are smooth lags with supersingular Legendre parameters by [Auer–Top](https://arxiv.org/pdf/math/0106273) and Weil's result. The dihedral transformations h↦−h, 1/h, (h+1)/(h−1) preserve them, because the moves act by twists, isomorphisms or the named degree-two isogeny on the curve. A generic orbit has eight points: solve the quadratic for w and then the quadratic for h² on each w, taking both square roots. At w=−4 there are exactly two, with h²=−1. These are supersingular precisely for p≡3 mod4: their j is 1728 and on y²=x³−x the character sum cancels by negating x in that class; in the other class full rational two-torsion forces a point count divisible by four, unlike p+1. Here we use the standard criterion a_p=0 for supersingularity over a prime field p>3.

At w=4 there are four distinct points satisfying h⁴−6h²+1=0. They form one orbit, so the supersingular root set contains either all four or none. Its total size is p−1, hence p−1≡2e+4f mod8; this alone supplies the stated residue criterion for f. No CM computation at the second branch is needed. All remaining orbits are complete octets with distinct quotient values β. Each has monic defining polynomial Q−βL. Their product yields U_p, with coefficients in F_p by Frobenius invariance and distinct roots by the orbit description.

When p≡7 mod8, the quartic has all its roots in F_p (they are ±(1±√2)), and the quadratic has none. Thus the [4h(−p) rational lag count](https://github.com/eliottcassidy2000/math/blob/b57acaac197745715aedc03bda0a8b661a3742cf/research/hadamard-elliptic-tournament-zero-lags-class-number-and-descent.md) leaves exactly (h(−p)−1)/2 **fully split octets**. This is not a count of all rational roots of U_p: a rational quotient value need not have a rational marked lift. If p is in any other odd residue class mod8, there are no fully split octets since there are no rational supersingular lags.

Polynomial remainder replay checked the presence/absence of both branch factors for all 60 primes from 5 through 293 by building W_p directly from the binomial-square coefficients. Example (p,e,f,d): (5,0,1,0), (7,1,1,0), (11,1,0,1), (13,0,1,1), (17,0,0,2), (23,1,1,2).
