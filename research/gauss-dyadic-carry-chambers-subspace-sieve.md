# Shortest dyadic carry chambers have exponent one, not two

This extends the repository's [marked growing sandwich sieve](https://github.com/eliottcassidy2000/math/commit/41687579f318080982e4c11b93888a40460c3c00), keeping its six forms 2u±1,4u±1,8u±1. The number K of observed carry levels is allowed to grow independently of those six forms. The new ingredient is Schlickewei's [p-adic Subspace Theorem](https://www.sciencedirect.com/science/article/pii/0022314X77900737). This improves the resolution exponent, not the outcome of the primality sieve.

## Exact chamber width

Take α=(√5−1)/2 and work on the circle E mod 1. Level i, 0≤i≤K, consists of the cuts E=(α−j)/2^i mod 1. Level 0 is the endpoint of the interval chart. The shortest chamber has length
```
g_K = 2^(−K) min_{1≤h≤K} ||(2^h−1)α||.
```
For i<j the nearest pair from the two levels are at circular distance 2^(−j)|| (2^(j−i)−1)α ||: after scaling by 2^j the integer offsets range over every class mod 2^j. The shortest circular gap is the smallest pair distance. For each lag h the smallest available distance is at j=K, and same-level spacing is at least 2^(−K). This also proves the expression in the interval chart.

For every ε>0 the lag minimum is ≫_ε 2^(−εK). Indeed put v_h=(2^h,1,m_h), where m_h is the nearest integer to (2^h−1)α. At infinity use the independent linear forms (X,Y,αX−αY−Z); at 2 use (X,Y,Z). Their absolute-value product is at most ||(2^h−1)α||, since 2^h and |2^h|_2 cancel. Infinitely many errors <2^(−εh) would put infinitely many v_h in one proper rational subspace, by the theorem with exponent ε/2 and height ≍2^h. A nonzero rational relation A·2^h+B+C·m_h=0 on that subsequence gives A+Cα=0 by division by 2^h and passage to the limit; irrationality forces A=C=0, and then B=0. This is impossible. Absorb the finite exceptional lags into the constant. Thus
```
2^(−(1+ε)K) ≪_ε g_K ≤ 2^(−K).
```
In particular this use of the theorem does not need normality of the binary expansion of α, and the bound need not be effective.

## The marked six-form sieve almost doubles its carry horizon

For each fixed 0<δ<1 and K≤(1−δ)log₂X choose ε=δ/(2(1−δ)). Then X|J|≫_δ X^(δ/2) for every chamber J. The prior sieve proof applies with sum of absolute remainders O(D² log^6(2X)) and D=X^(δ/8). It remains negligible relative to X|J|V(z) at both z=exp(√log X) and z=X^β for sufficiently small fixed β depending on δ. Therefore the same uniform asymptotic in the first case and uniform positive lower bound in the second hold up to every fixed fractional margin below log₂X, in place of half log₂X. This depth scale cannot be increased by a fixed factor above one for full occupancy: the partition has 2^(K+1)−1 chambers but there are at most X seed integers in the window. Survival at a polynomial sieve level yields bounded-factor flanks, not six primes.

## What the automaton and marked tiling can preserve

Split the phase into unit-circle coordinates. A level-i cut is precisely where the shifted binary tail {2^i E} crosses α. The left-shift rule exposes the next tail, and comparison with the fixed binary address of α is lexicographic. This makes the picture the cut hierarchy of a shift with a threshold, not a finite local automaton for converting Zeckendorf digits into Pascal digits. For any fixed η>0, taking m=ceil((1+η)K) binary bits for large K makes the mesh finer than g_K (use ε<η). Every carry chamber then contains a dyadic sample strictly inside it. Phase cells on which the comparison could still be ambiguous lie among the cells containing some cut; their total length is O(2^(K−m)). This gives both an exact representative per chamber and a separate error region for binning arbitrary phases.

This is complementary to the [Zeckendorf–Pascal obstruction and marked chord embedding](https://github.com/eliottcassidy2000/math/commit/2e8ef5861d1085833db97fcf9fa16fca479a8e0f): use the chamber representative or its binary address as a marked input, and preserve the independent output tape on extensions of the fixed spine. On a binary difference sea the boundary propagation is Pascal XOR. The [one-spike arrival theorem](https://github.com/eliottcassidy2000/math/commit/74ad372ae8fbf3f865706892a33cb0c05c9ed0ad) says why one must keep its weight, not just its apex parity. The carry theorem supplies uniform quantitative resolution for those rotation inputs under a growing sieve. It does not show actual prime-gap rows are such inputs, or give the missing magnitude estimate for Gilbreath.
