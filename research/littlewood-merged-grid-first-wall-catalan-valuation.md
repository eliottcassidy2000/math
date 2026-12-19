# Merged grid clocks: the first far wall is an exact Catalan defect

This extends the [dyadic 3×7 and 7×7 rank comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/3c6d190c641e4a7dec926ca14a91aada81254e3d/abstract-concepts/moonshine-separate-axes-and-diagonal-moment-collapse.md) to arbitrary side lengths at the first wall. For the path grid with n≤m sites on its sides, let M_k count k-step corner returns under the single sum of the two unit adjacency operators. Let C_r be Catalan numbers. Then
```
M_(2r) = C_r C_(r+1)           (0 ≤ r < n),
M_(2n) = C_n C_(n+1) − 1      (n < m),
M_(2n) = C_n C_(n+1) − 2      (n = m).
```
Thus a strict rectangle has its first positive odd-valued moment at order 2n, and its full Hankel rank mod 2 is at least 2n. On a square, the exact valuation of the first wall moment is:
```
n=1: the moment is zero;
n=2: v₂=3;
n≥3 of the form 2^a−1: v₂=2;
all other n≥3: v₂=1.
```
In particular at the protected 7×7 wall the magnitude is invisible mod 4 but visible mod 8. In contrast, 3×7 is already visible mod 2 at order 6.

## Keep the first illegal path rather than merging the walls

Before a far wall is hit, shuffle Dyck paths of semilength i and r−i. The classical quarter-plane count, also obtainable by the [Dyck shuffle and Vandermonde method](https://igm.univ-mlv.fr/~fpsac/FPSAC02/ARTICLES/BousquetMelou.pdf#page=2), is
```
sum_i binom(2r,2i) C_i C_(r−i)
= (2r)!/[r!(r+2)!] * sum_i binom(r,i) binom(r+2,i+1)
= C_r C_(r+1).
```
At length 2n, any excursion reaching the first forbidden coordinate n must spend all its steps on that coordinate and must go monotonically out and back. Hence there is exactly one forbidden excursion per side of length n, and the two excursions are distinct on a square. This is an integer subtraction, not just an XOR.

Write s₂(x) for binary digit sum. Legendre gives C_j odd iff j=2^a−1 (including j=0). Thus the product is even for every r>0. Odd-order moments vanish by bipartiteness. On a strict rectangle mod 2 the entries of the Hankel block on indices 1,...,2n−1 vanish below the first nonzero anti-diagonal i+j=2n, which has ones along it, so that block is invertible. Adding index zero adds an independent row and column since M_0=1 and M_1,...,M_(2n−1) vanish.

For the square, the product has valuation
```
v₂(C_n C_(n+1)) = 2 s₂(n+1) − 1 − v₂(n+2).
```
This is exactly one when n=2 or n=2^a−1: for odd n use v₂(n+2)=0; for even n, if n+1 has t trailing ones and u other ones the valuation is t−1+2u, with t≥1. When the valuation exceeds one, subtracting two gives valuation one. At n=2, M_4=8. At n=2^a−1≥3 put N=n+1 and C=C_(N−1), odd. The Catalan recurrence gives
```
C_(N−1) C_N − 2 = 2*((2N−1) C² − (N+1))/(N+1).
```
The interior numerator is 2 modulo 4 since 4|N and C²≡1 mod 4, proving the second-bit loss exactly.

Integer walk enumeration checked 1,088 moments through n=16 and m=18. This is a first-hit analogue of the Young-boundary work: both axes can individually hit a wall while the merged parity reports nothing, and the first surviving integer bit depends on whether the two wall lengths coincide. It does not transfer a prime-gap estimate or prove Gilbreath's conjecture.
