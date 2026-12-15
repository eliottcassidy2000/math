# Equal-discriminant realization of the rank-eight Smith alias

The [sorted-order construction](https://github.com/eliottcassidy2000/math/blob/28d3cd796e5aa2ecb6a99b8ead6c998bf0359a8b/research/marked-smith-arbitrary-exponent-lists-common-number-field.md) realizes any determinant-matched pair at the original rank, but sorting need not preserve equal order discriminants. The rank-eight 3/2 alias *does* admit equality at the same rank by changing the cyclic arrangements, not the multisets.

Work in K=Q(α), α⁸=3·2¹⁵. Given weights w₁,…,w₈ summing to 15, write A_i=w₁+⋯+w_i and take the basis e_i=α^i/2^(A_i), 0≤i<8. There is an exact criterion:

> The basis gives an order if and only if, for every 1≤j<8, its prefix of length j has least weight among all cyclic windows of length j.

Indeed the product e_i e_j has coefficient 2^(A_((i+j) mod 8)+15 floor((i+j)/8)−A_i−A_j), times 3 when it wraps. The exponent condition says exactly that the window of length j beginning at i has weight at least A_j. With this criterion the determinant of the basis relative to the original power basis is 2^(−Σ A_i). Thus matching the single weighted prefix area matches order discriminants; this area depends on arrangements discarded by the one-step multiset.

For the alias choose
```
w+ = (1,1,1,1,2,4,1,4),  prefixes (0,1,2,3,4,6,10,11);
w− = (0,0,0,3,3,3,3,3),  prefixes (0,0,0,0,3,6,9,12).
```
Both prefix areas are 38. For w+ the minima of cyclic length-1 through length-7 sums are 1,2,3,4,6,10,11; for w− they are 0,0,0,3,6,9,12. Thus both pass the order test and both have discriminant equal to the power-basis discriminant divided by 2^76. They coincide away from 2. The one-step lists are as in the source, and evaluation at 3/2 agrees: 5(3/2)+(3/2)²+2(3/2)⁴=3+5(3/2)³. The full one-step Smith spectra remain different.

This preserves the primitive mark, norm, rank, and order discriminant, plus the chosen rational alias, simultaneously. It does not assert that the spectra still alias at the other powers or that either order is the source's actual quotient.
