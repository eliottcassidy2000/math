# The twin triangle can be read using only off-diagonal radix pairs

The [middle-radix normalization](https://github.com/eliottcassidy2000/math/blob/6275632ce20662b6c5e56a9c00dabf5076a1137d/research/hardy-littlewood-middle-carry-arbitrary-prime-tuples.md) uses the valuation weights of one marked integer. Choose instead two distinct fixed offsets d,e, neither a tested prime offset. For twin starts use d=1,e=3. Put Y=exp(sqrt(log X)) and use the band Y<ℓ≤X/Y of prime radices. Write
```
w_d(n;ℓ)=v_ℓ(n+d) log ℓ,   C_d(n)=Σ_(ℓ in band) w_d(n;ℓ).
```
Fix a sufficiently large constant starting point so all marks are positive, and omit earlier starts throughout.

There is an unconditional normalization even if we throw away **all same-radix reports**, including for two *different* twin starts. Define T(X) by summing w_d(n;ℓ) w_e(m;r) over n<m≤X, both twin starts, and over ℓ≠r in the band. Then
```
T(X)/(log X)^2 = binom(A(X),2) + O(X²/(log X)^(9/2)).
```
In particular T(X)∼(log X)²V(X)²/2 is equivalent to the earlier Hardy–Littlewood triangle-deficit target. The left side has only two distinct prime radices, and n,m are allowed to be arbitrarily close. No new prime main term is asserted.

## Why the deletion is safe

The one-mark estimate plus the upper-bound sieve gives, for each fixed mark d and L=log X,
```
Σ_(n twin ≤X) |C_d(n)/L−1| ≪ X/L^(5/2).
```
One can take n>X/L^4, where log(n+d)=L+O(log L); the shorter prefix has ≤X/L^4 integer sites, which is already negligible. On the remaining interval the missing radix weight sums to O(X/L^(3/2)) by the one-mark estimate. The upper bound C_d(n)≤log(n+d)≤L+O(1) ensures replacing both factors on n<m costs O((X/L²)(X/L^(5/2))). This proves the formula before deleting same-radix reports.

For one radix ℓ, both starts in a same-radix report must lie in their individual residue classes n≡−d and m≡−e mod ℓ. Even without testing primeness, each class contains at most X/ℓ+1 sites and each weight is at most L+O(1). Thus the diagonal removed after division by L² is bounded by
```
O( Σ_(Y<ℓ≤X/Y) (X/ℓ+1)^2 ) = O(X²/Y).
```
For the last inequality it suffices to sum over all integers, since X/ℓ≥Y, so the term in parentheses is at most 2X/ℓ. This is smaller than the claimed error. Twin-count nonnegativity and V(X)≍X/L² now give the equivalence.

There is also a one-start variant: w_d(n;ℓ)w_e(n;ℓ) is identically zero in the same band once Y>|d−e|. The two radix constraints for any surviving ordered pair ℓ≠r combine into a **single** marked residue class modulo ℓr by CRT. The average normalized bilinear read differs from A(X) by O(X/L^(5/2)). This is the useful part of the digit-table analogy: the mark, prime radix, and valuation depth can be pooled only after the exact congruence is fixed. Neither the finite Armstrong counts nor this deletion estimate supply the needed off-diagonal distribution.
