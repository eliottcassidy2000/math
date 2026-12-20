# Marked cap bits can use the actual path's loss budget

The [partial cap-bit test](https://github.com/eliottcassidy2000/math/blob/f34e67517c5d7a72dba00a70fa50c66c0adf290d/research/gilbreath-depth-nine-partial-cap-bits-bound-ten.md) uses a universal site bound for each vertex of a comparison. A stronger test keeps all three bounds in the **same path and loss coordinates**. It yields real-cone bounds for the smaller of the two outer endpoint distances, normalized by δ=M−apex:

| Depth | Fixed site-constant test, T=20 | Path-adaptive test, T=20 |
|---|---:|---:|
| 9 | 10 | 10 |
| 10 | 460/27 | 400/27 |
| 11 | 607/23 | 875/43 |
| 12 | 238/5 | 35 |
| 13 | 894/11 | 1449/25 |

All columns are upper bounds, not claims of realizable extremizers.

## Coupled bit transport

Normalize the reverse loss vector to a probability vector by dividing by δ>0. Every read in the reverse ledger then carries a coefficient vector over the same n+1 labeled losses. For a bit-0 child z, let A,B,C be the provisional outward-parent, inward-parent, and old-child coefficient vectors, respectively. If the parents have opposite bits, their three actual distance-to-extreme readings sum to M. Thus, for δ<M/T, the parents have the **same** bit whenever
```
max_r(A_r+B_r+C_r) ≤ T.
```
The maximum is over one common loss index: it bounds the sum of the three readings on the simplex. As a second test one can add the separate bounds, taking the smaller of each coordinate's maximum coefficient and its [universal site constant](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md). Either test suffices. The bit-1 rebate remains unchanged and subtracts the marked deficit exactly when the inward parent is marked. These vector tests depend on the path, not on the actual loss values, so the coefficient bounds remain linear. If δ≥M/20 use M/2≤10δ instead; δ=0 follows from cap rigidity.

## Reproducible rational calculation

Use the linked partial-bit replay, replacing its scalar coeff(w,r) routine with a vector version: initialize every scalar, including each marked or sibling indicator, as the vector of its values for r=0,…,n. Compute all additions and subtractions componentwise, leaving the bit variables scalar. In the bit-0 test replace its three-K sum by:
```python
same = (
    max(x+y+z for x,y,z in zip(b[i], b[j], a[h])) <= T
    or min(max(b[i]), K(k+1,i))
       + min(max(b[j]), K(k+1,j))
       + min(max(a[h]), K(k,h)) <= T
)
```
For each path beginning with E, apply the original exact pair-segment diagonal test to the n+1 endpoint pairs from those vectors. Maximizing the resulting fractions and taking max with T/2 gives the table. The common-index sum is the same mechanism as the [shared first-hit budget](https://github.com/eliottcassidy2000/math/blob/f428ab7609ba6d853444d7ce1bfad5ecbcfd0524/research/euler-gilbreath-shared-endpoint-sperner-budget.md) at a different layer: optimize after wiring the named registers, not before. Synthetic real cones only; these are not prime wall bounds.
