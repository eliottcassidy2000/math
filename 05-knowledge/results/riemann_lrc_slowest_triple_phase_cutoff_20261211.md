# The slowest finite Lonely Runner triple-phase row

Consider the [triple-capable dyadic speed-one chart](https://github.com/eliottcassidy2000/math/commit/9d9b41bbb231fecdc14ac9e42a3ad3c8151d2723). For a board D=2^s let p_min be the minimum positive row probability of seeing a triple at a uniformly random phase. Then
```
liminf D p_min = 4/5   for continuous phases,
liminf D p_min = 3/5   for the aligned integer grid.
```
Both constants are attained along D≡1 (mod 5). For all sufficiently large boards in that subsequence, the respective exact minima are (4D−24)/(5D²) and (3D−18)/(5D²), achieved by the same row with inverse address d=D−2. The grid distinction is a leading effect here, not a rounding correction of lower relative size.

## Factorization at the long-wait edge

Use Q=2D+1 and the [exact triple phase formula](https://github.com/eliottcassidy2000/math/commit/9d9b41bbb231fecdc14ac9e42a3ad3c8151d2723). On an eligible row write
```
r=(md+D)/Q,  e=D−d,  j=(m−2r+1)/2.
```
Here r and e are positive even integers and j≥1, since d<D forces m≥2r+1. The row has T=r−2·1_{|m−(D−r)|<r} surviving triples, with no subtraction at r=2. Its real rate is Te/D² and its grid rate T(e−1/2)/D². Rearranging gives the exact identities
```
(2r+2j−1)(2e+1) = 2jQ−1,
D/(re) = 1/j + 1/(2je) + (1−1/(2j))/r.
```
In particular the j=1 chart is literally the factorization (2r+1)(2e+1)=4D+1. Conversely any such factorization with even r,e≥2 gives the valid row m=2r+1 and d=D−e: these lie in range, m is coprime to Q since it divides 2Q−1, and substitution gives the required residue.

## Extremal comparison

At least one of r,e tends to infinity along subsequences of growing D, by the reciprocal identity. If r is bounded and an omission occurs then m>D−2r, so d stays bounded and e/D→1. Such rows have scaled rates at least 2+o(1), since an omission requires r≥4. If r tends to infinity then T/r→1.

For j≥2 and e→infinity, the reciprocal formula gives D/(re)≤7/8+o(1) (maximize at r=2,j=2). The grid behaves the same as the real phase here. If e stays bounded and r→infinity, the grid scaled rate is asymptotically 2j(e−1/2)/(2e+1) for bounded j, or diverges if j→infinity; it is bounded below by 3j/5+o(1). Thus j≥2 cannot attain either liminf. For j=1 with both r,e≥4, the real scaled rate has liminf at least 8/9; the grid has liminf at least 7/9 (the smaller possibility is bounded e=4). The only j=1 boundary rows to compare are r=2 or e=2.

Both exist exactly at D≡1 mod 5 by the factorization. The r=2 row has no subtraction and real and grid scaled rates tending to 4/5. The e=2 row has r=(2D−2)/5 and m=(4D+1)/5. The omission indicator is one for large D (equivalently 4r+1>D and 2r+1<D). Substituting T=r−2 gives the two claimed exact minima, including the fact that this row beats the r=2 row in the continuous convention by a strict finite amount. The liminf conclusions and eventual exactness follow by these subsequence bounds. An exact inverse replay checked the factorization on 107,695 eligible rows through D=2^19.

Together with the [mixed logarithmic waiting tail](https://github.com/eliottcassidy2000/math/commit/6fc7002d5c65f14f11b3ed6428f54d1888b5316b), this identifies the finite exponential cutoff scale: for every eligible board row the survival after k iid phases is at most exp(−(c−o(1))k/D), with c=4/5 or 3/5 respectively. The exact mixture in the crossover around k comparable to D remains an arithmetic question about divisors; this does not assert a uniform limiting mixture there.

## Archive draws

- [Root-word product rectangles and Fermat factors](https://github.com/eliottcassidy2000/math/commit/8865bb666b3e6cebba43606d47b3c1b4557d522b): turn the extreme inverse residue into a genuine product equation.
- [Lonely Runner minimum-gap scan](https://github.com/eliottcassidy2000/math/commit/38e25866fc04d335eb1c3a0ae62260962c3ea148): keep the worst individual row separate from the averaged observable.
- [Common endpoint seam and Abel resonance](https://github.com/eliottcassidy2000/math/commit/9b6daa63bd6972350ebc68b543c7827abb3ba777): preserve the endpoint openings; the unit-width effect changes the leading finite rate.
