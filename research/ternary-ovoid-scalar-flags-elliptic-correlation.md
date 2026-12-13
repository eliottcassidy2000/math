# The zero-free ternary seam hides an elliptic scalar-label correlation

Use the [characteristic-three zero-free ovoid chart](https://github.com/eliottcassidy2000/math/blob/7cf0ab636fd1560f596a04ae5ab8e3cee1445fcf/research/ternary_seam_zero_mask_ovoid_optimum_20261213/README.md) over F_Q, Q a power of 3, with nonsquare mu. Its scalar edge label in direction (a,b,c) at a uniform address is
```
E_c=(L−c)^2−nu,   L=ay−bx,   nu=(a²−mu b²)^2/mu.
```
Here (a,b) is assumed nonzero, so nu is a nonzero nonsquare, L is uniform, and no label vanishes. Thus the zero flag is constant, yet the quadratic character of the scalar is not constant.

**Parallel horizontal directions.** Fix (a,b) and compare distinct vertical increments c,c'. Put delta=c'−c and let C_delta be the smooth completion of
```
v² = (t²−nu)((t−delta)²−nu).
```
This is a genus-one curve with two rational points at infinity. Its two quadratic factors have no common root: a common root would force delta=0 or delta=±2 sqrt(nu), neither possible here. The two rational infinity points follow from the monic quartic; either can be chosen as origin. With a_Q=Q+1−#C_delta(F_Q), the exact covariance is
```
Cov(chi(E_c),chi(E_c')) = −(a_Q+1)/Q − 1/Q².
```
Indeed each character has mean −1/Q: the conic v²=t²−nu has Q−1 affine points by factoring (t−v)(t+v)=nu, so the character sum is −1. The product character sum equals #C_delta−Q−2 by counting affine points and then adding the two infinity points. This proves the covariance and, via the Hasse bound, gives |Cov|<=(2 sqrt(Q)+1)/Q+1/Q². Reference for the standard elliptic-curve bound: [MIT 18.783, Hasse's theorem and Frobenius](https://math.mit.edu/classes/18.783/2017/LectureNotes8.pdf).

**Independent horizontal directions.** If (a,b) and (a',b') are linearly independent, their L registers are independent uniform field elements at the same address. Their two scalar quadratic characters are therefore exactly independent, regardless of vertical increments. This is independence of the specified scalar reads, not of individual oriented edges.

**The 27-row case.** At Q=3 each such read across t has values {+1,−1,−1}. Distinct vertical increments cycle that word, so the product sum is −1, a_3=0, covariance −4/9 and correlation −1/2. Independent horizontal directions instead have zero covariance. The zero/nonzero masks of all these reads are identical.

This is a finite exact dictionary between a hidden scalar observable and an elliptic point count in one characteristic. It supplies no cross-prime descent or absolute-shtuka construction.
