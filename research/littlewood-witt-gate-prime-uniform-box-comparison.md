# A prime-uniform continuum bound for the two-slot Witt dimension gate

The [midpoint identity at every depth](https://github.com/eliottcassidy2000/absolute-shtuka/blob/935d5126b022c3bfeaaeb9af26b976ed270c2808/sources/effective-ridout-midpoint-prime-infinity-all-depths.md) gives the exact answer at e=2v. Away from the midpoint there is also an explicit continuum comparison, uniform in the prime and valid at every depth r≥2. It estimates the integer dimension gate even when the exact minimizing prime moves.

Write P=p^(r−1), m=r−1, Δ=1/P and a_j=p^j/P for j=1,…,m. Let s=sum a_j, B=Δ·product a_j and V(E,z) be the volume of
```
0 ≤ u ≤ E,  u < z,  x_j,y_j ≥ 0,
Σ x_j ≤ u,  Σ y_j ≤ E−u .
```
Here z=∞ means no truncation. If A_p counts assignments of total weight eP in two slots and R_p restricts the first weight to <vP, then
```
V(e,v) ≤ B R_p ≤ V(e+2s+Δ,v+s) ≤ V(e+4,v+2),
V(e,∞) ≤ B A_p ≤ V(e+2s+Δ,∞) ≤ V(e+4,∞).
```
The additive errors are absolute: 2s+Δ<4 and s<2 for all p≥2, even as r increases.

## Exact box comparison

An assignment of first weight t has a base address (t/P,a_1 i_1,…,a_m i_m,a_1 j_1,…,a_m j_m), where i and j are the exponents of weights p through P. The two weight-one exponents are then forced and nonnegative. Replace every base address by the half-open box with sidelengths Δ in u and a_j in each of the two exponent coordinates. The boxes are disjoint. Every point in the original continuum region rounds down to such an address: the exponent sums round down to multiples of Δ and cannot exceed the new first weight or its companion. The strict cutoff remains because v is a gridpoint. This proves the lower bounds.

On any box the first exponent sum is ≤u+s and the second is ≤e−u+s+Δ. Translate u to u+s and use total e+2s+Δ. The same translation puts the truncated bank inside u<v+s. This proves the upper bounds without estimating individual Witt carry patterns or taking p to infinity.

## Integer dimension threshold at fixed depth

Define F_r(x)=Pr(Beta(r,r)≤x), with value 1 above x=1. Integrating the two simplex volumes gives V(E,z)/V(E,∞)=F_r(z/E) and V(E,∞) proportional to E^(2r−1). Consequently
```
(e/(e+4))^(2r−1) F_r(v/e)
  ≤ R_p/A_p
  ≤ ((e+4)/e)^(2r−1) F_r((v+2)/(e+4)).
```
For fixed r this is F_r(v/e)+O_r(1/e), uniformly over p and 1≤v≤e/2. In particular fix integer d≥3 and define α=1/F_r^(-1)(1/d)>2. The strict test d R_p<A_p simultaneously at every prime has a threshold pinned to a bounded number of degree rungs around αv: for some constant C(r,d), every e≥αv+C passes and every 2v≤e≤αv−C fails. This follows from the strict positive beta density at 1/α and the displayed uniform error (outside a fixed relative neighborhood the limiting margin is bounded away from zero). No monotonicity inside that O(1) band is claimed. For example, at r=3 the cutoff for d=3 is e=αv+O(1), where 10α⁻³−15α⁻⁴+6α⁻⁵=1/3 and α≈2.44421. This is much nearer the midpoint than the [onset of the prime-2 minimum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3773c1e96d75077ee2624a3193dc6b2184e459bd/sources/effective-ridout-depth-three-exact-prime-two-switch.md) at slope 11/3. The estimate does not compare the actual marked polynomial spaces or give a global specialization map.

## Depth three, d=3: the switch is controlled by prime 11

The independent [all-prime first-order expansion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/645d52eefaf3e99c6e2c47df6db7504942c76a68/sources/effective-ridout-witt-all-prime-phase-diagram.md) sharpens the last example. The slope α lies strictly between the 11↔13 and 7↔11 slopes, 2+2/11+2/13 and 2+2/7+2/11 respectively. Thus 11 is the unique worst prime throughout the bounded threshold band for large v. Put x0=1/α and
```
B11 = (1−2x0)(1+1/11+1/121) − 1/121,
δ11 = B11/(2x0) = ((α−2)(1+1/11+1/121) − α/121)/2.
```
Expanding their formula at e=αv+δ with δ bounded gives
`R_11/A_11−1/3 = F'_3(x0) x0 (δ11−δ)/e + O(e^−2)`.
So outside an O(1/v) neighborhood of αv+δ11, the strict d=3 test passes exactly on the upper side. One must not drop the exceptional neighborhood when rounding to integer degree. The box proof above is independent of that expansion and supplies a nonasymptotic inequality, including for variable depth.
