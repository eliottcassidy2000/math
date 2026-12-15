# Two circular batches with pure erasures: closed coefficient and exact ten/twelve-run costs

Start with [Euclid's exact balanced-arc minimization](https://github.com/eliottcassidy2000/each-problem/blob/84394a1b27a550246d697ae40ff3196765262bd6/research/euclid-circular-two-batch-pure-erasures-all-orders-20261215.md). For 2r alternating runs and D−1 marked erasures, write T_r(D) for the adaptive two-batch report cost (repetitions allowed, no wrong replies). Its leading coefficient as D grows is the continuous envelope already identified in [Euler's reduction](https://github.com/eliottcassidy2000/math/blob/50a0641481c78b8d6bc8a5542560f6647b9862a3/research/gilbreath-all-circular-orders-two-batch-erasure-asymptotic.md). The envelope can be minimized explicitly.

## Closed leading coefficient

For r≥8 let k be the largest integer with k(2k−1)≤r, equivalently floor((1+sqrt(1+8r))/4). Then
```
lim T_r(D)/D = (r+2k²+2k)/(4k+1).
One best opening ratio is t/D = r/(4k+1).
```
For r=2,3,4,5,6,7 the coefficients are 4/3, 3/2, 8/5, 9/5, 2, and 91/43 respectively. With s=sqrt(r/2) and δ=k−s, the formula gives the sharper expansion
```
lim T_r(D)/D = s + 1/4 + (2δ²+δ−1/4)/(4k+1)
             = sqrt(r/2) + 1/4 + O(r^(-1/2)).
```

Indeed an even arc length ℓ=2j is dominated by ℓ=2j−1 because their final matching prices are both j. The remaining arc terms, including opening price, are A_j(x)=j+x[1−j(2j−1)/r], with x=t/D. The lines for k and k+1 have opposite weak slopes and meet at x=r/(4k+1). Both arc lengths occur for r≥8. As a function of j at this x the formula is a strictly concave quadratic with its real vertex at k+1/2, so just those two terms are maximal among arc terms. The no-survivor-tail line x does not exceed this maximum. The all-erased branch r+(1−r)x is dominated: x≥1 except when r=8, for which it is 16/9 versus the arc value 20/9. Thus one gets both the lower certificate and an attaining x. The six small-r values follow by evaluating the same envelope: active lines can be chosen as full/one-gap for r=2,3,4, one/three-gap for r=5, flat three-gap for r=6, and full/three-gap for r=7.

## Exact integer schedules at ten and twelve runs

At ten runs the exact answer is ceil(9D/5), except D=1 and D=3, when it is one larger. For D=5q+j with q≥1 choose the balanced opening size t=5q plus respectively 0,0,2,2,2 for j=0,1,2,3,4. In Euclid's formula the only nonredundant lines are
```
t, 5D−4t, D+t−floor(t/5), 2D+t−2floor(3t/5).
```
Substitution bounds all four by ceil(9D/5). The continuous minimum gives the matching integer lower bound. For D=1,2,3,4 the arc formula gives 3,4,7,8 (only openings with t≤the claimed budget need checking).

At twelve runs the exact answer is 2D for **every D≥4**, including odd D. For D=1,2,3 it is 3,5,7. The three-gap term always forces ≥2D. Choose even t=2ceil(D/2). The all-erased term is absent. The one-gap term is at most 2D since floor(t/6)≥t−D. The three-gap term is exactly 2D; the five-gap term is no greater since 3floor(5t/6)≥2t for every even t≥4, and 2t≥D+t. The even arc terms are again dominated by the preceding odd ones. Direct substitution at the finitely many t≤7 gives the three exceptional small-D costs.

These results apply to repeated binary interval reports in the pure-erasure model, not to persistent physical label faults or the arithmetic of prime differences.

## Uniform rounding, and an exact progression at every larger order

The closed minimizing ratio improves the additive rounding bound to O(sqrt(r)) uniformly in D for r≥8. Set t=ceil(Dx) with x=r/(4k+1). A surviving-arc term can be positive only for ℓ<rD/t≤4k+1, since D is integral and floor(tℓ/r)<D iff tℓ/r<D. The floor then costs at most ceil(ℓ/2)≤2k extra reports. Each unrounded tail term is nonincreasing in t, while the opening round-up adds less than one. The all-erased term incurs no arc rounding. Thus, if a_r denotes the exact continuous coefficient,
```
  a_r D ≤ T_r(D) ≤ ceil(a_r D)+2k .
```
If D is a multiple of 4k+1, then t=Dx is a multiple of r, all arc rounding vanishes, and T_r(D)=a_r D exactly. This supplies one integer-exact progression at every larger order, not only at ten or twelve runs.
