# The fixed first moment sharpens the Project Zeros transport envelope

The [paired Project Zeros estimate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff7f84fa88e5b4d1174d03ff21dfd20acbe3756e/sources/heraclitus-project-zeros-sharp-joint-transport-second-moment.md) gives a sharp second-moment bound when the common first moment is allowed to vary. Keeping that common first moment at a specified location makes the bound strictly stronger away from the window midpoint.

Let the coupling have total mass κ>0 and both coordinates in [a,b], with width L=b−a>0. The two means coincide at a+μL, where 0≤μ≤1. Write W for the integral of the absolute displacement under the *given* coupling, and M₂ for the integrated second moment. For 0<μ<1 the exact sharp envelope at fixed W is
```
|ΔM₂| ≤ L W − W²/[4κ μ(1−μ)],
0 ≤ W ≤ 2κL min(μ,1−μ).
```
At μ=0 or μ=1, the only feasible W is zero. At μ=1/2 this recovers the old envelope. For example, at μ=1/4 and W=κL/2 the new bound is κL²/6 instead of κL²/4. This remains a local transport statement, not a construction of a global shtuka.

## Proof by weighting the two directions separately

Scale to mass one and interval [0,1], and write x,y for the two weights. Translating the origin does not alter the second-moment *difference* because the first moments agree. On y>x put z=y−x and on y<x put z=x−y. The two integrals of z are equal, each d=W/2 in the normalized units. Necessarily d≤μ and d≤1−μ, from z≤y on the positive part and z≤1−y on the negative part.

The pointwise budget, with sign fixed for the desired direction of the second-moment change, is
```
y>x:  2z − (y²−x²) = 2z(1−y)+z² ≥ z²/y;
y<x:      − (y²−x²) = 2zy+z²     ≥ z²/(1−y).
```
The inequalities follow from z≤y or z≤1−y, respectively, and all denominators are positive on the indicated parts. Use Cauchy–Schwarz on each part. The first deficit costs at least d²/(∫_{y>x}y) ≥ d²/μ; the second costs at least d²/(∫_{y<x}(1−y)) ≥ d²/(1−μ). This bounds the positive change by 2d−d²/μ−d²/(1−μ). Interchanging x and y bounds the opposite change. Restoring κ and L gives the formula.

At any feasible d>0 take the two pairs
```
mass μ:     (1−d/μ, 1),
mass 1−μ:  (d/(1−μ), 0).
```
Both marginals have mean μ, the displacement is 2d, and every inequality is an equality. This also shows the extremizer uses the whole mass when W>0. Rational data give literal finite split weighted filtrations after common rescaling of masses. The argument does not require the given coupling to be optimal for absolute or squared cost. In fact the two starting levels of this extremizer reverse order when d>μ(1−μ), so that one must not assert sharpness with a monotone-coupling requirement.

## Carry this bound to the marked chart

For the exact source identity [M07097:47–78](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M07097.lean#L47-L78), the difference of summed chart ranks at equal cutoff, base dimension and first moment is ΔM₂/2. This yields the same envelope divided by two. Keep the older squared-distance budget too if D² is known: the new marginal estimate and the old L W−D² bound are both valid, without any claim that their minimum is sharp for jointly fixed W,D²,μ.

This uses the [shared-height principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md) to retain one common normalization, the [marked transition ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-markov-seam-and-truncation-tower.md) to retain the actual coupling rather than just marginal sizes, and the [common physical slot comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md) to pay directional Cauchy–Schwarz costs on the actual subsets that move. The next test is the sharp envelope when only monotonically matched filtration levels are allowed, especially past the order-switch point d=μ(1−μ).

## Monotone matching: the precise feasible range

For a comonotone coupling, the old order-switch point is not an unsolved region: it is the maximum feasible displacement. In the normalized interval, for independent paired samples (x,y),(x',y') comonotonicity gives (x−x')(y−y')≥0 almost surely. Consequently E(xy)≥E(x)E(y)=μ², and min(x,y)≥xy. Therefore
```
W = 2μ − 2 E min(x,y) ≤ 2μ(1−μ).
```
Conversely the two-pair extremizer above is comonotone exactly when d≤μ(1−μ), so for every feasible W it still attains the envelope. In physical units the range is 0≤W≤2κL μ(1−μ), with the same sharp maximum |ΔM₂| there. The nonmonotone region had positive width when 0<μ<1, and must not be attributed to quantile matching.
