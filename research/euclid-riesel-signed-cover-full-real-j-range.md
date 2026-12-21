# The free signed genus-four cover spans the full real j-range

The [one-oval bound](https://github.com/eliottcassidy2000/math/blob/c22f50b3375c6661a0c57cb49b93f7ec59fd458c/research/fermat-riesel-signed-clock-real-elliptic-oval.md) j≤1728 is sharp across the entire half-line for the free signed C₆ action. Extend the [rational quadratic-twist model](https://github.com/eliottcassidy2000/math/blob/5d46a95795ae616d2777326843d8d1a9d7f67e23/research/euclid-riesel-free-signed-clock-quadratic-twist.md) to the ordered roots of
```
t³+3tz²+2x³+2dxz²=0,     s=4d³/27 ≠1.
```
At finite real x the cubic is strictly increasing in t; at infinity t/x satisfies U³+2=0. Thus exactly one root is real at every real base point. Over C the six branch values are the simple zeros of 1+(x³+dx)². A repeated zero would require 3x²+d=0 and (x³+dx)²=−1, hence s=1. The one-root curve is a smooth plane cubic: a finite singularity has t=±i and the same repeated-branch condition, while at infinity the derivatives in t,x do not both vanish. Its cubic map is connected; simple branching forces S₃ monodromy. Since every inertia group is a transposition, the ordered-root curve is an unramified cyclic triple cover of the genus-two discriminant curve, and has genus four. Conjugation is free, commutes with the order-three rotation, and gives the free signed C₆ action.

Put W=3t+2dx. The cubic becomes z²W=−t³−2x³, so on W≠0 it is Z²=AX³+BX²+CX+D with (A,B,C,D)=(8d³−54,−12d²,6d,−1)/27. The binary cubic −t³−2x³ has discriminant −108, and the linear substitution has determinant of absolute value 1/3, so the polynomial discriminant here is −4/27. The Weierstrass formula then gives
```
j=256(B²−3AC)³/(A² disc(AX³+BX²+CX+D))=−6912s/(1−s)².
```
As s goes from 0 to 1, j runs from zero to −infinity; as s goes from −1 to 0, j runs from 1728 to zero. Rational d produce a dense subset of the half-line; real d realize it all. At d=−1 the formula recovers j=746496/961. Combined with [Hadamard’s topological uniqueness](https://github.com/eliottcassidy2000/math/blob/27ef7fbfad12b5d050a14b9d3947c4442b0ca15f/research/hadamard-riesel-rational-realization-free-signed-six-clock.md), this says the same named signed action allows the entire interval, not that a particular labelled graph embedding does.

## Every rational j in the allowed range is attained over Q

Density from this particular one-parameter pencil can be replaced by exact realization. For a given rational j<1728 with j≠0 set u=j/(1728−j), A=3u, B=2u. Then 1728·4A³/(4A³+27B²)=j and 4A³+27B²>0. Change B to −B if needed to ensure B>0. For j=0 take (A,B)=(0,1), and for j=1728 take (A,B)=(1,0). Work on the smooth plane cubic
```
t z² + x³ + Axt² + Bt³=0.
```
Its j is the specified one; on t≠0 it is the Weierstrass form with opposite cubic sign, which leaves j unchanged.

Project to [X:z] where X=x−qt and q is a rational parameter. The derivative with respect to the variable t, at fixed X,z, is
```
3q x² + 2Axt + (qA+3B)t² + z².
```
It is positive definite for q in a nonempty open interval: choose q large for A>0, any positive q for A=0 and B>0, and q near −3B/(2A)>0 for A<0. In the last case the two-variable determinant at that q equals −27B²/(4A)−A², positive by 4A³+27B²>0. The coefficient of t³ in the projected polynomial is therefore positive as well. Thus every real projective fiber has exactly one root on the real line, including z=0, by strict monotonicity and cubic growth.

The projection center [q:1:0] lies on z=0, which is transverse to the plane cubic because the binary cubic there has distinct roots. Avoid the finitely many intersections with its flex tangent lines. Then no fiber has a triple root; all branch fibers have exactly one double and one simple root, and the same S₃ and freeness argument applies. This choice can be made rational in the open interval. The upshot is exact: **every rational j≤1728, including both CM boundary examples 0 and 1728, is realized by rational equations** for the free signed C₆ type.
