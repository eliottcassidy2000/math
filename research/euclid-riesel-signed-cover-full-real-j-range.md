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
