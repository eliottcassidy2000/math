# The five-vertex equivariant splice is exactly quadratic

Use the [path/mirror matrix splice](https://github.com/eliottcassidy2000/math/blob/c5e62ab41f417b01aa26e55d62b66a0491c69c76/research/path-mirror-binary-matrix-splice-and-equivariant-phase-bit.md). At order five there are two unaffected nonpath bits, two moving nonpath reference bits x=(x₁,x₂), and their two disagreement bits d=(d₁,d₂). Reflection is (x,d) ↦ (x+d,d), with arithmetic in F₂. The common face is d=0. The mirror cube has room for d in its two path slots and for two reference outputs, along with the two unaffected bits.

There is no affine base projection from the path cube to the reflection-fixed mirror cube that fixes the common face, *regardless of how many sidecar bits are appended*. Indeed equivariance makes the base map invariant. Its linear part must kill all differences between a point and its reflection. These differences exhaust the moving reference directions, which also lie in the common face. But fixing that face makes the base injective on precisely those directions. This argument applies at every order having a nonzero disagreement space.

At order five, a single phase bit and degree two are enough. Keep the two unaffected bits and d, and replace x in the mirror base by R=(R₁,R₂) and add s:
```
R₁ = (1+d₁+d₂)x₁ + d₁x₂
R₂ = d₂x₁ + (1+d₁+d₂)x₂
s  = d₁x₁ + (d₁+d₂)x₂.
```
For d=00 this is the literal common face with s=0. At d=10 the first row records x₂, at d=01 the second records x₁, and at d=11 both rows record x₁+x₂. In all three cases the corresponding two-by-two linear read after adjoining s is invertible. The base is unchanged on replacing x by x+d, while s changes by d₁+d₂+d₁d₂, which is OR(d₁,d₂), exactly the indicator of the nonzero disagreement. Define the action on the ambient output as toggling s if d≠0. This formula dispenses with a case-dependent pivot and shows the first nonlinear degree is sufficient as well as necessary. It is an encoding of the labelled charts, not a claim of an equivariant unmarked-cube bijection.
