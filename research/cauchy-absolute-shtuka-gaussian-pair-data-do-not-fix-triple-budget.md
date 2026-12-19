# Even complete Gaussian pair data do not fix a three-column height budget

[The exact marked Gaussian pair calculation](./absolute-shtuka-source-gaussian-pair-exact-height-profile.md) determines the two-column quotas and their entropy. Its pairwise data alone cannot be used to reconstruct a triple: even knowing the **entire bivariate law of every pair** and every pair's shift-dependent expected maximum is insufficient. The following ordinary probability construction isolates what a genuinely joint source clause would have to supply.

Start with three independent standard normals, with joint density f₀. For real c let η_c be the translate to c of a smooth nonnegative unit-mass bump supported on (−1/10,1/10). Put
```
g(x,y,z) = (η_1(x)−η_4(x))
           (η_0(y)−η_2(y))
           (η_−1(z)−η_3(z)),
f_ε = f₀+εg.
```
For sufficiently small |ε| this is a smooth positive probability density: g is bounded and compactly supported and f₀ has positive minimum on its support. Integrating out any one coordinate annihilates g, so all three bivariate distributions remain those of independent standard normals. In particular all pair differences remain N(0,2), and the answer to every two-column maximum question remains the same for every marked shift.

## Exact three-way quota and entropy change

At equal shifts, ties have probability zero. The derivative of the expected three-way maximum with respect to a column shift is that column's probability of winning (bounded difference quotients justify differentiation under the integral). The eight product boxes have fixed winner labels throughout, since their coordinate bands are disjoint in order. When x is near 4 it always wins, so the signed mass from those four boxes cancels. When x is near 1 it wins only if y is near 0 and z is near −1: signed mass +1. Column y wins only in the x≈1,y≈2,z≈−1 box, signed mass −1. Column z wins the two x≈1,z≈3 boxes with opposite signs. Therefore the two quota vectors are
```
q₀=(1/3,1/3,1/3),
q_ε=(1/3+ε,1/3−ε,1/3).
```
On a one-row all-ones ordinary board the entropy budget is forced by the quotas. It is log 3 for q₀, but log 3−3ε²+O(ε⁴) for q_ε. The two transports differ already to first order in ε even though the entropy loss is quadratic. Permuting the construction spans the two-dimensional tangent plane of the quota simplex, so arbitrarily small independent marked changes in both quota directions are possible with all pair laws untouched.

Multiplying the variables by any d>0 preserves the zero-shift quota vectors, while the full pair distance tables now agree at scale d and both collapse to zero as d→0. Thus normalized pair ratios equal to zero do not specify the degenerating triple budget without a joint hypothesis.

This compares ordinary laws with the same pair clauses; it does **not** assert that the perturbed triple obeys the other Lean source axioms. In particular a condition enforcing joint multivariate Gaussianity on the marked triple would exclude the perturbation. It identifies the distinction between the source's verified pair formula and a hoped-for coherent higher-order reconstruction.
