# The two ambient seam bits cannot lift as commuting maps

The [residual marked normalizer](./euler-automorphism-tower-residual-normalizer-group-law.md) has a factor C₂² for its two seam bits. The projection of the full linear normalizer onto its ambient residual quotient does **not** split, even over just this two-bit factor. This does not decide which bits lift to actual middle-group automorphisms.

By the [explicit block calculation](./automorphism-tower-marked-action-normalizer-exact-residual-group.md) every normalizer map preserves S₀=<z,u,x_lift>. Its restriction there has the form
```
z -> z,    u -> u+a z,    x_lift -> x_lift+b u+c z.
```
Thus restriction is onto UT₃(2), and the actual marked action restricts exactly to its center (a=b=0). For any two normalizer elements, their commutator on S₀ adds (a b'+a'b)z to x_lift. Therefore no representatives of two independent seam bits commute, regardless of bank relabelings or changes by the actual action. In particular there is no section over the two-bit factor, or over any abelian subgroup of the ambient quotient projecting onto both seam bits.

There is also an order test: the square of any representative of the diagonal bit (a,b)=(1,1) adds z to x_lift, so that residual order-two element has **no involutory ambient representative**. In comparison each axial bit has an involutory representative by changing only its indicated coordinate. On S₀ the three nonzero residual bits therefore have square profile (0,0,1), and its polar form is the commutator test above. This precisely identifies what simultaneous seam transport loses when it is summarized by C₂².
