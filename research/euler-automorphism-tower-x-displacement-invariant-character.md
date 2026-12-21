# The rank-one seam supplies an invariant character as well as a fixed vector

In the [repeated-rank state](./automorphism-tower-intrinsic-x-seam-forces-next-center-survival.md), the next center has rank at least l+1 with l affine factors. The extra bit is a central displacement, independent of the l known fixed-vector copies.

Use F=G(U,M₁,C,j₁), Z₀=ker j₁, W=<u,z>, and the old X lift x̃∈C with quotient x∈C/Z₀. The [full ambient action calculation](./automorphism-tower-marked-action-normalizer-exact-residual-group.md) shows that every g∈M₁ has
```
g·x̃ = x̃ + δ(g) z
```
and fixes z. Consequently δ:M₁→F₂ is a homomorphism; it is nonzero because the actual action contains the X transvection. It vanishes on j₁(C), whose action on C is trivial by the defining G-template hypotheses. Thus it extends to a character χ of F by projection to M₁/j₁(C), killing the outer linear group and both unipotent normalizing groups. The relation [w,v]=j₁(w(v)) is exactly why this projection exists.

Moreover χ is invariant under **all** ordinary automorphisms of F. In the [recovered ordinary normal form](./automorphism-tower-envelope-restores-active-gl5-exhaustion.md), the inner normalizations fix every character. For a compatible pair (η,d), the ambient normalizer calculation gives d(z)=z and d(x̃)=x̃+w₀ with w₀∈W. The whole M₁ fixes W pointwise, so equivariance gives
```
δ(g) z = d(g·x̃)−d(x̃)
       = η(g)·(x̃+w₀)−(x̃+w₀)
       = δ(η(g)) z.
```
The normalized map on the middle quotient is η, so this proves invariance of χ without knowing which ambient classes are realized.

Now w=j₁(x̃) is the nonzero pointwise-fixed central seam in F. Every character of F kills Z(F) because [the common commutator result](./automorphism-tower-twisted-entire-center-single-commutator-frattini.md) puts Z(F) in F'. In particular h↦h w^χ(h) is an involutory automorphism fixing Z(F). It commutes with every automorphism of F by the two invariances. In F_l(F)=Z(F)^l⋊Aut(F), it therefore supplies a nonzero central element in the automorphism coordinate, independent of the l fixed-vector copies of w. With four factors the next center thus has at least **five** bits. This is a proved finite continuation, not a recurrent machine simulation.
