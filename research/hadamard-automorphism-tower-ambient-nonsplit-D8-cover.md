# The ambient tower normalizer is nonsplit, with a minimum D8 cover

[Euler's ambient quotient](euler-automorphism-tower-residual-normalizer-group-law.md) is C₂²×AGL_m(2); its two seam bits commute **only after quotienting**. The projection has no group-theoretic section. The smallest subgroup of the ambient normalizer surjecting onto that quotient has twice its order, and can be chosen D₈×AGL_m(2), where D₈ has order eight. This is an ambient result, not an assertion that those classes are realized by middle automorphisms.

## Lower bound

In the [explicit marked normalizer](automorphism-tower-marked-action-normalizer-exact-residual-group.md) use coordinates W=⟨z,u⟩, Z=W⊕T, x̃, V and the old natural mark. The three-dimensional subspace S=⟨z,u,x̃⟩ is preserved by the whole ambient normalizer: W and z are preserved, and the X lift changes by W only. The action on S is the group UT₃(2)=D₈, with matrix entries corresponding to u→u+az, x̃→x̃+bu+cz. The actual marked action restricts to its center C₂, which changes x̃ by z. The two C₂ quotient bits are exactly a,b. Every lift of the quotient element (a,b)=(1,1) has order a multiple of four: on S its square sends x̃ to x̃+z, independently of c. Thus no section exists. And any surjecting subgroup meets the projection kernel nontrivially (take that square for the element with affine part identity), giving the factor-two lower bound.

## Sharp realization

Pick one nonzero t∈T, and fix a complement. All unlisted coordinates are fixed. On the displayed bases take
```
A:    u ↦ u+z.
B:    x̃ ↦ x̃+u,  t ↦ t+u.
L_f:  v ↦ v+f(v)(x̃+t),   f∈V*.
G_J:  v ↦ Jv,   J∈GL(V).
```
These are the usual ambient generators modified by actual action terms T→W and V→Z, so all are available. A and B are involutions. Their commutator sends both x̃ and t to themselves plus z, fixes everything else, and is central in ⟨A,B⟩. Restriction to S identifies ⟨A,B⟩ with D₈. Both A and B fix x̃+t, hence commute with every L_f. They also commute with every G_J. The L_f and G_J form a faithful AGL_m(2) acting trivially on S and have trivial intersection with ⟨A,B⟩. The resulting subgroup surjects onto the ambient residual group with exactly a central C₂ kernel. In particular the m=2 quotient of order 96 needs an ambient surjecting subgroup of order at least 192, and D₈×S₄ attains 192.

## What survives for the specified middle order

The X-by-u bit is gauge, not an invariant of the middle map. If η²=1 then d² belongs to the identity fiber. This fiber contains I+h with h(x̃)=u and all the other coinvariant basis coordinates sent to zero, killing Z. In the simultaneous two-seam class, d sends x̃ to x̃+u+cz and u to u+z, hence d²(x̃)=x̃+z. But d'=(I+h)d is another lift of the same η. On S the map I+h shifts x̃ by u, so d' would now have b=0. The corrected identity-fiber formula permits precisely such a change of b. One may always choose b=0 over every liftable η. The ambient D₈ remains a genuine obstruction to a section across *all ambient residual classes*, including both choices of this gauge. In a specified middle involution fiber with a=1, order-two lifts must have b=0; the ambient obstruction can never force doubling solely by fixing the middle involution.
