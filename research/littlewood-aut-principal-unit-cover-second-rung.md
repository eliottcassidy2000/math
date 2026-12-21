# A second coupled successor, and an exact ternary branch

Follow the [principal-unit cover](littlewood-aut-principal-unit-cover-nonsplit-shear.md) with s=1, p odd, n≥k≥2. The first successor is S^D ⋊ X with
```
D = C_(p^k), A = C_p, B = C_(p^(n−k+1)),
U = (Z/p^k)^×, L = D⋊U,
X = ((D×A)⋊U) × B.
```
The two translation weights are t on D and t⁻¹ on A (the latter modulo p). The permutation projection X→L forgets A and B. Then the *second* successor is S^D ⋊ (J⋊L), where J=Aut_π(X) is the pointwise fixer of the quotient π:X→L:
```
J ≅ [ (A ⊕ F) ⋊ F_p^× ] × [ Hom(U,B) ⋊ Aut(B) ],
F = Hom_U(D,A) = C_3 if p=3; zero otherwise.
```
In the first factor, the scalar acts on both coordinates in the same way. The natural L action on J is induced by conjugation by the section L→X, acting via inner automorphisms of X. At p=3, a generator of F and a primitive translation of D have commutator generating the A factor of J. Thus there is a new mixed shear after a second ordinary step, not merely a preserved label.

## Proof

The normalizer of L in Sym(D) equals L: its derived subgroup is the regular D because inversion is in U, so any normalizing permutation normalizes D, whose normalizer is Hol(D)=L. All permutations σ∈L lift using the inner automorphism of X obtained from the section. The fixed characteristic simple core and compatible-pair argument in the first note now give the overall group.

The derived group of X is V=D×A (inversion acts by −1 on both); its center is precisely B (U acts faithfully on D and inversion fixes no nonidentity element of V). Both are characteristic. An element of J on V therefore has the form (d,a)↦(d,f(d)+v a), with v nonzero. It commutes with the U action, so f∈F. On U it takes u to c(u)·u·b(u), with c a cocycle U→A and b∈Hom(U,B). Inversion is central in U and has no fixed vector on A; the cocycle identity at inversion shows c is a unique coboundary, giving the A coordinate. On B an arbitrary automorphism is allowed. These data satisfy the presentation and yield an invertible map; conversely they exhaust J. The semidirect law follows by substitution. The weight condition on f is (t−t⁻¹)f(d)=0 for all t. It vanishes identically only when p=3. The f shear fixes the canonical U and sends the lift of a translation d to d+f(d); conjugating the inner lift gives the claimed commutator (up to reversing the commutator convention).

At p=3, n=k=2, J has order 108 and the compatible group has order 5,832. Since the old A is inverted by a unit, it intersects the hypercenter trivially and cannot disappear at a later canonical step. In particular the projection target S^D⋊L, which is strictly smaller than even the first successor modulo its hypercenter, is not a terminal of this family: the order of G/Z∞(G) is at most that of Aut(G)/Z∞(Aut(G)). Indeed the preimage in G of Z∞(Aut(G)) lies in Z∞(G), by restricting central commutators to Inn(G) and lifting through Z(G); so the order cannot decrease (no assertion that the entire source hypercenter maps into the target hypercenter is needed). A larger terminal remains possible.