# The 248-contact ordinary tower stops at its third rung

Continue [the third-rung calculation](euler-248-contact-third-automorphism-rung.md) and [the two preceding rungs](hadamard-248-contact-checkerboard-first-two-automorphism-rungs.md). The third group, of order **147,456**, is complete. This is the tower of the marked metric stabilizer, not the additive lattice or a general kissing-number upper bound.

## The lifted group and its characteristic module

Write U=F₄ as a two-dimensional binary space, D a second two-dimensional binary space, Z=F₄, W=(D⊗U)⊕Z, and A=W⊕U. The third rung is G=A⋊Q, where the faithful linear group Q has a normal elementary abelian E of dimension four and a complement H=S₃×S₃. The elements of E are the shears with maps U→W
$$
e_{y,b}(s)=(y\otimes s,bs),\qquad y\in D,\ b\in F_4.
$$
Indeed the previous rung had only the binary scalar shears on Z. The new order-two lift adds multiplication by a primitive F₄ scalar, completing all scalar shears. The first S₃ acts naturally on D and trivially on U and Z. The second S₃ acts naturally on U and Z (using scalar multiplication and Frobenius), trivially on D. These are exactly the block-diagonal complement actions from the previous calculation. The added involution has no translation on A; the quotient action is the prescribed central sign shear.

The normal 2-core of G is P=A⋊E since H has no normal 2-subgroup. Its center is W, and modulo W the square map sends (s,(y,b)) to (y⊗s,bs). Every s≠0 and every (y,b)≠0 give a nonzero square. Its only maximal totally singular subspaces are the U-shore (dimension two) and E-shore (dimension four): any singular subspace is contained in one by closure under sums. Thus A, the preimage of the U-shore, is characteristic. Since Q acts faithfully, G is centerless (a central element must have trivial action on A and then be Q-fixed; the second normal C₃ has no fixed vectors in A).

Consequently automorphisms reduce to the normalizer of Q on A, up to cocycles Q→A. The normal C₃ of the second S₃ acts without fixed vectors on A and commutes with E (F₄ scalar multiplication commutes with the Z shears), except that it rotates the D⊗U coordinates and the top jointly, which also leaves each e_(y,b) unchanged under conjugation. Hence this C₃ is normal in Q and all cocycles are principal: average over it to kill the restriction, then remaining values must be fixed by it. It suffices to prove N_GL(A)(Q)=Q.

## The normalizer has no extra element

A normalizer preserves E=O₂(Q) and hence W=[E,A]. On A/W let its action be L∈GL(U). For every s≠0 the set E(s)⊆W is (D⊗s)⊕Z. The intersection of these three spaces is Z, so its action on W preserves Z. If E is transported by the induced map on its coefficients, then conjugating e_(y,b) and projecting to W/Z gives
$$
B(y\otimes s)=K(y)\otimes L(s)
$$
there for some K∈GL(D); the b-shore is exactly the part mapping into Z and is preserved. These two maps K,L determine the induced automorphism on Q/E=H: it is faithful in its actions on D and U. Remove a suitable element of H so K=L=I. Modulo the E shears, the induced quotient action is now the identity.

The action B on W must then commute with H, since E acts trivially on W. It is already the identity on W/Z. Its potential off-diagonal part D⊗U→Z vanishes because the order-three group on D has no fixed vectors, but acts trivially on Z. Its action on Z is scalar over F₂, since it commutes with the full natural S₃. Thus B=I.

Only an off-diagonal shear T:U→W remains. It normalizes Q exactly if its class in Hom(U,W)/E is H-invariant. The quotient is the sum of
$$
D\otimes (\operatorname{End}_{F_2}U/\langle I\rangle)
\quad\text{and}\quad
\operatorname{End}_{F_2}(F_4)/F_4.
$$
The first has no fixed vector under the first C₃. In the second, represent a class by s↦m s²; conjugation by a primitive scalar ω multiplies m by ω², so there is no fixed vector under the second C₃. Therefore T∈E, already inner. This proves completeness. Since the preceding two rungs strictly grow, this is the first complete rung.

The characteristic distinction is the two-dimensional versus four-dimensional shore of the square map. The last shear created by the preceding lift fills the F₄ scalar space; the remaining anti-linear shore is rotated nontrivially and cannot create another outer operation.
