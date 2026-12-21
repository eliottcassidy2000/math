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

## Both dimensions may vary: a complete semilinear family

While the [binary-plane generalizations](euler-checkerboard-square-shore-uniform-complete-family.md) keep the two-dimensional field shore fixed, completeness of the *terminal* group extends with **both shore dimensions variable**. Let d,r≥2, U=Z=F_(2^r), D=F₂^d, W=(D⊗U)⊕Z, A=W⊕U, and take
$$
Q=(D\oplus F_{2^r})\rtimes (\mathrm{GL}_d(2)\times\Gamma\mathrm{L}_1(2^r))
$$
acting by the same shears e_(y,b)(s)=(y⊗s,bs). Then A⋊Q is complete, of order
$$
2^{d(r+1)+3r}\,|\mathrm{GL}_d(2)|\,r(2^r-1).
$$
At r=2 this is the all-d version of the completed contact rung, not an assertion that the other groups come from geometric contact packings.

The characteristic square shores now have dimensions r and d+r, always distinct. The same fixed-point-free cocycle argument uses the normal odd scalar group C=F_(2^r)^× in place of C₃. Neither GL_d(2) nor ΓL₁(2^r) has a nontrivial normal 2-subgroup: the former follows from the fixed-vector property of binary 2-groups on the irreducible natural module; in the latter any normal 2-subgroup would centralize C, whose centralizer is just C. This justifies the same characteristic 2-core argument.

At the linear normalizer step, each E(s) for s≠0 is (D⊗s)⊕Z, and distinct s,t are independent over F₂, so Z is again recovered by intersection. Projection recovers K⊗L on W/Z. K lies in the full GL_d(2). To prove L is removable by an inner adjustment, it must normalize the induced group ΓL₁ on the top U. The commutator subgroup of ΓL₁ is exactly C (Frobenius's commutator with multiplication by ω generates all scalar multiplications). Thus L normalizes C. Its conjugation on the binary algebra generated by the scalar group is an automorphism of F_(2^r), so L is itself scalar times Frobenius, as required.

After that adjustment the lower block must commute with both complements as above. There is no map from D⊗U to Z commuting with GL_d(2), since natural-module differences span D. The centralizer on Z is F₂: commuting with scalars means F_(2^r)-linearity, and commuting with Frobenius fixes the scalar. Finally
$$
\operatorname{End}_{F_2}(U)/F_{2^r}
=\bigoplus_{i=1}^{r-1} F_{2^r}\{s\mapsto s^{2^i}\}.
$$
Uniqueness of this linearized form follows because a nonzero polynomial of degree ≤2^(r−1) cannot vanish on the whole field; dimensions then exhaust the endomorphism algebra. Conjugation by a generator ω of C multiplies the i-th summand by ω^(1−2^i)≠1. Thus the quotient has no C-fixed part. The other normalizer quotient, D⊗(End(U)/⟨I⟩), has no GL_d-fixed part. This again rules out any new shear and closes the family. Only the full scalar slot is claimed complete here; no claim is made about the number of steps to reach it from a smaller slot at r>2.

## A partially filled scalar slot gives arbitrarily long exact towers

For the variable-field family, assume d≥r≥2 and replace the scalar part F_(2^r) of E by a nonzero binary subspace K stable under Frobenius σ. Keep Z=F_(2^r) as before; only the allowed shears change. Write G(K) for the resulting group. Then
$$
\operatorname{Aut}(G(K))\cong G(\{b\in F_{2^r}:b^2+b\in K\}).
$$
This is an exact entire ordinary rung, with all inner automorphisms accounted for. In particular start with K=F₂ and write r=2^a u, u odd. The **first complete rung is 2^a−1**. Every step before that exactly doubles the order, and the final allowed scalars are the subfield F_(2^(2^a)). In the power-of-two case this recovers the full-slot endpoint; with odd r the small initial slot is already complete. This is a finite-group construction with unbounded finite tower lengths as r varies, not a further contact-lattice realization.

**Proof of the rung formula.** The square map still has complementary maximal singular shores of dimensions r and d+dim K, distinguished by d≥r and K≠0. Its center is still W because all products bs as s varies and b ranges over even one nonzero scalar span Z. Thus A is characteristic. The order-(2^r−1) scalar group has no fixed vectors in A and is normal in Q_K, so the same cohomology and normalizer argument applies.

There is a way to recover Z even when pairwise intersections of the smaller spaces E(s) no longer span it. The subgroup of Q_K trivial on A/W is E⋊GL_d(2); **its fixed space on W is exactly Z**, since the natural action has no fixed part on D. A linear normalizer must preserve this fixed space. The previous tensor projection then gives K_D⊗L on W/Z, with K_D∈GL(D) and L normalizing ΓL₁(2^r), hence both removable by the complement. After this adjustment the induced action on Q_K/E is identity (its two faithful natural actions have been fixed). Commuting with the complement on W forces the remaining action there to be identity just as in the full-slot case.

Thus the only new linear intertwiners come from fixed classes in Hom(U,W)/E. The tensor part has no GL_d-fixed vectors. In the scalar part End(U)/K, the odd scalar group leaves fixed precisely F_(2^r)/K: each other Frobenius component rotates nontrivially. Frobenius on that quotient fixes exactly the classes b+K satisfying b²+b∈K. All these classes correspond to actual shears and no others are possible. Cocycle adjustment supplies only the already-inner translations. This proves the formula and its compatibility with the natural inner maps.

**Stopping point.** Put Δ=σ−I. Starting with K₀=ker Δ, the rung at step j has K_j=ker Δ^(j+1). The generalized 1-eigenspace of σ is ker Δ^(2^a)=Fix(σ^(2^a))=F_(2^(2^a)). To see it is the whole generalized eigenspace, σ^(2^a) has odd order u, so it is semisimple in characteristic two. On that generalized space Δ has one Jordan block, since ker Δ=F₂ is one-dimensional. Thus dimensions grow by one until the stated step, and the subsequent inner map is onto. This is a dyadic carry law for the field-slot flag rather than a repeated numerical coincidence.

## Removing the dimension inequality and allowing an empty slot

The preceding formula in fact holds for **every d,r≥2**, and for K=0 as well. Heraclitus independently treats [the empty-slot start with d>r](heraclitus-checkerboard-frobenius-saturation-exact-automorphism-tower.md). The remaining issue is distinguishing the square shores when their dimensions are equal; it can be resolved intrinsically by their quotient actions.

* When d≥3 the image of the quotient on the E-shore has a nontrivial perfect subgroup GL_d(2), whereas its image on the U-shore is solvable ΓL₁(2^r). Elementary transvections generate GL_d(2) and are commutators using a third index, so it is perfect without a classification assumption.
* When d=2 and r≥3 the image on E has order at most 6r (the second factor acts on K only via Frobenius), while the top image has order r(2^r−1)>6r.
* The sole remaining equal-dimension case is d=r=2 and K=0. The two S₃ action kernels on the shores would have to interchange if an automorphism swapped shores. On the center W, the first kernel fixes the two-dimensional Z and the second fixes zero. They cannot interchange.

Thus A is characteristic in every case. Even at K=0, W is still the center of P: a mixed bracket with D⊗U detects each nonzero coordinate outside W. Here Z need not be in the commutator image; the characterization by the fixed space of the kernel of the top action remains valid. The rest of the normalizer and cocycle proof is identical. Therefore the empty slot takes exactly 2^v₂(r) strict doublings, one more than a binary initial slot. In particular the equal square shores do **not** create a second swap-based tower in this family; the action on their shared center records which shore is which.

~~~js
function sq(a,r,poly){let z=0;for(let i=0;i<r;i++)if(a>>i&1)z^=1<<(2*i);
 for(let j=2*r-2;j>=r;j--)if(z>>j&1)z^=poly<<(j-r);return z;}
for(const [r,p,expected] of [[2,7,2],[3,11,1],[4,19,4],[6,67,2],[8,283,8]]){
 const N=1<<r;let K=new Uint8Array(N);K[0]=1;let j=0;
 while(true){
  const v=Uint8Array.from(K,(_,x)=>K[sq(x,r,p)^x]);
  if(v.every((t,x)=>t===K[x]))break;
  if(v.reduce((a,b)=>a+b,0)!==2*K.reduce((a,b)=>a+b,0))throw Error('no doubling');
  K=v;j++;
 }
 if(j!==expected)throw Error("rung");
}

~~~
