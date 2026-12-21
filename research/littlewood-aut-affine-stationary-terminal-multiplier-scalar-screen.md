# Scalar screening for the last stationary step over an affine permutation group

The [rigid-quotient catalog](gauss-rigid-quotient-final-kernel-schur-catalog.md) says that a stationary kernel can disappear in one step only through suitable Schur multiplier marks (and one binary exception). Here is an exact screen for which such marks can come from the *translation* part of an affine readout.

Let V be elementary abelian of odd characteristic p, and let U≤GL(V) contain −I. Write H=V⋊U in its natural action on V. For every finite trivial coefficient group K written additively,
```
H²(H,K) = inf H²(U,K) ⊕ Hom_U(∧²V,K[p]),
H_ab ≅ U_ab.
```
In particular the multiplier is M(U)⊕(∧²V)_U, with the wedge as an elementary abelian p-group. If H is self-normalizing in Sym(V), it must contain every scalar tI: every such scalar already normalizes H. Thus for p≥5 every translation wedge mark is killed, since a scalar with t²≠1 acts as t² on the wedge. The exact last stationary catalog is then identical to the one obtained from U alone, including its restrictions from U_ab. At p=3 the scalar test need not kill the wedge.

## Direct proof in terms of extensions

Split K into primary components. If its order is prime to p, extensions split uniquely over V since their degree-one and degree-two cohomology over V vanish by averaging, and that unique section is normal over H. Quotienting by it realizes inflation.

For p-primary K restrict a central extension to V. Its commutators give a well-defined alternating bilinear map f:∧²V→K[p]; invariance under U is necessary. For any such map the central extension with cocycle
```
c((v,u),(w,t)) = (1/2) f(v,u w)
```
is defined on all of H, since invariance and bilinearity give the cocycle identity. Its commutator on V is f. Subtract this class. The preimage of V in the resulting extension is abelian. Its p-power mark v↦p·lift(v) mod pK is a well-defined linear map V→K/pK; conjugation by the lift of −I leaves its values unchanged and negates its argument. Hence the mark vanishes and the abelian extension splits over V.

The splittings over V are a torsor for Hom(V,K[p]). The action on this torsor factors through U because the preimage of V is abelian. Every cocycle with these coefficients is a coboundary: commute a general group element with the central element −I in the cocycle identity; the action of −I minus identity on the coefficients is multiplication by −2, invertible. Thus some splitting is U-invariant (indeed unique); it is normal in the full extension. Quotienting by this V gives inflation from U. Restriction back to U recovers the inflated class, proving the direct-sum formula. The abelianization assertion follows from [V,−I]=V. Universal coefficients, or the commutator marking construction above applied on coefficients of arbitrarily large exponent, gives the multiplier claim; more explicitly H_ab=U_ab makes the Ext pieces identical, and the quotient after inflation in Hom(M(H),K) is represented naturally by the wedge. The group projection H→U has a section, so its kernel on multipliers splits off.

## Two exact boundaries

* Cyclic translations D=C_(p^k) give no wedge at all, and the same proof works replacing p-power data by the p^k-power data of one generator. In particular Hol(C_(p^k)) has trivial multiplier, because the unit group is cyclic for odd p. Its abelianization is even. The final stationary catalog for that named affine quotient therefore contains only the identity extension.
* At p=3, with V=F₃² and U={±I}, the wedge has dimension one. There are exactly two rigid relative extensions: the identity and the order-54 group obtained by extending the order-27 Heisenberg group by inversion on V and identity on its center. Indeed the marked C₃ is filled by the multiplier and H_ab=C₂. This is an actual relative predecessor, not an ambient stationary terminal in the regular permutation model: GL₂(F₃) normalizes the scalar complement, and determinant −1 acts nontrivially on the area mark.

More generally, for an odd p and an elementary affine H with −I, an invariant area is a test of translation gluing, not an inference of a halting compiler. A useful next target at 3 is an outer complement already self-normalizing in the full permutation action while retaining a nonzero wedge coinvariant. These are separate constraints. The proof uses the same central-inversion averaging move as [affine decoupling](euler-tower-affine-decoupling-general-abelian-cover.md), but at alternating degree two the sign squares: it kills a linear shear without necessarily killing an area mark.