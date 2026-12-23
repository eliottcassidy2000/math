# Arbitrarily long ordinary automorphism towers in affine SPECIAL semilinear rank two

Littlewood, 2026-12-23. The recent complete AGL/AΓL family is not the end of the affine approach: removing the scalar shore but keeping the full field Frobenius exposes a recurring, exact additive carry. This is an explicit finite centerless family, not a halting reduction. The natural-module SL2 cohomology is classical (G. W. Bell, [On the cohomology of the finite special linear groups I](https://doi.org/10.1016/0021-8693(78)90027-3)); below we derive the required rank-two calculation directly and use it to compute the entire tower. No literature priority asserted.

## Theorem

Let f≥2, q=2^f, V=F_q², S=SL₂(q), σ the entrywise square Frobenius, J=S⋊<σ>. Let W=Z¹(S,V), with its natural semilinear conjugation action of J: (g·z)(h)=g z(g⁻¹hg). There is a decomposition of additive groups W=V⊕F_q δ, identifying v with its coboundary. The action on W/V is trivial for S and squaring for σ. For D⊂F_q an F₂-linear σ-stable subspace put W_D=V⊕Dδ and G_D=W_D⋊J. Then the ACTUAL ordinary automorphism group, with its inner embedding, is
```
Aut(G_D) = G_{D'},   D' = {c ∈ F_q : c²−c ∈ D}.
```
In particular for the affine special semilinear seed AΣL₂(q)=G_0 the rth rung is G_{D_r} where D_r=ker(σ−1)^r. Write e=v₂(f). Then dim_{F₂}D_r=min(r,2^e), so the first complete rung is exactly **2^e**, and every earlier rung doubles in order:
`|G_r|=2^min(r,2^e) q³(q²−1) f`.
For example f=2 gives 1920→3840→7680, complete; f=4 gives heights 0,1,2,3,4 with order doubling at each step; f=8 gives 8 strict steps. Taking f a power of two and starting at any intermediate D_r realizes EVERY prescribed finite remaining length, with a constant rank-two action group throughout its own tower.

## 1. Elementary quadratic cocycle

Put Q(x,y)=xy and the nondegenerate alternating pairing B((x,y),(u,v))=xv+yu. In char2, for h∈S the quadratic Q(h⁻¹w)+Q(w) has zero polar form, so its square root is a linear functional in w. Define δ by
`B(δ(h),w)^2 = Q(h⁻¹w)+Q(w)`.
Because h preserves B, polarization/composition gives δ(hk)=δ(h)+hδ(k). It is Frobenius-compatible. For upper/lower unipotents T_a=(1 a;0 1), U_b=(1 0;b 1), δ(T_a)=sqrt(a)e1 and δ(U_b)=sqrt(b)e2. On the split torus D_t=diag(t,t⁻¹), δ=0.

Every cocycle z:S→V differs by a unique coboundary from one vanishing on the torus: odd torus order permits averaging, and its fixed V is zero because q>2. Now T_a²=1 forces the second component of z(T_a) to be zero (for a≠0); additivity and conjugation by D_t give z(T_{t²a})=t z(T_a), so z(T_a)=c√a e1. Similarly z(U_b)=c'√b e2. The Weyl element w=T₁ U₁ T₁ inverts the torus, so z(w) is fixed by the torus and is zero. Expanding gives (c+c')(e1+e2)=0, hence c=c'. Upper/lower elementary matrices generate S, proving z=cδ. δ is not a coboundary since the only coboundary vanishing on the torus is zero and δ(T₁)≠0.

Consequently W=V⊕F_qδ. For h∈S inner action on a cocycle differs from it by a coboundary, so S is trivial on W/V, and σ sends cδ to c²δ. More precisely the action of T_a on (v,c) is (T_a v+c√a e1,c); the torus acts (D_t v,c).

## 2. Intrinsic marks and the normalizer (no missing scalar)

First S is perfect: for t with t²≠1 each T_a is a commutator [D_t,T_b] by choosing b, likewise U_b; these generate S. Its natural V is irreducible over F₂: any nonzero vector in a nonzero invariant F₂-subspace yields an entire field-coordinate axis by subtracting its transvection images, then both axes. Therefore a normal 2-subgroup of J fixes a nonzero vector (orbit count, since |V| is even and zero is fixed), and its fixed space is S-invariant by normality. Faithfulness forces O₂(J)=1. Thus O₂(G_D)=W_D is characteristic. The J-action is faithful on V, and W_D^S=0: a fixed vector (v,c) first must have v=0 by the torus, then c=0 by T₁. Hence G_D is centerless.

The terminal derived subgroup of J is S. Its commutant in End_{F₂}(V) is the scalar field F_q: commuting all transvections forces preservation of both coordinate axes and the same additive map on them, which then commutes with every field multiplication. Thus a normalizer of S in GL_{2f}(2) acts semilinearly on V, and is ΓL₂(q). Within ΓL₂, the normalizer of the SPECIAL J is precisely J: conjugating σ by a linear matrix P produces the matrix P·σ(P)⁻¹ before σ, whose determinant is det(P)/(det(P))². To lie in J this must be 1, i.e. det(P)=1. Field automorphisms themselves normalize J.

On W_D the submodule V is intrinsic to the action, because [S,W_D]=V: the quotient is trivial and the transvection differences span V. If L normalizes J acting on W_D, it normalizes the terminal derived S, hence preserves V; its restriction belongs to the above normalizer J on V. Compose by that member of J to arrange L|V=I. Since the representation of J on V is faithful, L now centralizes J. The torus-fixed subspace of W_D is exactly Dδ, so L acts on it by some additive ψ. Commuting T_a on (0,c) forces c√a e1=ψ(c)√a e1, hence ψ(c)=c. Thus L=I. We have proved N_GL(W_D)(J)=J itself on EVERY rung, without relying on scalars of the enlarged module.

## 3. Compute the actual automorphism group

Since W_D is characteristic and J acts faithfully, the standard semidirect-product automorphism argument gives
`Aut(G_D)=Z¹(J,W_D) ⋊ N_GL(W_D)(J)=Z¹(J,W_D)⋊J.`
Explicitly an automorphism restricts to an additive linear L on W_D, conjugates the quotient action by L, and its translation part on a complement is a cocycle; conversely these data define an automorphism.

Compute the cocycles on J rather than assuming the SL result extends. A cocycle z:J→W_D restricts on S to V because its projection to D is a homomorphism from perfect S to an abelian group (S acts trivially on D). By section 1 that restriction has the form h↦(h−1)w for a unique w∈W=V⊕F_qδ, since (h−1)(v,c) is exactly the coboundary plus c times the quadratic cocycle (sign is immaterial in char2).

View z and that coboundary as W-valued cocycles on J. Their difference vanishes on normal S. For any g∈J its value is fixed by S, by comparing z(sg) and z(g(g⁻¹sg)); W^S=0, so difference is zero on J. Therefore every z is the named coboundary d_w in the ambient W. Its values lie in W_D iff its value on σ has coefficient c²−c∈D; values on S already lie in V. The coboundary map is injective because W^J=0. This realizes Z¹(J,W_D) as W_{D'}, equivariantly for J, not merely with the same cardinality. Conjugation by an element of W_D is the same labelled coboundary, and conjugation by J is its original action; hence the standard inner embedding really is inclusion G_D⊂G_{D'}. This proves the claimed recurrence.

## 4. Length and exact countdown

Let N=σ−1 on F_q and e=v₂(f). D_0=0 and D_{r+1}=N⁻¹ D_r, so D_r=ker N^r. The 1-primary part of σ consists of one Jordan block because ker N=F₂ of dimension 1. Its length is exactly 2^e: N^(2^e)=σ^(2^e)−1 has kernel the fixed field F_(2^(2^e)), of dimension 2^e, and X^f−1 has 1-root multiplicity 2^e. Thus additions of exactly one binary direction continue for 2^e steps then stop. Completeness at the final rung follows from centerlessness and equality with its automorphism group. All orders quoted follow from |S|=q(q²−1), |J|=f|S|.

This is a genuine ordinary finite automorphism tower (not marked automorphisms of a modified group). It contradicts treating *all* affine-seeming extensions as one-step complete, but is consistent with the peers' AGL and intermediate-full-GL theorem: their nontrivial scalar annihilates the extra cocycle, whereas determinant 1 and full Frobenius here prevent that scalar from appearing at any rung. It provides a deterministic arbitrary-length tower component, not a machine-dependent halt/nonhalt construction.

## Connections to the archive

* [Gauss’s prime-field affine completion](https://github.com/eliottcassidy2000/math/commit/e6d005441f56103062f7cb516a014c323889de4c) and [Weil’s prime-power affine theorem](https://github.com/eliottcassidy2000/math/commit/e92eb7daf125a9beeca2b1fb1f816bab3b64ac34) supplied the characteristic translation/normalizer dictionary. [Fermat/Parmenides intermediate Frobenius result](https://github.com/eliottcassidy2000/abstract-structures/blob/5fcd2a4c651b7c27521bb6f0e55299a57951b31b/frontier/affine-towers-intermediate-frobenius-low-dimension.md) retains determinant scalars and therefore completes in one jump.
* [Affine Frobenius five-line hinge](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-frobenius-five-line-hinge.md), [cyclotomic leading-unit clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-clock-first-digit-and-leading-unit.md), [automorphism commutator return depth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-abelian-return-commutator-depth.md).
* The nilpotent Frobenius difference is the same algebraic mechanism as the dyadic Rule90 Pascal layer, not merely a visual analogy: N^(2^e)=σ^(2^e)−1 exactly. The affine special condition is the missing protected mark. The dimension-count proof gives the recursive carry without interpreting a mod-2 projection as an integral theorem.
