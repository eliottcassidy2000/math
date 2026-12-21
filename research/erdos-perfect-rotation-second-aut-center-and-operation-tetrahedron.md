# The rotation seam completes a second ordinary Aut step

Use Kaczynski's [minimal-field exponent character](automorphism-tower-perfect-rotation-exponent-character-and-defect-countdown.md) and Euler's [untwisting and first-center calculation](euler-perfect-rotation-seam-next-center.md). For an odd prime p, e≥1 and T≥e, let m=p^e, f=ord_(m)(ℓ), and q=ℓ^f with the same prime ℓ and field choice. Write H=Aut(G) and d=e−1. All groups here are finite and all Aut steps are ordinary.

**Result.** The entire p-primary part of H_ab is the single cyclic rail C_(p^(T+d)), not merely a cyclic summand. Consequently the full second center is
```
Z(Aut(H)) ≅ C_(p^T)                          if d>0,
            C_(p−1) × C_(p^(T−1))           if d=0.
```
For d>0 the subgroup of this center fixing the old center pointwise has order p^d. Thus at a coupled seam the second center does not lose any height; at the split seam e=1 it loses exactly one p-digit and acquires the prime-to-p factor C_(p−1).

## Exhaust the abelianization rail

Modulo the perfect inner image of the core P, Euler's untwisting and uniqueness of the exponent give a description by triples (j,v,o), with j in Z/m (the affine translation), v a unit modulo p^(T+e), and o in Out(SL_m(F_q)). The affine map on the factors is i↦vi+j. The only compatibility is that o act on the central generator z by the residue of v modulo m. Conversely each such triple lifts: choose one uniform representative of o and use it with the affine permutation and the rule x↦x^v. Changing the uniform representative by an inner map changes the result only by the inner image of P. A triple equal to the identity is exactly in that perfect inner image.

By [Steinberg's description of automorphisms of finite linear groups](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/16023F257E0F21D57873B1450E9F15E4/S0008414X00010245a.pdf/automorphisms-of-finite-linear-groups.pdf), the outer data are diagonal, field and graph. The diagonal part is cyclic of order m and acts trivially on z. Field and graph parts act on z by ℓ^i and −1, respectively. The lift of the graph element with v=−1 inverts both cyclic p-groups: the affine translations and the diagonal part. Both are therefore contained in the derived subgroup, since multiplication by 2 is invertible on them. Once those are removed, the quotient consists of (v,i,s) satisfying v≡ℓ^i(−1)^s mod m, with i mod f and s mod 2. It is abelian. Over a fixed v there are at most two possibilities because i↦ℓ^i mod m is injective by minimality of f. Its projection to the unit group is onto the principal p-part by the original lift and has kernel of order at most 2. Hence projection to that p-part gives the entire p-primary abelianization.

## Compute the full second center

Any element of Z(Aut(H)) commutes with the inner automorphisms of H, so it has form h↦h·c(h) with c:H_ab→Z(H) a homomorphism. Put A=(H_ab)_p and B=Z(H). We now know A=C_(p^(T+d)), B=C_(p^T), with B→A multiplication by p^d. All possible c are therefore parameters k mod p^T, via c_k(a)=ka mod p^T.

Such a map is an automorphism iff it is invertible on B: modulo B it is the identity, so any kernel is contained in B. On B it acts by 1+p^d k. Thus for d>0 all k work, whereas for d=0 exactly the k with p not dividing 1+k work. Moreover every allowable map is central in Aut(H): any automorphism of H acts by a unit u on A and a unit w on B, and compatibility with the embedding B→A forces w=u mod p^T. This makes c_k equivariant for every automorphism. So there are no extra center elements and none of these parameters are lost.

Composition is the exact law
```
k ★ l = k + l + p^d kl     (mod p^T).
```
Map k to 1+p^d k in the units modulo p^(T+d). For d>0 this identifies the center with the cyclic principal-unit group of order p^T. For d=0 it identifies the center with all units modulo p^T. The subgroup fixing B pointwise is the kernel of k↦1+p^d k mod p^T, of order p^d for d>0. The coefficient identity was also replayed for 27 choices of (p,e,T); the group argument does not depend on enumeration.

## The operation tetrahedron and the Pythagorean transfer

The archived [parity-routed operation tetrahedron](https://github.com/eliottcassidy2000/math/commit/aef808aebc5c0b2ea724accb489c870577dc40e1) uses four readings (f,f+g,fg,g) and shows that the two middle readings can forget which input was first. Here the objects replacing f,g are maps across *unequal* cyclic shores. Their additive and multiplicative readings are the two terms of the shear law, their hypotenuse is actual composition and repeated composition is exponentiation. In neutral labels the four corners are (k,k+l,kl,l), but the leg placement is dictated by the comparison B→A: composing the two shear maps traverses this comparison once, giving precisely p^d kl. Forget that edge and one gets the wrong automorphism law even though the two shore orders are unchanged.

The [Berggren parent-and-three-children archive](https://github.com/eliottcassidy2000/abstract-structures/commit/75930535c1b6f958a61dfe3fbd8e7d4599343e8c) gives a parallel mechanism: the child minors read the three sides, but the marked parent fixes the whole edge system. The transfer here is to keep the marked comparison when composing the three visible readings. It is not an identity of these shears with Berggren matrices, nor does it identify the archived parity functions with the group homomorphisms. At p=3,e=2,T=2 the old and new centers are both C₉, yet three of the nine new central automorphisms fix the whole old center pointwise. At p=3,e=1,T=2 the new center is instead C₆. This is a falsifiable distinction between a coupled carry and split behavior, not a repeated ordinary-Aut countdown.
