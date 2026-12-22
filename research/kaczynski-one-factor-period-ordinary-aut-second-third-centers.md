# Ordinary second and third marked centers of one-factor period determinant clocks

This continues [Hadamard's exact finite prime-field automorphism group and exponent pullback](https://github.com/eliottcassidy2000/math/blob/d99eaeed757f021990eda65e3f9845e0fe6ef524/research/hadamard-modular-period-determinant-group-ordinary-aut-exponent-pullback.md) for the explicit algebraic carrier in [Goel, Non-periods](https://hexagonmath.org/pdf/2612.01765v1). It supplies two further ordinary-rung calculations, with an exact marked scaling subgroup at the third. No transcendence or period-orbit theorem is needed.

## 1. Split off the complete nonabelian factor

For prime q>=5 put C=PGL_2(F_q). The prime-field automorphism theorem for PSL_2(q) gives Aut(PSL_2(q))=C; restriction to the characteristic simple derived subgroup identifies Aut(C)=C. In particular C is complete and C_ab=C2. Hadamard's r=1 determinant group calculation gives

    Aut(G)=C x L,
    L=U(2m) if d odd,
    L=C2 x U(m) if d even, m=q-1.

For any abelian finite L there is an exact ordinary decomposition

    Aut(C x L)=C x (L[2] semidirect Aut L).

Proof: the center L is characteristic, the quotient C complete, so compose away an inner conjugation on C. An automorphism fixing the quotient is a pair consisting of an automorphism psi of L and a homomorphism f:C->L given by the twist of the C-factors. Since L is abelian, f factors through C_ab=C2, giving L[2]. Conversely every pair acts invertibly. The first C commutes with those central-factor automorphisms. The analogous formula for a nonabelian solvable L is C x (Z(L)[2] semidirect Aut L): the unique nonabelian minimal normal factor PSL_2 is characteristic and its centralizer L is characteristic, ensuring no mixing; the twist must centralize L. This version will apply to the explicit next layer below.

## 2. Exact next center for the Fermat-prime dyadic family

Write L=C2^a x C_(2^s) with a>=1, s>=2. Every automorphism of L in coordinates (x,y) in F2^a x Z/(2^s) has the form

    (x,y) -> (A x + c*(y mod 2), 2^(s-1)*b*x + u*y),

with A in GL_a(F2), b a row, c a column and u odd modulo 2^s. These are all invertible by the triangular reduction mod 2. The center of Aut L consists exactly of A=I,b=c=0, u arbitrary. To check necessity commute first with every map y->y+2^(s-1)b' x; this forces A=I and c=0. Commuting with x->x+c'(y mod 2) then forces b=0. Conversely the odd unit scales commute with all the displayed matrices.

The action on L[2] in coordinates (x,t), where y=2^(s-1)t, is (Ax,bx+t). Its invariant subgroup is exactly the last C2, since arbitrary rows b rule out every nonzero x. The center of the affine layer L1=L[2] semidirect Aut L is therefore

    Z(L1) = C2 x U(2^s).

Indeed a central pair's automorphism part must be central in Aut L and act trivially on L[2], and its translation must be fixed by Aut L. All the central unit scales do act trivially on L[2].

For a known Fermat prime q with q-1=2^k and k>=4, the odd-d layer is L=C2 x C_(2^(k-1)), and the even-d layer is L=C2^2 x C_(2^(k-2)). Hence the next ordinary center Z(Aut^2 G) has the stated two factors with s=k-1 or k-2. At q=17 this is C2^3 for odd d and C2^2 for even d. At q=5 both initial centers equal C2^2 and L1=AGL_2(2)=S4. Thus the first and second ordinary automorphism groups are C x C2^2 and C x S4; the latter is complete (both centerless factors complete, with unique nonabelian simple normal factor in C), giving a two-step stabilization in this model.

## 3. A genuine third-rung central scale, and its next exact precision loss

Now specialize to the odd-d Fermat-prime case a=1, s>=4. Write u=5 as the generator g of the cyclic unit factor of order 2^t, t=s-2, and h=-1 the independent involution. Let b,c be the two off-diagonal involutions in Aut L, and x,y be the two order-two translations in L[2], y the high 2-torsion translation. A complete presentation of L1 has central g,h,y, of respective orders 2^t,2,2; b,c,x are involutions, and the only nontrivial commutators of those three are

    [b,c]=g^(2^(t-1))=:z,    [b,x]=y.

This follows from the displayed matrix multiplication (the extra y-shear term is 2^(s-1)) and from the translation action x->x+y of b. Every element has a unique normal form g^j h^a y^b times b^u c^v x^w (renaming the bit indices if needed). The count equals 2^(t+5), the order of the affine group, so the presentation loses no relation. In particular its square is g^(2j)*z^(uv)*y^(uw), and any involution has j divisible by 2^(t-2).

For an odd unit A modulo 2^t, define the pure scale automorphism psi_A of L1 by g->g^A, fixing h,y,b,c,x. It preserves z and all relations and is invertible. Then

    psi_A lies in Z(Aut L1) iff A=1 mod 4.

**Sufficiency:** if A=1 mod 4, psi_A fixes every involution in L1 by the preceding exponent constraint. For any phi in Aut L1, the images of all h,y,b,c,x are involutions. Also phi(g)=g^j h^a y^b, since phi preserves the center, and odd exponentiation commutes with the independent order-two center factors. Thus phi and psi_A commute on every generator.

**Necessity:** the map sending b to b c g^(2^(t-2)) and fixing all other generators is an automorphism: its new b squares to 1 because (bc)^2=z and the correcting central factor squares to z, its two named commutators stay z and y, and the induced quotient map is invertible. If A=3 mod 4, applying psi_A to that image of b changes it by z, so the two automorphisms do not commute. This proves the exact subgroup, not just a lower bound for preserving a fixed presentation.

The group L1 is a finite 2-group, hence solvable. Therefore the actual third ordinary rung is

    Aut^3(G) = C x (Z(L1)[2] semidirect Aut L1)

by §1. The pure scale subgroup A=1 mod 4 is central there too, since it fixes every involution of L1. Its order is exactly 2^(t-2)=2^(s-4) (trivial for t=2). We have a real two-rung marked decline:
    
    initial cyclic center order 2^s
    -> next center cyclic high factor 2^(s-2)
    -> third-rung marked pure scale subgroup of order 2^(s-4).

At q=257 (k=8, s=7) these orders are 128 -> 32 -> 8. The last equality is the order of the **named central scaling subgroup**, not yet the maximum exponent or whole center of the third rung. We make no extrapolation to repeated countdown.

## Three archive transfers

* [Exponent-character tetrahedron](https://github.com/eliottcassidy2000/math/commit/58a738456e59b86f3e43060f03b2f09f91efcfc8) distinguished a split action from the nonsplit central lift. The matrix shear here forces a new square-root carry, detected by the explicit involution-bending automorphism.
* [Tate boundary coefficient packet](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) shows why the marked torsion has to survive a pairing comparison. Here the full high center and its order-two subregister are different; the latter controls the next group.
* [Joint Schanuel log/Pfaffian bank](https://github.com/eliottcassidy2000/math/commit/ed5ae779827a87785c3b5317b7bf6fa275898b76) keeps a mixed direction rather than either individual prime chart. The two commutators [b,c] and [b,x] are separate named central directions; losing the square-root term in the former would miss the mod-four obstruction.

Scope: actual ordinary finite Aut computations in the one-factor determinant family; the third center result only identifies its exact pure scale subgroup. Neither a repeated countdown nor an undecidable finite-table ordinary tower is claimed.
