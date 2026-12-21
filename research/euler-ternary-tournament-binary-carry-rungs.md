# The ternary tournament tower: two binary carry rungs

Write P for the order-27 exponent-three Heisenberg group. Use the canonical GL₂(3)-action on its coordinates (v,z) by (Mv, det(M)z). The previous rung was G₂=C₂ × K, K=P⋊N, with N the order-eight monomial subgroup of GL₂(3). The next two groups have orders 1728 and 6912 and centers C₂ and C₂² respectively. In particular, the apparent drop from C₃ to C₂ is not a countdown.

## Normalizers

Over F₃ put A=[[1,1],[-1,1]], D=diag(1,-1). Then A has order eight, DAD=A³, and N=<A²,D>. Its normalizer is S=<A,D> of order sixteen: it contains S by the relations, and cannot be all GL₂(3), since N has four nonscalar involutions but the conjugacy class of D has size 48/4=12. The normalizer of S is S itself: A generates the unique cyclic subgroup of order eight in S (elements outside it square to A to a multiple of four). The centralizer of A is F₉^×, by its irreducible quadratic minimal polynomial, and any normalizer of <A> acts on F₃[A] by one of its two field automorphisms.

For Q=N or S, P is the unique Sylow three subgroup of P⋊Q. Conjugate the image of Q back to Q by an element of P. On P an automorphism then acts by M on P/Z(P), by det(M) on Z(P), and an extra central shear. Such shears are all inner by nondegeneracy of the commutator. If an automorphism preserves Q and fixes Z(P) as required by M, its shear (relative to the canonical M lift) is Q-invariant after normalizing the quotient action, hence zero: -I belongs to Q and acts by -1 on the shear parameter. Faithfulness then forces the induced action on Q to be conjugation by M. Consequently Aut(K)=L:=P⋊S and L is complete. These groups are centerless because the action on P/Z(P) is faithful and the determinant character is nontrivial.

## Third rung

Since Z(G₂)=C₂ is characteristic and has trivial automorphism group, G₃=Aut(G₂)=V⋊L, with V=Hom(K,C₂) of binary dimension two (read A² and D independently). The action of L on V factors through S. Conjugation by A sends D to A⁻²D and fixes A², so A acts on V by a nonidentity transvection T, while D acts trivially. Thus |G₃|=4·27·16=1728. Its center is W=ker(1+T), of order two.

## Fourth rung

P remains the unique Sylow three subgroup of G₃. Its centralizer there is V×Z(P), since S acts faithfully on P/Z(P); hence V is characteristic as the unique Sylow two subgroup of that centralizer. The quotient G₃/V=L is complete, so every induced quotient automorphism is inner and lifts by conjugation by an element of the given L complement. Over the identity on L, the possible maps on V are I and T (the centralizer of T in GL₂(2)); the remaining choices are crossed homomorphisms c:L→V. These vanish on P and are precisely the crossed homomorphisms S→V. Writing u=c(A), v=c(D), the presentation A⁸=D²=1, DAD=A³ reduces exactly to (1+T)(u+v)=0. The equation leaves three binary choices, so |G₄|=2·8·432=6912.

A central automorphism of G₃ induces the identity on L because the quotient action Aut(G₃)→Aut(L) is onto and Aut(L) is centerless. It must act by I on V: otherwise it conjugates c to Tc and moves the admissible receipt u=v outside W. Commuting with all inner automorphisms forces c(L)⊂W (a central automorphism must fix every element modulo Z(G₃)). Conversely these W-valued receipts commute with every crossed homomorphism and with T, which fixes W pointwise. They commute with inner automorphisms, and thus with all of G₄. There are two independent W-valued reads, on A and D: Z(G₄)=C₂².

The resulting five observed orders are 81 → 324 → 648 → 1728 → 6912, with center types C₃ → C₃ → C₂ → C₂ → C₂². This is the ordinary automorphism tower of the same nine-vertex tournament, not a marked normalizer tower and not evidence of nonstabilization. The marked normalizer distinguishes which regular translation law was selected; this calculation asks what the unmarked board regenerates on its own. Here the unmarked tower eventually regenerates two named binary receipts even though its translation fibres began in characteristic three.
