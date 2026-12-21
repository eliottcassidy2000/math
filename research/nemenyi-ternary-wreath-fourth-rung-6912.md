# The fourth ordinary ternary wreath rung is 6912

For G₀=C₃ wr C₃, the ordinary automorphism sequence reaches
```
|G₀|, |G₁|, |G₂|, |G₃|, |G₄| = 81, 324, 432, 1728, 6912,
Z(G₄) ≅ C₂².
```
The order 432 agrees with the actual group decomposition in both the [second-rung note](https://github.com/eliottcassidy2000/math/blob/6e13b855a12796f7ad7ca699206b070278dc8e58/research/euler-ternary-tournament-second-rung-648.md) and [Gauss's continuation](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/research/gauss-ternary-wreath-second-third-ordinary-aut-rungs.md): the product C₂ × (P ⋊ D₈) has 2·27·8=432. The former note's headline number is an arithmetic slip, not a competing group description.

## The input and its characteristic quotient

Use the explicit third rung G₃=(V×P)⋊L from Gauss, where P is the order-27 Heisenberg group, V=F₂², and L=⟨a,s | a⁸=s²=1, sas=a³⟩ has order 16. On P/Z(P), L is the semilinear group of the F₉ line, with a a generator of F₉× and s Frobenius. On V the action is a↦T, s↦1, where T is a nontrivial transvection (the quotient by ⟨a²,s⟩).

The normal Sylow 3-subgroup P is characteristic. An element centralizing P acts trivially on P/Z(P), so its L component is trivial and its P component lies in Z(P). Thus C_(G₃)(P)=V×Z(P). The 2-primary subgroup V of this abelian centralizer is characteristic. Thus every automorphism induces one on Q=G₃/V=P⋊L. This Q is centerless and complete, as follows. As in Gauss's normalizer argument, an automorphism preserves P and can be adjusted to preserve L by conjugation by P. Its restriction to P then lies in the linear normalizer of L: the central shears in Aut(P) are inner and a normalizing shear must be fixed by the scalar −I in L. Also C_P(L)=1, since −I fixes no vector and s has determinant −1 and negates the center. Hence Aut(Q)=P⋊N_(GL₂(F₃))(L). The normalizer is L itself: elements outside ⟨a⟩ have order at most 4, so ⟨a⟩ is characteristic in L. The normalizer of ⟨a⟩ is exactly the F₉-semilinear group; conjugating a to a power with its same characteristic polynomial permits powers 1 or 3, and the centralizer is F₉×. This proves completeness and centerlessness.

The quotient map Aut(G₃)→Aut(Q)=Inn(Q) splits via conjugation by the embedded Q=P⋊L in G₃; no element of this Q is central in G₃ because Q itself is centerless. An element of the kernel fixes P pointwise, as P maps bijectively to its image in Q, and is specified by a linear invertible B on V and a function d with l↦d(l)l on L. The precise constraints are B∈C_(GL₂(F₂))(T)=⟨T⟩ and d∈Z¹(L,V), that is d(lm)=d(l)+l·d(m). Conversely these conditions define an automorphism because the induced maps on V and Q are invertible. Composition on this kernel is (d,B)(e,C)=(d+B e,BC).

## Eight crossed homomorphisms and the new center

Put u=d(a), v=d(s). The two order relations are automatic: the sum of eight terms under T and of two under 1 vanish. The remaining relation sas=a³ yields

    (1+T)(u+v)=0.

This leaves eight choices. The kernel K therefore has order 16; T acts on its three-dimensional cocycle space as a transvection, with fixed space given by u,v∈ker(1+T). In particular K≅D₈×C₂. The total order is |Q||K|=432·16=6912.

A central element of G₄ has trivial image in Q, so lies in Z(K). Because T acts nontrivially, Z(K) consists exactly of the four cocycles fixed by T with B=1. These take all values in the fixed line V^L. Each is fixed by the embedded Q in Aut(G₃): if α(l)=d(l)l, then the commutator of α with conjugation by l is conjugation by d(l), which is trivial when d(l) lies in V^L. Conjugations by P already commute with α. Thus Z(G₄)=Z(K)=C₂². No assertion about stabilization at a later rung is needed. This is the ordinary tower of the unmarked tournament group; it does not determine the tower of a chosen regular translation subgroup.
