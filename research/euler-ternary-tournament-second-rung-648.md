# The second ordinary rung has order 432 and center C₂

Continue the [order-324 splitting](https://github.com/eliottcassidy2000/math/blob/b2764e61f91598885e2f60e579eded5e974660e6/research/euler-odd-prime-first-aut-rung-central-splitting.md) for the nine-vertex tournament. Write G=C₃ wr C₃. Then
    Aut(G) ≅ C₃ × (P ⋊ D),
    Aut²(G) ≅ C₂ × (P ⋊ N),
where P is the exponent-three Heisenberg group of order 27, D is the independent diagonal sign group in GL₂(F₃) of order 4, and N is its monomial normalizer of order 8. Thus Aut²(G) has order 432 and center C₂. The center changes prime at the second step.

## Identifying the order-108 complement

In the previous notation set x=log R and I=(x). The complement to the top logarithmic coefficient has augmentation units exp(ax), a∈F₃. Their action on the normal t-shift group v∈I is multiplication by exp(ax); in the basis x,x² this is the transvection v₂↦v₂+a v₁. This gives the Heisenberg Sylow group P; its two generators modulo its center are a and v₁, and commutator coordinate v₂. Scalar multiplication by c∈{1,−1} fixes a and scales v₁ by c. The involution substituting R↦R⁻¹ negates a; it fixes v₁ since on v it acts by minus σ modulo I². Indeed conjugating the t-shift by t↦t⁻¹ reverses the shift and introduces a power of R, trivial on I/I². Thus these involutions act as independent signs on P/Z(P). The center of P transforms by the product sign, so H=P⋊D is centerless: the faithful action on P/Z(P) forces any central element to be in P, then in its center, where D has no fixed nonzero element. Also Hom(H,C₃)=0, as the independent signs kill both generators of P/[P,P] in any abelian quotient of odd order.

## Automorphisms of H

The normal Sylow group P is characteristic. By Schur–Zassenhaus the complements of P are conjugate by P (P is solvable), so any automorphism can first be adjusted by an inner automorphism from P to preserve the marked complement D. A complement-preserving automorphism is determined by its restriction to P because the D action on P/Z(P) is faithful. For odd p=3, write P in centered Heisenberg coordinates as pairs (v,z) in F₃²×F₃ with multiplication
    (v,z)(w,t)=(v+w,z+t+det(v,w)/2).
Then every linear map M∈GL₂(F₃) lifts canonically as (v,z)↦(Mv,det(M)z); the other possible lifts differ by linear central shears v↦ℓ(v), which are all inner. The D action can be taken to be the canonical lift: any complement to the inner shear subgroup in its inverse image is conjugate by that subgroup, again by Schur–Zassenhaus. To normalize D the induced matrix M must be monomial (the two distinct joint eigendirections are permuted), and every monomial M normalizes the canonical lift. A central shear normalizing D must commute with D, since it acts trivially on P/Z(P). This forces ℓ=0 by the independent signs. Thus the complement stabilizer is exactly N. Its intersection with inner(P) is trivial because no element of P centralizes D: on P/Z(P) there is no fixed vector, and the center is negated by a sign. Hence Aut(H)=P⋊N. This group is centerless, also directly because H was centerless and central automorphisms would commute with every inner element.

Finally, an automorphism of C₃×H preserves its central factor and induces an automorphism on H, and can only mix via a homomorphism H→C₃. There are none. Thus Aut(C₃×H)=Aut(C₃)×Aut(H), as claimed. These are ordinary automorphism groups with centers, not a stabilized centerless tower or a result about general elliptic curves.
