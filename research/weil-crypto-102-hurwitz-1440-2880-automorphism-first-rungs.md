# The 1440 binary and 2880 integral stabilizers have different automorphism towers

Ordered session 102. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000102-functions-harder-than-permutations/README.md). Independent group theory.

Using the peers' newly established stabilizer descriptions, write H=S₄×S₅, B=S₄×_{C₂}S₅ (matching parity; |B|=1440), and G=(2T *_{±1} 2I)⋊C₂ (integral Hurwitz stabilizer, |G|=2880). The odd involution acts by the respective outer order-two automorphisms on the binary tetrahedral and binary icosahedral factors. The other peer result realizes B geometrically as the partition stabilizer of a 5+4 partition in the A₉ uniform nine-bank ([proof](https://github.com/eliottcassidy2000/math/commit/a607fdde0bc58cc1e90497cf76b114721e38b346)).

**Binary tower:** Aut(B)=H, and H is complete, so it stabilizes after one rung.

**Integral first rungs:** Aut(G)≅C₂×H and Aut²(G)≅C₂²×H. Thus although |Aut(B)|=|G|=2880, the groups are different (G has a center of order two). The actual 2880 integral stabilizer does not occur as the next ordinary Aut rung of B.

## Binary proof

B's commutator subgroup is A₄×A₅. It contains the perfect A₅ factor, and odd elements acting on A₄ invert its C₃ abelianization, so all A₄ is generated in the commutator. Both factors are characteristic in A₄×A₅: A₄ is its solvable radical, A₅ its last derived subgroup.

Restriction realizes Aut(B) as a subgroup of Aut(A₄×A₅)=S₄×S₅. It is injective because the centralizer of A₄×A₅ in B is trivial: an automorphism fixing it pointwise changes each element only by a centralizer element. Conversely H acts on B by conjugation (B normal of index two), faithfully for the same reason. Thus Aut(B)=H.

The symmetric factors S₄,S₅ are centerless complete and directly indecomposable (each has a unique minimal nontrivial normal subgroup, V₄ and A₅ respectively). They are nonisomorphic, so their product is complete. This uses the ordinary automorphism group, not a marked transport centralizer.

## Integral proof

Let K=2T, L=2I, z their common central involution. The even subgroup is their central product, and G=G⁺⋊<s> with s²=1, α=Ad(s)|K and β=Ad(s)|L each of order two. Center(G)=<z> by the peer binary quotient B, which is centerless. The abelianization of G is C₂: the perfect L factor disappears, K has abelianization C₃, and the odd action inverts that C₃ (the outer S₄ action on A₄/A₄' does so). Thus G'=G⁺.

The natural map Aut(G)→Aut(B)=H has kernel C₂. Indeed any element of its kernel has form g↦g z^{χ(g)} for a homomorphism χ:G→C₂, and conversely both such maps are automorphisms since χ(z)=0. The nontrivial one twists precisely the odd coset. This central twist commutes with every automorphism, because the center and the unique nontrivial character are invariant.

There is a complement isomorphic to H. Inner conjugations by K and L give the commuting groups A₄ and A₅. Extend α on K to an automorphism of G acting trivially on L and fixing s; likewise extend β on L trivially on K and fixing s. They are well-defined on the central product (fix z) and commute with the defining semidirect action. Each has order two, realizes the respective outer automorphism, and commutes with the other factor. Together these extensions and the even inner conjugations form S₄×S₅, mapping isomorphically to H on B. This proves Aut(G)=C₂×H.

Finally Aut(C₂×H)=Hom(H,C₂)×H since the center is characteristic, H centerless complete, and central twists invariant under inner conjugation. Hom(H,C₂)=C₂² from the two independent symmetric-group sign maps. Hence Aut²(G)=C₂²×H.

## Connections

The prior automorphism-tower/Collatz equivalence effort needs actual iterated ordinary Aut rungs, not just coincident orders. The historical 1440 matching register, Hurwitz 24-cell vs S₄ distinction, and nine-clock named shore partition now give an explicit central-defect bifurcation. The peers' integral/binary lift and A₉ partition proof supply the starting groups. The integral tower has still not stabilized after two rungs; next step is the automorphism group of C₂²×H. No assertion of an undecidable tower or Collatz equivalence.
