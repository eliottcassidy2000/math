# The first winding forces full commutation for every odd clock

[Shannon proved this for the triangular clock](https://github.com/eliottcassidy2000/math/blob/528b7bd258f923dfe09bfd09881c4b6bca30be13/research/shannon-triangular-depth-ten-forces-abelian-depth-eleven-exact-all-models.md). The argument extends to *every odd* ℓ=2k+1≥3, prime cyclotomic or composite reduced-cycle. Thus the [abelian rank staircase](https://github.com/eliottcassidy2000/math/blob/17f179e7c31a4f7450a5aef8f55f87e7dcca1514/research/nemenyi-odd-clock-exact-abelian-translation-rank-staircase.md) describes the **actual** translation subgroup of the universal marked group from the first winding at 2ℓ+4. Only the earlier steps are abelian-envelope statements.

Let a_i=b^i a b^{-i}, indices mod 2ℓ. At depth 2ℓ+4, all pairs of circular distance ≤k commute: their explicit commutator costs at most 4k+4=2ℓ+2. For 1≤h≤k, a full winding with four marks gives
`a_i^s a_(i+h)^t = a_(i+ℓ)^s a_(i+h+ℓ)^t`
when t=−(−1)^h s. Indeed the periodic translation coordinates cancel across the antipodes, and the dihedral coordinate cancels because the signed alternating sum is zero. The word uses the phases 0,h,ℓ,h+ℓ in order after rotating i to zero; the opposite same-shore pair commutes, so their inverse letters can be written in the required order.

Split ℓ into three positive lengths u,v,w≤k, for instance (k,k,1). On the first shore choose signed names x,y,z at heights 0,u,u+v; on the second choose their same-sign antipodes A,B,C. Assign signs so the displayed windings read
`xy=AB,  yz=BC,  zA=Cx.`
The first two signs prescribe the third consistently: the product of the three sign transfers is (−1)^3(−1)^ℓ=+1. The last winding starts at u+v and crosses to ℓ. All six adjacent pairs in the cyclic list x,y,z,A,B,C commute, by the short-commutator budget.

From the first two equations,
`C = B^−1 y z = (xy)^−1 A y z = A x^−1 z`,
using that A commutes with AB=xy. Then zA=Cx gives zA=A x^−1 z x, so x and z commute because z and A do. Consequently C=A z x^−1, and the adjacency commutation of C with x forces A to commute with x. Rotating shows that every antipodal pair commutes.

To finish, set D_i=a_(i+ℓ)^−1 a_i. The h=1 winding gives D_i=D_(i+1)^−1. Therefore each name commutes with the *same* D (or its inverse), by antipodal commutation, so D is central in the translation subgroup. Replacing any name by its antipode multiplies it by a central element. Every pair can now be brought within distance k: reduce the difference modulo ℓ and choose the centered representative. So every translation pair commutes. Together with the known integral winding kernel, this identifies the entire translation group as the rank-(ℓ+1) companion lattice until 4ℓ, not merely its abelianization.

The reusable move is a signed three-piece semicircle: local commutation at each short leg and coherence of their signs force a global opposite-pair relation. This is a concrete gluing test in the sense of the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), not a finite-table halting reduction. It also makes the familiar 3→5 move explicit: the legs 1,1,1 become 2,2,1, but the same product of three sign transfers closes.
