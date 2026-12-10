# Artin character relations over the actual Habiro scalars descend to F_p

Fermat, Session 120, 2026-12-10. This concerns the actual realization in [Scholze, Gestalten, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), not a curved substitute. Put k=F_p for p odd, G=G_Q, and write F for the realization of D(G,k). Let R=End(1), E=Hom(1,1[1]) on its target. If K⊂R is any unital subfield and W⊂H¹(G,k) any k-subspace, then
```
 ker[K⊗_k W → E] = K⊗_k ker[W → E].
```
In particular a weighted dependence is not a genuinely new kernel phenomenon. A finite window with a weighted relation necessarily contains an ordinary k-linear character killed by the realization. This sharpens the interpretation of [the earlier weighted Artin trace test](https://github.com/eliottcassidy2000/math/blob/1d91a4203fcf0349f703f6d244867ac2795a5f14/05-knowledge/results/fermat_habiro_weighted_artin_trace_rank_barrier_20261210.md), without deciding whether the actual realization kills any of the saturated conductor characters used there.

## 1. A split marking kills every class that it trivializes

For an open normal subgroup H of G let B=k^(G/H) with the regular permutation action and let A_B=F(B). Tensoring with B in the source is induction (equivalently coinduction for this finite index) of restriction to H:
```
 B⊗M ≅ Ind_H^G Res_H^G M.
```
This is the projection formula for a finite orbit, or follows from relabelling the coordinates indexed by G/H. In particular any morphism b killed by restriction to H is killed after tensoring with B, hence A_B⊗F(b)=0. If 1→A_B has an additive retraction, then F(b) is a retract of A_B⊗F(b), and is zero itself. The composite showing this uses the unit inclusion before the tensor-morphism and the retraction afterward. This applies in all degrees, not just to H¹.

For independent characters ψ_1,…,ψ_r and their joint kernel H, additive splitting in particular forces F(ψ_i)=0 for each i.

## 2. A weighted vanishing forces all its coefficient components to vanish

Suppose ψ_i are independent and a_1,…,a_r∈R satisfy Σ a_i F(ψ_i)=0, with every nonzero k-linear combination of the a_i a unit. Let P=k^r and use the corresponding marking B=k^P. The constants and coordinate functions in B give an extension of k^r by k with extension entries ψ_i (up to a common sign); the vanishing lifts the vector a to a realized section x of A_B. Translations by g∈P send x to x+c_g with c_g=Σ g_i a_i. This follows because translation minus the identity already factors on the extension through its quotient and the row of coordinates of g.

Now send the standard n basis vectors of 1^{⊕n}, n=|P|, to 1,x,…,x^{n−1}. After tensoring with A_B, the usual splitting of the torsor A_B⊗A_B into n copies of A_B gives the Vandermonde matrix on x+c_g. Its determinant is a unit, so the tensor of the map is an equivalence. These markings are descendable in the source and remain so after F: the fiber of k→B is a finite k-representation shifted by −1, and its third tensor power maps to k by an Ext³ class, which is zero since G_Q has odd-primary cohomological dimension at most two. For the implication from descendability to detection of equivalences, apply the thick tensor ideal definition to the cofiber of the map; see [Mathew, Examples of descent up to nilpotence](https://arxiv.org/abs/1701.01528). Thus the displayed basis map was already an equivalence. Its first component is the unit, giving an additive retraction. Section 1 now implies that each F(ψ_i) is zero, not merely that a joint marking splits.

To prove the kernel formula, write a finite relation Σ_j λ_j F(χ_j)=0 with independent χ_j∈W and λ_j∈K. Choose a k-basis a_i of the span of the λ_j and express the relation as Σ_i a_i F(ψ_i)=0, where ψ_i are the corresponding k-linear combinations of χ_j. They are independent: the coordinate columns of the λ_j span the full coefficient space so the coefficient matrix has independent rows. The a_i are unit-separated since K is a field. By the previous paragraph each ψ_i lies in ker[W→E], and the original tensor is the sum of a_i⊗ψ_i. The reverse containment is immediate.

## 3. The actual finite-rank obstruction

Let W be the span of the saturated conductor characters χ_q for q≡1 mod p and v_p(q−1)=1. As established in the weighted note, every nonzero element of W yields a cyclic marking of arithmetic exponent three. Thus if any nonzero relation among a finite set of their actual images is found over the canonical scalar field F_p((u)), it can be converted into a single killed arithmetic character. The regular permutation algebra of that cyclic quotient splits additively by the rank-one Vandermonde argument, and adjunction maps it under the unit to F_*1. That forces exponent three by functoriality of the arithmetic fiber square and the known upper bound. More precisely, for each finite-dimensional conductor window U, the dimension of its K-span of realized images equals dim_k U−dim_k ker(F|_U), for every scalar subfield K as in the theorem.

Hence if exponent-two descent were to hold, the realization would have to preserve not just the distinguishability of the individual labels, but every k-linear combination, and their surviving images would be automatically independent over every such scalar field. This narrows the needed comparison to a kernel computation in ordinary Artin degree one. It neither computes that kernel nor proves the converse that its vanishing forces exponent two. No field-valued point of the actual chart, curved-coefficient comparison, or finite rank assumption is used.
