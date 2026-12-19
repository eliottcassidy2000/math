# The full Frobenius orbit sum minimizes every integral projective defect

The [rank-two distance and half-displacement law](https://github.com/eliottcassidy2000/math/blob/20931bbfc65ee6bd34b29ed4c299f873561b1295/research/marked-projective-board-integral-descent-exact-lattice-distance.md) uses a tree. In all ranks one can instead read the optimum Smith vector from one **orbit-sum lattice**. This needs the actual relative maps, not just their pairwise Smith vectors.

Let K/Q_p be finite unramified of degree f, O its ring of integers, σ Frobenius. Consider a finite board of marked points of P^(r−1)(O) with a named projective frame, meaning r coordinate-spanning points and one further point with all coordinates nonzero relative to them. Suppose its unique frame normalization g sends the entire board into P^(r−1)(Q_p); otherwise no rationalizing map is possible. Use any matrix representative G and set
    L=G O^r,        S=Σ_(i=0)^(f−1) σ^i L.
Let β be the vector of Smith exponents of L⊂S, sorted nonincreasingly. **Among all maps rationalizing the board, β is the componentwise minimum primitive Smith vector, and one map attains it in every coordinate simultaneously.** Thus the minimum determinant depth is length_O(S/L), the minimum elementary-divisor spread is max β, and integral descent occurs iff S=L. This also gives one common minimizer for all increasing objectives of the vector.

## Proof by the least stable superlattice

Every rationalizing map is k g for a base projective map k: a transformation between two rational projective frames is defined over Q_p. For each k choose its scalar so that kg has an integral primitive representative, equivalently L⊂M but L⊄pM for the corresponding base lattice M. Such M is Frobenius-stable and contains every conjugate of L, hence contains S. Conversely S is Frobenius-stable and descends as a lattice to Z_p by unramified finite-étale descent: the product decomposition of O⊗_(Z_p) O into conjugate copies of O identifies the compatible semilinear maps with the faithfully flat descent datum. The descended module is a base lattice of the same rank. Also L⊄pS, since otherwise every conjugate would lie in pS, forcing S⊂pS. Thus M=S is allowed and is reachable by a base change.

For any other allowed M, the induced injection S/L→M/L proves monotonicity of the Smith vector, not just its sum. For each j≥0 the subgroup (p^j(S/L))[p] injects into (p^j(M/L))[p], so the number of exponents greater than j cannot decrease. This orders the sorted exponent vectors componentwise. The zero minimum exponent is the primitive normalization; the largest exponent is the spread.

Computationally one can stay in the original frame: take the lattice image of the block matrix formed by the f relative maps G⁻¹σ^i(G), including the identity. Its Smith exponents are all nonpositive (it contains O^r), and their negatives give β. The containment and coordinate picture is ordinary integral linear algebra; no archimedean comparison or global descent is inferred.

## Why the one-step Smith read stops being sufficient in rank three

Take unramified cubic K, choose α∈O of residue degree three, and use rank-three lattices
    L_1 = O(1,α,α²) + pO³,
    L_2 = O(1,α,0) + pO³.
In both cases the two residue lines for L and σL are distinct. Consequently the one-step relative Smith vectors of L and σL are both (−1,0,1): choose a residue basis adapted to the two lines and lift it. But for L_1 the three residue lines of the Frobenius orbit span all three dimensions, by a Vandermonde determinant on the three distinct conjugate residues of α. For L_2 they span the base coordinate plane. Thus the optimal primitive Smith defects are respectively (1,1,0) and (1,0,0), and their minimal determinant depths are 2 and 1. These lattices can be realized as G O³ when rationalizing a marked frame, so this is a genuine distinction in the same projective model. Pairwise relative Smith *vectors* miss how the directions from different conjugates overlap.

The pattern links the [whole relation signature versus pairwise shadow](https://github.com/eliottcassidy2000/math/blob/fa979df822a0cffec7c9f067eb470ced1b2fab01/research/residue-quotient-arrangement-complete-rank-signature.md), [shared-frame residue bounds](https://github.com/eliottcassidy2000/math/blob/17a4be34ae31b8e410494757938aa9a07b6ed129/research/fixed-frame-dvr-rank-defect-large-q-allocation.md), and [marked-frame gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). It is an exact unramified local construction, not an absolute shtuka or a proof of a global product inequality.

## At most r successive conjugates are needed, regardless of extension degree

The full orbit sum has a sharp rank cutoff. Let u=dim_k image(L→S/pS), i.e. the number of zero entries of the optimum Smith defect vector. It is positive by primitivity. Then
    S = L+σL+⋯+σ^(min(f−1,r−u))L.
Indeed reduce in the *intrinsic* quotient S/pS, not in an ambient coarse frame. Let W_i be the images there of the first i+1 conjugates summed. These start at dimension u. If W_i=W_(i−1) at any stage, then σW_(i−1)⊂W_i=W_(i−1), so this span is invariant and already contains the whole reduced orbit. Otherwise dimension increases at least one each time. By step r−u it is all S/pS; Nakayama makes the corresponding integral sum equal to S. Consequently no more than r−1 additional named comparisons are needed even if f is far larger. One can stop earlier when two successive lattice sums agree. Dualizing gives the same r-conjugate bound for the common intersection, since (Σ L_i*)* = ∩ L_i.

The uniform r bound is sharp when f≥r: take a residue degree-f element α and the lattice O(1,α,…,α^(r−1))+pO^r. Its first r distinct conjugate residue lines form a Vandermonde basis, and the first r−1 do not span. In the rank-three example of the main text, even the *whole list* of individual relative Smith vectors for i=1,2 agrees in the two cases; one must track their directions jointly to get the hull.

As a one-step upper bound, let e be the smallest nonnegative integer with p^e σL⊂L. Iterating inclusions gives p^(je)σ^j L⊂L, hence the largest optimal defect is at most min(f−1,r−u)e. This is a bound, not a replacement for the actual orbit directions.
