# The determinant seam for any number of distinct heights

Let p be odd. Put E=⊕_(i=1)^k (C_(p^a_i))^m_i with a₁>⋯>a_k>0, m_i>0. Write a_(k+1)=0, g_i=a_i−a_(i+1), and M_i=Σ_(j≤i)m_j. For any r≥1 consider the actual affine group Q=(E[p])^r⋊Aut(E), with the diagonal natural action. The two-height calculation of [Weil](https://github.com/eliottcassidy2000/math/blob/a1e348702086e927612fc9d4927005ad6ede3421/research/weil-two-height-cross-shear-determinant-and-center-map.md) extends without further cross relations:
    Q_ab ≅ ∏_i (Z/p^g_i)^×,
    Z(Q) ≅ {x∈(Z/p^a₁)^× : x≡1 mod p},
    x ↦ ( x^M_i mod p^g_i )_i.
In particular the image has order p^d, d=max_i max(0,g_i−1−v_p(M_i)), and the kernel has order p^(a₁−1−d). Every height and every multiplicity enters through its own gap and *cumulative* multiplicity, not through the isolated pairwise counts.

## Exact characters and relations

Scalar −1 kills the translations in abelianization. Write an automorphism of E in exponent blocks. Off-diagonal elementary shears are derived by a sign change on one block, and elementary determinant-one shears in each invertible diagonal block are likewise derived by a sign on one coordinate. Off-diagonal Gaussian elimination using the first block pivot, followed by induction, leaves only block determinants: all diagonal pivots are invertible since on E/pE the matrix is triangular by heights, and eliminating a longer block preserves the shorter diagonal blocks modulo p.

For each index i use the actual characteristic section
    p^a_(i+1) E / p^a_i E ≅ (Z/p^g_i)^M_i.
All shorter blocks have vanished on this section. Its determinant is an intrinsic character and on block diagonals reads the product of the first i determinants, reduced modulo p^g_i. These characters jointly surject: choose the determinants in order, correcting each current prefix modulo its gap while leaving the prior ones alone.

Adjacent opposite shears between heights a_i and a_(i+1) produce the relation multiplying determinant i by any u≡1 mod p^g_i and determinant i+1 by u^−1 reduced to the shorter height. Indeed put the short-to-long entry equal to u−1, the opposite entry equal to 1, and eliminate their product as in the two-height calculation. These relations already kill the entire common kernel: if every section determinant is one, use the first relation to make determinant 1 exactly one. The new second determinant is the old first-two prefix at the correct shorter modulus, so it is one modulo p^g_2; use the next relation. Continue to the last coordinate, where the gap is a_k and no residual unit remains. Thus higher mixed relations give no extra losses.

To read the center, commuting with −1 kills a possible translation part. In Aut(E), the separate block signs erase off-diagonals; commuting with the full diagonal linear groups forces scalar in each block. Cross shears equate adjacent scalars modulo the shorter height, so a single unit x modulo p^a₁ parametrizes them all. Acting trivially on E[p] means x≡1 mod p. On each intrinsic section the scalar determinant is x^M_i. Since principal units are cyclic for odd p, the largest surviving exponent length gives the order of their joint image as stated above.

## A sharp multiplicity budget for erasing all reads

At fixed ordered heights and odd p, full erasure is equivalent to divisibility p^(g_i−1)|M_i for every i. In particular the smallest total multiplicity attaining full erasure is obtained greedily: start M_0=0, and choose M_i to be the least multiple of p^(g_i−1) strictly exceeding M_(i−1). The rounding rule is monotone in the input, so induction proves simultaneous coordinatewise minimality among all positive multiplicity choices.

For p=5 and heights (7,4,2), the gaps are (3,2,2). The smallest fully invisible multiplicities are (25,5,5), giving cumulative values (25,30,35) and total 35. A single copy at each height leaves image order 25. The center itself is C_(5^6) in both cases. The test is on the actual affine group Q, not a claim that the full mixed clock at a later rung has this characteristic factor. The sections provide a concrete model for keeping several named comparison frames jointly rather than summing their determinant sizes.
