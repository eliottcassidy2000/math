# An all-order link-sum certificate for simultaneous binary splitting

Extend the [three-filtration distributivity defect](https://github.com/eliottcassidy2000/math/blob/6a838ece333f7a2dd4ce3ca4e197b86ac8a67ddf/research/absolute-shtuka-three-filtration-boolean-gluing-defect.md). Work in the elementary rank model over any field. Let A_i be n subspaces of V, put W_I=intersection over i in I of A_i, and put W_empty=V. For each I retain one extra rank: the rank of the **sum** L_I of all W_(I∪{j}), j outside I. Equivalently read the dimension q_I of W_I/L_I. These link ranks, not the intersection table alone, give an exact certificate:

```
The family has a common adapted basis iff Σ_I q_I = dim V.
```

In fact the sum is always at least dim V. If the full table has Boolean Möbius atoms m_I, then simultaneous splitting is equivalent to q_I=m_I at every node, whether or not nonnegativity of the m_I was assumed.

**Proof.** Process subsets in decreasing size. Choose a complement U_I of L_I in W_I. By descending induction, W_I is spanned by the already chosen U_J for strict supersets J plus U_I: every strict superset is contained in an immediate child and the immediate children span L_I. In particular the assembled vectors span V. Their total number is Σq_I. At equality they are independent, and each A_i is spanned by exactly the named blocks having i in their label. Conversely in a common coordinate basis W_I has the coordinate blocks indexed by supersets of I, and taking its link quotient leaves only the block with label I. That block size is precisely m_I. These dimensions sum to dim V by Möbius inversion, proving the second formulation as well.

The nonnegative total excess Σq_I−dim V is invariant under adding any independent completely split family as a direct summand: both the links and their quotients commute with blockwise direct sums. In particular all-low padding can repair a numerical law but cannot remove this obstruction. For a triple, this total excess is exactly the earlier Δ: at nonempty nodes q_I=m_I by the ordinary two-space sum formula; only the empty node has q_empty−m_empty=Δ.

**A hidden circuit of every order.** For n≥3 in n-space take the n−1 axis lines and their sum line in the same (n−1)-plane. Compare them with n independent coordinate axes. All intersection ranks agree, and the numerical law is one atom of dimension one on each singleton and zero elsewhere. Every proper subfamily of the circuit lines does split: removing any line leaves an independent set (the relation has all coefficients nonzero, in any characteristic). Yet the full circuit has q_empty=1 rather than 0, and total excess one. For n=4 this gives a four-site obstruction invisible to every triple splitting test. The theorem detects it by one missing rank at the empty link, not by another pairwise Gram check.

This concerns simultaneous splitting over a field in the ordinary binary model. It neither constructs compatible integral/Frobenius lifts nor asserts a defect in the source's special Gaussian family.
