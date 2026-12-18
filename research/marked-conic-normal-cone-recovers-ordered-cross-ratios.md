# The normal cone still knows the marked cross ratios

The [conic-order degeneration](https://github.com/eliottcassidy2000/abstract-structures/blob/5978178bb72e032edfb191241806a9ccabe7dc20/abstract-concepts/witt-marked-conic-normal-cone-exact-relations.md) has numerical presentation data depending only on the number of marks. But its multiplication remembers **which points were marked**. Already plane degrees at most three reconstruct the ordered points on the conic up to projective equivalence. Thus identical Hilbert, generator and relation counts do not identify even this associated graded algebra. The additional degeneration which retains just one leading exponent should not be confused with the full conic-order normal cone. All statements concern the model, not the complete original Witt carrier.

Let C be a smooth split conic over K, with distinct rational named marks P_i. Let A be the independently tagged plane algebra, and G its associated graded by order along Q. Write G_(m,n,k) for plane degree m, tag vector n, and conic index k. Under the binary parametrization, this piece consists of binary forms of degree 2(m−2k) with vanishing at least max(n_i−2k,0) at P_i. The multiplication is multiplication of binary images and addition of these gradings.

## Reconstruction inside the normal cone

Let E=G_(1,0,0). The untagged index-zero multiplication Sym² E→G_(2,0,0) has a one-dimensional kernel: it gives the plane conic intrinsically in P(E*), since the untagged algebra at k=0 is the binary second Veronese.

Choose any nonzero q_0 in G_(2,0,1) and any nonzero q_i in G_(2,e_i,1), where e_i is the i-th mark unit. Multiplication by q_i is an isomorphism
```
E  →  G_(3,e_i,1).
```
Indeed both spaces identify with the full space of binary quadratics, since e_i−2 is nonpositive, and q_i is a nonzero constant after dividing by Q. In that same target consider the image of G_(1,e_i,0) under multiplication by q_0. Pull it back through the displayed isomorphism. The result is exactly the two-dimensional pencil of binary quadratics vanishing at P_i. Scalar choices of q_0 and q_i do not affect it. Its annihilator in E* is the desired named point on the recovered conic.

Consequently any K-algebra isomorphism preserving all gradings induces a projective equivalence of the named configurations. Conversely an equivalence of split marked conics induces such an isomorphism by the binary model. Allowing a permutation of the tags corresponds to unordered configurations. An ordered cross-ratio can therefore be recovered from a handful of low-degree products, even though the index-zero multi-tag boundary by itself is the same Veronese abstractly for every configuration with the same number of marks.

## Reconstruction before degeneration, without choosing Q in advance

Let E=A_(1,0), U_i=A_(1,e_i). The product E⊗U_i→A_(2,e_i) has a unique relation up to scalar. In coordinates it is a⊗(b t_i)−b⊗(a t_i), where a,b are an independent basis of the plane pencil at P_i. This is the whole kernel because the only syzygy of two independent linear forms in degree one is their alternating one. Contracting the tensor against U_i* recovers the plane pencil in E, hence P_i.

The same relation lets us recover the actual tag variable up to scalar in the fraction field. Write it as a⊗v−b⊗u. Then u/a=v/b equals a nonzero scalar multiple of t_i. Dividing the line A_(1,2e_i) by the square of this tag gives precisely the tangent line in E. With at least three marks, the three recovered tangencies determine C: any other candidate conic would restrict to a binary quartic vanishing with multiplicity at least two at three distinct points, so it is already the same conic. Thus the originally tagged plane algebra also reconstructs the marked conic using products only through degree two and the indicated fraction-field comparison. No ambient coordinate names or tag-forgetting map were required.

For example over F5 the ordered marks (∞,0,1,2) and (∞,0,1,3) have identical numerical counts, but the two graded algebras in either reconstruction are not isomorphic with all four tags fixed: a projective automorphism of P¹ fixing the first three must be the identity. This is a finite geometric counterpart of [preserving the cross-pair mark rather than only within-pair projections](https://github.com/eliottcassidy2000/abstract-structures/blob/65d901e5a9c90188d3d7616878b2266ba1c3e457/cards/projective-power-gate-cross-pair-mark.md). It supplies a concrete overlap datum, not a global gluing theorem.

## Even the equal-tag normal cone retains the unordered configuration

In the equal-tag subalgebra keep just the common mark n, with all s original points still constrained. Recover the untagged plane conic exactly as above. Write q_1 for any nonzero class of plane degree two, common tag one, conic index one. Such a line exists because after division by Q no lower condition remains in that component. For any m≥ceil(s/2), multiplication by q_1 identifies the untagged index-zero binary forms of degree 2m with G_(m+2,1,1) in the equal-tag grading. Multiplication by q_0 sends the common-tag-one index-zero piece into the same target. Pulling back as before gives the linear system (prod_i ell_i) K[u,v]_(2m−s). Its common zero divisor is exactly the unordered mark set: the full residual binary system has no base point. It suffices to use m=ceil(s/2), where the pulled-back system has dimension one or two. Thus equalizing the tags loses their names, not their geometric positions, even though its normal-cone generator and relation counts depend only on parity. This adds moduli information to the equal-tag normal-cone computation; it does not classify isomorphisms that forget the plane, tag and conic gradings entirely.
