# Four disjoint swaps have exactly one order-four carry

December 10, 2026. Euler found the Pfaffian order-four obstruction and observed the Smith law in finite modular calculations. The all-\(n\) proof uses the [triple swap identity](tournament_disjoint_triple_swap_smith_contraction_20261210.md) as a local transport: doubled oriented four-wedges can move a vertex, but a triangle of moves reverses their sign. This bounds the higher carry exactly.

Let \(n\ge8\), \(W=\ker(\sum:\mathbb Z^n\to\mathbb Z)\), and \(D_4\) be generated in \(\Lambda^4W\) by all wedges of four disjoint difference pairs. Put \(N=\binom{n-1}{2}\). Then
\[
 \Lambda^4W/D_4\cong(\mathbb Z/2)^{N-1}\oplus\mathbb Z/4.
\]
Moreover \(D_4\) is the joint kernel of ordinary dot contraction modulo 2 and of the lifted Pfaffian contraction modulo 4, specified below. Thus the rule is not merely a list of invariant factors.

## 1. Transport twice a four-wedge

Choose the anchor \(n\) and \(f_i=e_i-e_n\). For any five distinct nonanchor indices \(a,b,c,i,j\), use the triple identity for \(2f_a\wedge f_b\wedge f_c\) on a six-vertex set avoiding \(i,j\). This set fits even at \(n=8\): take the anchor and \(a,b,c\) and two spare vertices. Wedge its representation by the disjoint pair \(e_i-e_j\). In the quotient,
\[
 2 f_a\wedge f_b\wedge f_c\wedge f_i
   =2 f_a\wedge f_b\wedge f_c\wedge f_j.
\]
The graph of four-subsets under single substitutions is connected, so every doubled basis vector agrees up to sign with one generator \(u\). Now abbreviate \(2 f_a\wedge f_b\wedge f_c\wedge f_d\) by \(u\), and let \(e\) be another index. Replace \(d\) by \(e\) with \(a,b,c\) fixed, giving \(2f_af_bf_cf_e=u\) in wedge notation. With \(a,b,d\) fixed, replace \(c\) by \(e\), giving \(2f_af_bf_df_e=-u\). Finally with \(a,b,e\) fixed, replace \(c\) by \(d\); the two readings are \(-u\) and \(u\). Thus \(2u=0\). This proves that the entire quotient is killed by 4 and its doubled subgroup has dimension at most one over \(\mathbb F_2\).

## 2. Read the remaining carries and prove exactness

Let \(\Omega(f_i,f_j)=1\) for \(i<j\) and extend as an alternating integral form. Modulo 2 it is the dot product on \(W/2W\). On any two disjoint difference factors it is even. Thus the divided second contraction, the scalar Pfaffian
\[
 \Pi(x_1\wedge x_2\wedge x_3\wedge x_4)
 =\Omega(x_1,x_2)\Omega(x_3,x_4)
 -\Omega(x_1,x_3)\Omega(x_2,x_4)
 +\Omega(x_1,x_4)\Omega(x_2,x_3),
\]
vanishes modulo 4 on \(D_4\). On each increasing anchored basis four-wedge it is \(1-1+1=1\). Hence the doubled subgroup is nonzero and there is exactly one cyclic summand of order 4.

For clarity, the mod-2 disjoint-swap span is the two-row Specht module of shape \((n-4,4)\): under the basis of four-subsets of \(\mathbb F_2^n\), the \(2^4\) choices of one endpoint per matched pair are exactly the column polytabloid. Its dimension is \(\binom n4-\binom n3\) by the standard tableau basis. Thus its codimension in \(\Lambda^4(W/2W)\) is \(N=\binom{n-1}{2}\), the number of nonunit factors of the now-exponent-four quotient. This proves the Smith law.

Finally, on \(\Lambda^4(W/2W)\) the mod-2 kernel is exactly the joint kernel of one dot contraction (to \(\Lambda^2(W/2W)\)) and the divided second contraction (to scalars). To see this apply [James's kernel-intersection theorem, as stated by Hemmer](https://www.math.buffalo.edu/~dhemmer/Papers/CombinatorialSpechtcohomology.pdf#page=3) to the two-row Specht module. The remaining deletion maps are exactly the even deletions of two and four indices: one deletion vanishes on the root exterior space, and three deletions factors as two followed by one in characteristic two. Even deletions in the ambient four-subset coordinate basis are the divided contractions by the alternating form with off-diagonal entries 1. Restricted to the root space that form is the dot product, and there are three pairings of four removed vertices, an odd number, so the four-deletion scalar is exactly \(\Pi\bmod2\). The proposed integral joint kernel therefore has mod-2 codimension \(N\), and additionally excludes \(2 f_a\wedge f_b\wedge f_c\wedge f_d\), whose \(\Pi\) is 2 modulo 4. Its index is at least \(2^{N+1}\), already the exact index of \(D_4\) by the Smith law. Since it contains \(D_4\), equality follows.
