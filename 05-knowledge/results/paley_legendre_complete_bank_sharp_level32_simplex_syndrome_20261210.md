# Level 32 is sharp for the complete Legendre puncture bank

December 10, 2026. The [isolated commutator construction](paley_legendre_level32_isolate_puncture_commutators_20261210.md) proved a level-32 product inclusion for arbitrary distinct puncture triples. Here is a matching obstruction and the exact joint coarse size when **all** triples of \(m\ge3\) points are used; arbitrary orderings of their three punctures are allowed.

Put \(r=\binom m3\). Write \(G\) for the joint geometric \(2\)-adic image and \(G_k=G\cap K_k^r\), with \(K_k\) the principal level-\(2^k\) subgroup. Then
\[
 \bigl(\dim_{\mathbf F_2}G_k/G_{k+1}\bigr)_{k=1}^4
 =
 \begin{cases}
  (2,3,3,3)&m=3,\\
  (3,6,6,12)&m=4,\\
  (m-1,\binom m2,\binom m2,2\binom m3+\binom m2)&m\ge5.
 \end{cases}
\]
For \(m\ge6\) the final rank has deficit \(\binom m3-\binom m2>0\) relative to fully independent charts. Thus level 16 fails and **level 32 is optimal**, even before imposing square signs. For \(m=4,5\) level 16 suffices and is sharp; for \(m=3\) level 4 suffices and is sharp. These statements also hold with the endpoint square signs fixed to their geometric identity. Indeed all loops squared and all commutators used below kill those signs, and the level-32 product did so already.

## Vertex, pair, and triple generators

Use geometric puncture loops \(g_1,\ldots,g_m\) with product 1, so \(g_1,\ldots,g_{m-1}\) generate the pro-2 image. The relation and generation over odd characteristic follow from the same tame pro-2 specialization as in the level-32 proof. In a chart \(T\), \(g_v\) is trivial if \(v\notin T\); otherwise, up to central sign, \(g_v=I+2N_{v,T}\) with the three distinct reduced nilpotents. Denote their respective reductions by \(E,F,I+E+F\) in a basis of two reduced axes. In the quotient \(\mathfrak{sl}_2(\mathbf F_2)/\mathbf F_2 I\) the three reductions are nonzero, distinct, and sum to zero. Thus, projecting the level-one generators modulo the central direction in each chart, the only relation among all \(m\) vertex vectors has every coefficient equal (look at each triple). On omitting \(g_m\) they are independent, giving level-one rank \(m-1\).

The square \(g_v^2\) has level-two leading vector \(\overline{N}_{v,T}\) in its charts. The commutator \([g_v,g_w]\) has central leading vector \(I\) on exactly the triples containing \(\{v,w\}\), because the bracket of two distinct nonzero reduced nilpotents is \(I\). Denote these central masks by \(P_{vw}\). The masks with \(v,w<m\) are independent: test at \(T=\{v,w,m\}\). Together with the vertex squares their leading vectors give dimension \((m-1)+\binom{m-1}{2}=\binom m2\) at level two. Squaring preserves the leading vector when starting at level at least two; the same lower bound follows at level three.

Every triple commutator is trivial modulo 16. For three distinct punctures this is the earlier explicit calculation. With a repeated puncture, use the same local computation in a chart containing the two first punctures: \(A=I+2uE,\ B=I+2vF,\ C=I+2P\) with \(\bar P=\bar E\) or \(\bar F\) in place of \(I+E+F\). As before
\[
 X=[A,B]-I\equiv4uvH+8(-u^2vE+uv^2F)\pmod{16},
 \quad
 X-CXC^{-1}=2[X,P]+4PXP.
\]
Mod 32 this gives \(16(\bar P+I)\): the first term from \(H=\operatorname{diag}(1,-1)\) gives \(16\bar P\), and exactly one of the \(E,F\) terms now gives \(16I\). The last term vanishes since \(\bar H=I,\bar P^2=0\). In a chart missing any puncture the commutator is identity. Thus the quotient mod 16 has class at most two. Its normal forms are products of the \(m-1\) listed generators with exponents modulo 8, and their \(\binom{m-1}{2}\) pair commutators with exponents modulo 4. Their orders divide those moduli because they start at levels one and two. The resulting upper bound on log-size is \(3(m-1)+2\binom{m-1}{2}\), exactly the sum already proved at the first three levels. In particular every such mod-16 normal form is unique.

## The last correction is a simplex syndrome

Modulo 32 the triple commutators are central. Their span at level four is exactly the direct product of the two-dimensional planes
\[
 W_T=\operatorname{span}\{I+\overline N_{v,T}:v\in T\}.
\]
Inclusion follows from the local calculation for distinct and repeated punctures, and the reverse inclusion holds since two orders of the three distinct puncture loops isolate that chart and give its two independent plane vectors. Collection of words in the class-three quotient mod 32, followed by uniqueness of the mod-16 normal form, shows that the only further generators of \(G_4/G_5\) are the eighth powers of vertex loops and fourth powers of pair commutators. The quotient of each chart by \(W_T\) is one bit: it reads 1 on both \(I\) and each of its three reduced nilpotents. Consequently in this residual triangle-address space the leftover subgroup is exactly
\[
 V+P,\qquad
 V=\{(x_a+x_b+x_c)_{abc}:x\in\mathbf F_2^m\},\quad
 P=\{(y_{ab}+y_{ac}+y_{bc})_{abc}:y\in\mathbf F_2^{\binom m2}\}.
\]
One can freely include the last vertex and its incident pairs in this formula: the sum of all vertex masks is the all-ones vector, already a sum of pair masks; each star of pair masks sums to zero.

The pair space has dimension \(\binom m2-(m-1)\) and is exactly the kernel of the tetrahedron syndrome, which sums the four triangle values in each four-set. To see the converse, kill the triangles through a reference vertex using pair masks on pairs avoiding it; the tetrahedron tests through that vertex now kill every triangle. On a vertex mask the syndrome at \(Q\) is \(\sum_{v\in Q} x_v\), because each vertex appears three times. For \(m\ge5\) vanishing on all four-sets forces all \(x_v\) equal, by comparing four-sets differing at one vertex. Thus the gain over the pair space is \(m-1\), and \(\dim(V+P)=\binom m2\). For \(m=4\) the pair space has dimension three and the syndrome has one available vertex direction; for \(m=3\) there is only one triangle bit. Adding the \(2r\) plane directions proves the stated ranks. In particular the obstruction is explicit: a residual triangle assignment must have tetrahedron sums arising from one common vertex address. Numbering the charts or taking their individual determinant-one tables separately cannot impose that condition.

A filtered finite group replay with \(I+2E,I-2F,((I+2E)(I-2F))^{-1}\) in sorted triples, closing under squares and commutators mod 32, gave the four ranks above for \(m=3,\ldots,8\). The argument proves the rank for all \(m\), not only that range.
