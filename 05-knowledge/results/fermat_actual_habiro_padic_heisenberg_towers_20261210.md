# Stable nonabelian towers on the actual Habiro scalar affine

Fix an odd prime \(p\) and suppose the actual characteristic-\(p\) scalar affine \(X=\operatorname{Spec} R\) is connected. Write \(P=\pi_1(X)^{(p)}\) for the maximal pro-\(p\) quotient and \(T=\operatorname{Hom}_{\rm cont}(P,\mathbf Z_p)\) for the [stable scalar Witt module](fermat_actual_habiro_stable_witt_module_20261210.md). For any \(a,b\in T\), the prescribed pair lifts to a continuous homomorphism
\[
  P\longrightarrow U_3(\mathbf Z_p),\qquad
  g\longmapsto
  \begin{pmatrix}1&a(g)&z(g)\\0&1&b(g)\\0&0&1\end{pmatrix}.
\]
If the reductions of \(a,b\) are independent, **every** such lift is onto. None of those surjective towers can come from \(G_{\mathbf Q}\), even on forgetting the two marks: \(G_{\mathbf Q}\) has just one independent \(\mathbf Z_p\) character and \(U_3(\mathbf Z_p)\) has two. This is an inverse-limit nonabelian gap, distinct from the [finite Heisenberg tame obstruction](fermat_actual_habiro_heisenberg_scalar_embedding_gap_20261210.md).

The fiber of lifts with prescribed pair is a torsor under \(T\) before conjugation; after conjugation in \(U_3(\mathbf Z_p)\) it is a torsor under \(T/(\mathbf Z_p a+\mathbf Z_p b)\). When the reductions are independent this is a completed free module on the remaining mod-\(p\) basis directions. At level \(n\) the analogous module governing conjugacy classes is \(S_n/\langle a_n,b_n\rangle\) for \(S_n=H^1_{\rm et}(X,\mathbf Z/p^n)\). If \(\dim S_1=d<\infty\) and the reductions are independent, the exact number of conjugacy classes above the pair at level \(n\) is \(p^{n(d-2)}\); in rank two there is only one at every level and at the limit.

## Constructing a compatible lift

For each \(n\), take the central extension
\[
 1\to \mathbf Z/p^n\to U_3(\mathbf Z/p^n)
      \to(\mathbf Z/p^n)^2\to1 .
\]
The lifting obstruction of the \((a_n,b_n)\)-torsor is in \(H^2_{\rm et}(X,\mathbf Z/p^n)\): locally lift the transition functions, then the defect on triple overlaps is the central two-cocycle ([the central-extension lifting gerbe](https://www.math.umd.edu/~atma/Heisenberg.pdf), §2). This obstruction vanishes on an affine in characteristic \(p\), by Artin–Schreier for \(n=1\) and the coefficient sequences inductively. Hence each level has a lift. Via a geometric fiber these finite constant torsors are representations of \(P\) up to conjugacy; their projected pairs are exactly prescribed because the quotient is abelian.

Assume a representative has already been chosen at level \(n\), and choose any lift at level \(n+1\). Their difference upon reducing to \(n\) is a central character: in coordinates both have the identity \(z(gg')=z(g)+z(g')+a(g)b(g')\). The difference therefore lies in \(S_n\). Lift the difference to \(S_{n+1}\), which is possible by the same vanishing, and subtract it from the level \(n+1\) central coordinate. The resulting homomorphisms are literally compatible, not just conjugate under reduction. Their inverse limit is continuous. The same difference identity at infinite level gives the torsor under \(T\). Conjugation by \((u,v,w)\) changes \(z\) by \(u b-v a\), giving the claimed quotient, irrespective of the chosen initial lift.

## Why surjectivity is automatic, and how many towers can be independent

If \(a,b\) are independent mod \(p\), the map \((a,b)\) is onto \(\mathbf Z_p^2\): a closed subgroup surjective mod \(p\) is onto by the finite-stage Nakayama argument. Commutators in the Heisenberg group are central with coordinate \(a(g)b(g')-a(g')b(g)\). Take preimages of \((1,0),(0,1)\); their commutator is the central generator. The image is closed, so it contains the full center and surjects onto the quotient, hence is the whole group. Similarly the commutator subgroup of the target is the full center, proving the abelianization claim used in the arithmetic exclusion. Independence mod \(p\) also lets \(a,b\) serve as the first two basis lifts in \(T\), proving the exact fiber ranks and counts.

If \(\ker\kappa_1\) is finite-dimensional, the independent countable family of scalar reductions constructed in the [stable comparison theorem](fermat_actual_habiro_stable_witt_module_20261210.md) can be grouped in pairs. Lift each pair as above. The resulting map onto the countable product \(\prod_{j\ge1}U_3(\mathbf Z_p)\) is surjective: for any finite subproduct the abelian coordinates are jointly onto, and preimages of individual coordinate basis pairs yield commutators generating each separate center. Compactness gives the infinite-product statement. This conditional conclusion does not assert connectedness or finite-dimensionality of the lost character space for the actual chart.
