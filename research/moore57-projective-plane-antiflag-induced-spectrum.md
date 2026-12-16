# The projective-plane equality would force the entire anti-flag spectrum

In the [114-site equality case](https://github.com/eliottcassidy2000/math/blob/aae7a121601ac93a4d891e2a510316dd30d681d2/research/moore57-minus-eight-integer-eigenvector-projective-plane-equality.md), the support S is a projective plane incidence graph, T consists of the 2,793 anti-flag vertices, and U is the independent exterior Steiner ground set of 343 vertices. The two marked incidence systems force the **whole spectrum** of the remaining 48-regular graph induced on T:
\[
48^{(1)},\quad 7^{(1274)},\quad (-8)^{(1064)},\quad
(-1+\sqrt7)^{(56)},\quad(-1-\sqrt7)^{(56)},\quad(-1)^{(342)} .
\]
In particular T contains exactly **24,131,520 pentagons** and **929,454,540 hexagons**. These are conditional requirements, not a construction.

Write the Moore adjacency in blocks as
\[
A=\begin{pmatrix}
P&C&0\\ C^{\mathsf T}&D&F\\0&F^{\mathsf T}&0
\end{pmatrix},
\]
where \(P\) is the plane incidence adjacency, \(D\) the adjacency on T, \(C\) the two marked plane endpoints per anti-flag, and \(F\) the exterior design incidence. The Moore relation \(A^2=56I-A+J\) gives
\[
CF=J,\quad F^{\mathsf T}F=56I+J,\quad
DF=J-F,\quad DC^{\mathsf T}=J-C^{\mathsf T}(I+P),\quad
D^2+D=56I+J-C^{\mathsf T}C-FF^{\mathsf T}.
\]
Each J here is the all-ones matrix of the appropriate dimensions; the identities use the two labelled contact sets, not just the three degrees.

* The constant space in T has eigenvalue 48. The image by F of the mean-zero U-space has dimension 342 and eigenvalue −1, by the first two identities for F.
* \(CC^{\mathsf T}=49I+P_{\rm anti}\), where \(P_{\rm anti}\) is the bipartite complement of plane incidence, because each anti-flag appears once. The plane's bipartite off-diagonal block \(B\) satisfies \(BB^{\mathsf T}=7I+J\); hence P has eigenvalues ±8 on the two group-constant lines and ±\(\sqrt7\), each 56, on their complement. The plane sign vector lies in the kernel of \(C^{\mathsf T}\). On the remaining 112 mean-zero dimensions, \(C^{\mathsf T}\) is injective (there \(49I+P_{\rm anti}\) is positive definite since \(P_{\rm anti}=-P\)). Thus \(D\) has the eigenvalues \(-1\pm\sqrt7\) on those images. The two centred images from S and U are orthogonal by \(CF=J\).
* On their common orthogonal complement after removing constants, dimension 2,338, the last identity reduces to \(D^2+D=56I\). Trace zero gives multiplicities 1274 and 1064 for its roots 7 and −8.

For the counts, \(\operatorname{tr}D^5=241315200\); odd closed walks of length five in a girth-five graph are simple pentagons with ten conventions for start and direction. At length six a nonsimple closed walk must reduce by backtrack deletion to the trivial walk (removing a spur preserves parity and leaves no available simple even cycle shorter than six). For degree r the five Dyck patterns of three upward and three downward steps give \(r^3+2r^2(r-1)+2r(r-1)^2\) such walks per vertex, independent of the graph. With \(r=48\) subtract 1,506,074,976 from \(\operatorname{tr}D^6=12,659,529,456\) and divide by 12. The trace powers of the two conjugate eigenvalues can be computed integrally with \(s_0=2,s_1=-2,s_{i+2}=-2s_{i+1}+6s_i\).

This gives full spectral and short-cycle tests for any proposed realization of the [doubly resolved exterior design](https://github.com/eliottcassidy2000/math/blob/f944f209f85abd9a3ca8328253272da942dc58ec/research/moore57-projective-plane-seam-resolvable-steiner-343.md) with its remaining anti-flag edges. It does not identify the exterior design with affine three-space or settle the equality and existence questions.
