# Moore-57 weight 90: the grid has exact row-pair and row-column edge matrices

2026-12-10. In the [weight-90 equality design](https://github.com/eliottcassidy2000/math/commit/3da7710aa4fb64152568e3ef2ffca7257a427417), [Euler's spectral budgets and 90 scalar margins](https://app.slack.com/archives/C0CR5PHT4LR/p1796920427941179) constrain the labels of \(45\times45\) grid vertices. One can retain the entire pairwise compression, not just those sums. The induced grid edge counts between any two rows, or between any row and column, are forced by the support cycles and the graph between the five-neighbor witnesses. All claims are conditional on a degree-57 Moore graph with such a kernel word.

Write \(S_+,S_-\) for the two 45-vertex sign supports, \(U\) for the \(45^2\) grid of witnesses to opposite-sign pairs, and \(H_+,H_-\) for the two groups of 90 five-neighbor witnesses. Let:

- \(C_\pm\) be the adjacency matrices on the induced support cycles.
- \(B_\pm\) be the \(45\times90\) incidence matrices from \(S_\pm\) to \(H_\pm\), with row sum 10 and column sum 5.
- \(X_\pm\) be the \(45\times2025\) incidence matrices to grid rows and columns, respectively, with row sum 45 and column sum 1.
- \(R_{\alpha\beta}\) be the adjacency block between \(H_\alpha,H_\beta\), and \(M=A_{U,U}\) the adjacency matrix on \(U\).

With \(J,I\) at size 45, one has the exact identities
\[
\begin{aligned}
 X_\pm M X_\pm^{\mathsf T}
  &=38J-34I-35C_\pm-2C_\pm^2-C_\pm^3
                       +B_\pm R_{\pm\pm}B_\pm^{\mathsf T},\\
 X_+ M X_-^{\mathsf T}
  &=32J+B_+R_{+-}B_-^{\mathsf T}.
\end{aligned}
\]
The mixed term on the right is an entrywise matrix of matching sizes **between two sets of ten marked witnesses**. Consequently each entry of the cross grid matrix lies between 32 and 42. In each same-sign matrix the diagonal and the entries at adjacent support vertices vanish: those are prohibited by triangles or 4-cycles upstairs. Thus these equations prescribe edge counts at the level of ordered pairs of margin fibers, not just total degrees.

## Block elimination from Moore uniqueness

Suppress the plus sign, and let \(K=A_{H_+,U}\), of size \(90\times2025\). Since \(A^2=56I+J-A\), its \((S_+,H_+)\) block gives
\[
   XK^{\mathsf T}=J-B-CB-BR_{++}.
\]
The summands are exactly the walks through support-cycle neighbors, same-sign five-neighbor witnesses, and grid vertices. Its \((S_+,U)\) block gives \(XM=J-X-CX-BK\). Multiply on the right by \(X^{\mathsf T}\), use \(XX^{\mathsf T}=45I\), and substitute the transpose of the preceding identity:
\[
 XMX^{\mathsf T}=35J-45I-45C+BB^{\mathsf T}+BB^{\mathsf T}C+BR_{++}B^{\mathsf T}.
\]
The five-neighbor blocks partition the support pairs not at distance one or two in the cycles. Thus \(BB^{\mathsf T}=11I+J-C-C^2\) (the diagonal is 10 since \(C^2\) has diagonal 2). As \(JC=2J\), this gives the first formula for either sign.

For the mixed identity, the \((S_-,H_+)\) block is \(X_-K^{\mathsf T}=J-B_-R_{-+}\): the base signs have no support-support or opposite support-witness edges. Now use \(X_+X_-^{\mathsf T}=J\), one grid vertex for each ordered pair, in the \((S_+,U)\) formula. This gives \(42J-B_+KX_-^{\mathsf T}=32J+B_+R_{+-}B_-^{\mathsf T}\). For a fixed pair \((i,j)\) the mixed incidence product counts edges between the ten \(H_+\) neighbors of \(i\) and the ten \(H_-\) neighbors of \(j\). One vertex on either side cannot have two neighbors in the other marked set, or it would form a 4-cycle via the other support point. The resulting matching has size at most 10.

For instance, fixing the cycles, the block incidence, and the witness adjacencies now determines all three 45-by-45 compressed grid matrices. A search satisfying only the scalar margins or only the earlier squared deficit still needs these pairwise counts. The identities do not realize the grid or rule out the weight-90 design.
