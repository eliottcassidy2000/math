# A Pythagorean collision hides the exact number of spare columns

2026-12-10. Follows [simultaneous prime-chart authentication](one_spare_gram_vertex_crt_frame_certificate_20261210.md) and Gauss's global quotient reconstruction. A successful frame is authenticated by its Gram board. A failed frame's *repair cost* need not be, even with its exact board and positive ambient form.

## Same positive Gram board, different repair cost

In \(L=\mathbf Z^2\) with the ordinary dot product, use 
\[
 X_1=\begin{pmatrix}5&0\\0&5\end{pmatrix},
 \qquad
 X_2=\begin{pmatrix}3&-4\\4&3\end{pmatrix}.
\]
Their entire integral boards both equal \(25 I_2\), by \(3^2+4^2=5^2\) and cancellation of the cross terms. The two generated sublattices both have index 25. Yet their cokernels are \((\mathbf Z/5)^2\) and \(\mathbf Z/25\), respectively. No single extra column repairs \(X_1\), while one repairs \(X_2\) (for instance add \((1,0)^T\), obtaining minors of gcd one). The difference is not lost by truncation: exact signed pairwise comparisons agree.

There is a precise local version for an odd prime \(p\) and a unimodular symmetric form \(A\) on \(L\) over \(\mathbf Z_p\). The exact Gram law of a specified frame (its deterministic board) determines the local repair number for **all** frames iff the reduction of \(A\) is anisotropic. If anisotropic, the restriction to any subspace \(W\) mod \(p\) has zero radical, since a radical vector would be isotropic. Thus the rank of the board mod \(p\) equals the rank of the input frame mod \(p\), and the repair number is \(n-\operatorname{rank}(G\bmod p)\). If isotropic, the form contains an integral hyperbolic plane: lift a nonzero isotropic vector by a simple-root lift in a coordinate of nonzero pairing, take a unit-paired partner, and subtract half its square times the isotropic vector to make it isotropic as well. In that plane \(\mathrm{diag}(1,p^2)\) and \(\mathrm{diag}(p,p)\) give the same exact Gram board \(p^2\begin{pmatrix}0&1\\1&0\end{pmatrix}\), but need one versus two spare columns. Complete with the identity on the orthogonal complement.

## A dual comparison is the missing reading

For any full-rank frame \(X:\mathbf Z^k\to L\) with a nonsingular integral pairing \(B\), use the **true dual** \(L^\#=\{y\in L\otimes\mathbf Q:B(L,y)\subset\mathbf Z\}\), not the original sample space \(L\) if it is not self-dual. Locally sample \(u\) Haar in \(\mathbf Z_p^k\) and \(y\) Haar in \(L^\#\otimes\mathbf Z_p\). The marked comparison is \(B(Xu,y)\). Orthogonality against the dual gives
\[
 \widehat\mu(m,u_0)
  = \mathbb P\{Xu\in p^m(L\otimes\mathbf Z_p)\}
  =p^{-\sum_i(m-v_i)_+}\qquad(p\nmid u_0),
\]
where \(v_i\) are the Smith exponents of the **inclusion/frame** \(X\), not those of the quadratic form or of the Gram board. One such mixed reading per conductor reconstructs every \(v_i\) by second differences. At conductor one alone it gives \(\operatorname{rank}_{\mathbf F_p} X\), hence the local repair number \(d_p=n-\operatorname{rank}(X\bmod p)\). Using the primal space instead of the dual generally reads the Smith data of the comparison composed with \(A\), not the inclusion data needed here.

The minimum number of supplementary integral columns is exactly \(\max_p d_p\): necessity follows by mapping into the finite cokernel \(C=L/\operatorname{im}X\) and reducing modulo each \(p\); sufficiency follows by choosing spanning residue classes in each \(C/pC\), lifting to \(C\) by CRT and then to \(L\). Only primes dividing the index matter. In fact with \(r\ge\max_p d_p\) random independent supplementary columns uniform mod the product of these primes, the exact probability of repair is
\[
\prod_{p\mid |C|}\ \prod_{j=r-d_p+1}^{r}(1-p^{-j}),
\]
by row-rank counting in each \(d_p\)-dimensional quotient. If \(r<\max_p d_p\) it is zero. This supplies both the adaptive stopping rule and the exact random-repair cost, even for the Pythagorean example where the full primal board is identical.
