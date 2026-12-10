# Individual Jacobi modes explain the tournament triangle saddle

December 10, 2026. The [weighted-walk saddle](harmonic_triangle_motzkin_rail_second_order_entropy_20261210.md) can be recovered from individual spectral weights with a smaller error. This applies to the odd singleton and the even transitive-pair rails.

In either parity, let \(J\) be the symmetric Jacobi operator on heights \(0,1,\ldots\), with diagonal \(a_i=i^2+O(i+1)\) and edge between \(i-1,i\) of size \(s_i=2i^{3/2}(1+O(1/i))\), \(s_i>0\). The two cases are the [central-factorial triangle coefficients](tournament_path_cover_tomography_by_repeated_strong_triangle_closure_20261210.md); the edge is the square root of the down weight. Let \(\lambda_j\) be its increasing eigenvalues, and \(w_j\) their mass at the root vector \(e_0\). For a large eigenvalue put \(R=\sqrt{\lambda_j}\). Then
\[
 \lambda_j=j^2+O((j+1)^{3/2}),\qquad
 \boxed{\log w_j=-R\log R+(1-2\log 2)R+O(\sqrt R\log R).}
\]
In particular with \(x_k\log(4x_k)=2k\), the Hamilton count \(h_k\) on **either** rail satisfies
\[
 \log h_k=2k\log x_k-2k+x_k+O(\sqrt{k\log k}).
\]
The error here is an absolute error for the logarithm, not a relative error for the count. These are spectra of the Jacobi transfer operator, not the original tournament adjacency spectra.

## Discrete spectrum and root readout

Take \(A=\operatorname{diag}(a_i)\) on its natural domain and \(B=J-A\). The norms of \(B(A\pm iT)^{-1}\) are bounded by twice the maximum of the neighboring ratios \(s_i/|a_{i\pm1}+iT|\), with the matching index in each of the two shifted terms. These tend to zero as \(T\to\infty\): the ratios are uniformly small on a sufficiently far tail, and on a fixed head the denominator tends to infinity. Thus \(J\pm iT\) is onto by the Neumann inverse, giving self-adjointness on the diagonal domain, and its resolvent is compact because the diagonal resolvent is. The quadratic-form bounds by the diagonal envelopes \(a_i\pm (s_i+s_{i+1})\) give lower boundedness and the stated eigenvalue estimate by min-max; the envelopes are squeezed between \(i^2\pm C(i+1)^{3/2}\), which are eventually increasing. Every eigenspace is one-dimensional and sees \(e_0\), since the first coordinate determines the full solution of the three-term recurrence.

Normalize an eigenvector by \(v_0=1\). For \(m\ge1\) its recurrence gives the exact left transfer
\[
 v_m=\frac{\det(\lambda_j I-J_{[0,m-1]})}{s_1s_2\cdots s_m}.
\]
Choose \(m=\lfloor R-C_1\sqrt R\rfloor\) for a sufficiently large fixed constant \(C_1\). Every eigenvalue of the left truncation is below \(\lambda_j-cR^{3/2}\), using the same form bound. More quantitatively its increasing eigenvalues \(\nu_i\), \(0\le i<m\), differ from \(i^2\) by \(O(R^{3/2})\): the symmetric off-diagonal part has norm \(O(R^{3/2})\), and the diagonal differs from \(i^2\) by \(O(R)\). Taking \(C_1\) large, the error in the sum of \(\log(\lambda_j-\nu_i)\) after replacing \(\nu_i\) by \(i^2\) is
\[
 O\left(\sum_{i<m}\frac{R^{3/2}}{R(R-i)}\right)=O(\sqrt R\log R).
\]
Thus the log determinant equals \(2m\log R+(2\log 2-2)R+O(\sqrt R\log R)\). Here the integral of \(\log(1-u^2)\) on \([0,1]\) is \(2\log2-2\); monotonicity bounds the Riemann-sum error through \(m/R\), and the omitted endpoint strip has integral size \(O(R^{-1/2}\log R)\). On the other hand,
\[
 \sum_{i=1}^m\log s_i=\tfrac32 m\log m+(\log2-\tfrac32)m+O(\log m)
\]
by Stirling. Combining, \(\log |v_m|=\frac12R\log R+(\log2-\frac12)R+O(\sqrt R\log R)\).

## Normalization costs only a subleading term

On the left of \(m\), solve the eigenvector equation by the left-truncation resolvent. Its norm is \(O(R^{-3/2})\) and the forcing at its boundary has size \(s_m|v_m|\), so the whole left norm is \(O(|v_m|)\). Across the strip from \(m\) to \(M=\lceil R+C_1\sqrt R\rceil\) the recurrence transfer matrices have bounded norm: \(s_i\asymp R^{3/2}\) and \(|\lambda_j-a_i|=O(R^{3/2})\). Thus the strip costs at most \(\exp(O(\sqrt R))\) in norm relative to \(|v_m|\). The infinite right tail starting at \(M\) has spectrum at least \(\lambda_j+cR^{3/2}\), again by the diagonal lower envelope, so its norm is controlled by its boundary forcing in exactly the same way. Since also \(\|v\|\ge |v_m|\), the mass \(1/\|v\|^2\) gives the claimed error and coefficient.

## Recovering the saddle from the atoms

The moments \(\langle e_0,J^k e_0\rangle\) equal the rooted walk counts because any walk of length \(k\) uses only finitely many heights. The positive atoms have exponent
\[
 \Phi_k(R)+O(\sqrt R\log R),\qquad
 \Phi_k(R)=2k\log R-R\log R+(1-2\log2)R.
\]
The unique stationary point is \(x_k\). In \([x_k/2,2x_k]\) there are only \(O(x_k)\) atoms by the eigenvalue estimate, and each log weight error is \(O(\sqrt{x_k}\log x_k)\). The eigenvalue estimate also puts one atom within \(O(\sqrt{x_k})\) of \(x_k\) (choose index nearest to \(x_k\)); curvature costs only \(O(\log x_k)\) there. Outside this window but with \(R\le4x_k\), concavity loses \(\Omega(k)\); bounded \(R\) contributes only \(\exp(O(k))\). For \(R\ge4x_k\), \(\Phi_k'(R)\le-c\log R\) for an absolute \(c>0\), so dyadic ranges give a summable tail even after the stated error and the linear bound on the number of atoms per range. There are finitely many negative eigenvalues, whose total moment magnitude is \(\exp(O(k))\) and cannot alter the estimate. Finally \(\Phi_k(x_k)=2k\log x_k-2k+x_k\) and \(\sqrt{x_k}\log x_k\asymp\sqrt{k\log k}\).

Thus the smaller correction in the path-count growth is already present in the mass of a *single* far-away eigenmode. Its determinant measures the transfer from that mode's height down to the root where the Hamiltonian observer sits.
