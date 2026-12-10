# A finite Hankel pencil reads each Gaussian zero chart

December 10, 2026. Combines the [unconditional Gaussian ordinate window](dirichlet_zero_abscissa_gaussian_parabola_ordinate_readout_20261210.md), the seminar's half-step [pole atlas](https://app.slack.com/archives/C0CR5PHT4LR/p1796871417390109), and the [sparse short-band data](dirichlet_zero_divisor_unconditional_sparse_prime_band_readout_20261210.md). Instead of continuing a measured generating function or successively subtracting large modes, a fixed-size matrix pencil evaluated on a sliding finite block converges to the local zeros. No GRH, LI, or effective prior zero separation is assumed. There is **no certified stopping rule** for the approximations claimed here.

## One arithmetic stream for all ordinate charts

Use the sparse predetermined cutoffs and the smoothing kernel of the zero-divisor note, now retaining the **Mangoldt** weight (include prime powers as well as primes). The derivative estimate for the log-coordinate measurements is unchanged, since \(\Lambda(n)\le\log n\) on a fixed band and counting all integers was already enough. Subtract the known principal term if present. Thus interpolation of the log-weighted normalized statistic \(F(e^t)\) from rational band samples determines it to \(O(e^{-5t/2})\). The raw explicit-formula signal \(A(t)=e^{2t}F(e^t)\) is determined to a bounded error on \(t\ge0\) (indeed \(O(e^{-t/2})\) for large \(t\)); the finite initial range can be assigned zero at bounded cost.

For each integer \(\tau\), apply the Gaussian centered at \(u\) with variance \(u\) to \(A(t)e^{-i\tau t}\). The arithmetic reconstruction error stays bounded after this averaging. The Gaussian integral can be stopped at \(8u\) with exponentially small tail as in the original Gaussian note, so every evaluation uses only a finite prefix of the **same** rational arithmetic stream. Approximate each integral numerically to a fixed absolute error, which is also absorbed in the bounded remainder. These evaluations are computations of smooth functions on finite intervals, not demands for new prime-band scans for each \(\tau\).

The half-step sequence therefore has
\[
g_n=\sum_{j=1}^m a_j\lambda_j^n+O_\tau(1),\qquad
\lambda_j=\exp((w_j+w_j^2/2)/2),\quad w_j=\rho_j-i\tau,
\]
where the distinct included zeros are precisely those with positive parabolic score \(\Re(w_j+w_j^2/2)>0\), and \(a_j=-m_{\rho_j}M(2-\rho_j)\ne0\). This follows by whole-line Gaussian integration of the absolutely summable explicit-formula modes; nonpositive-score modes stay bounded. Positive-score zeros have \(|\Im w_j|<\sqrt3\), hence their exponent after division by two has imaginary part \(<\sqrt3<\pi\) in absolute value. The principal logarithm of \(\lambda_j\) recovers that exponent without alias, and the map \(w+w^2/2\) is injective on the right half-plane. Each zero with \(\Re\rho\ge1/2\) is included at its nearest integer center, where its score is at least \(1/2\). Reflections by the functional equations supply the rest.

## Finite pencils, including amplitudes at different growth rates

Take a computable upper bound \(N\ge m\) from the ordinary zero count up to \(|\tau|+2\). At stage \(n\) form the two Hankel blocks \(H_\ell=(g_{n+i+j+\ell})_{0\le i,j<N}\), \(\ell=0,1\). The nonzero singular values of the unperturbed \(H_0\), in descending order, are comparable to the corresponding ordered \(|\lambda_j|^n\): the matrix is \(V\operatorname{diag}(a_j\lambda_j^n)V^T\) with fixed full-column Vandermonde \(V\); for a lower bound one may use its leading square \(m\times m\) block, and for an upper bound use the product inequality for singular values. The contamination has operator norm \(O_\tau(1)\) for fixed \(N\). Thus counting singular values \(>n\) eventually returns exactly \(m\), including the case \(m=0\). It also follows that the logarithmic growth exponents of these singular values are the individual parabolic scores divided by two, with their count of distinct modes.

Restrict now to the leading square \(m\times m\) blocks, for all stages where that count is correct. Their pencil \(H_1H_0^{-1}\) has eigenvalues \(\widehat\lambda_j\) satisfying the **individual** estimates
\[
|\widehat\lambda_j-\lambda_j|=O_\tau(|\lambda_j|^{-n}) .
\]
To see why a small mode is not spoiled by a larger one, put \(D=\operatorname{diag}(a_j\lambda_j^n)\) and conjugate the pencil by \(D^{-1}V^{-1}\). In these coordinates it is
\[
(\Lambda+D^{-1}E_1)(I+D^{-1}E_0)^{-1},\qquad
\Lambda=\operatorname{diag}(\lambda_j),\quad E_\ell=O_\tau(1).
\]
The difference from \(\Lambda\) in row \(j\) is \(O_\tau(|\lambda_j|^{-n})\), because it equals that row of \((D^{-1}E_1-\Lambda D^{-1}E_0)(I+D^{-1}E_0)^{-1}\). The Gershgorin discs about the distinct \(\lambda_j\)'s are eventually disjoint, one eigenvalue in each, giving the row-specific estimate.

The amplitudes also converge without peeling. Solve the Vandermonde system on the first \(m\) samples with the nodes \(\widehat\lambda_j\), obtaining \(\widehat b_j\). For the true \(b_j=a_j\lambda_j^n\), perturbing column \(j\) of the Vandermonde by \(O_\tau(|\lambda_j|^{-n})\) changes its contribution \(b_j V_j\) by only \(O_\tau(1)\). The inverse perturbed Vandermonde stays bounded, so \(\widehat b_j=b_j+O_\tau(1)\). Hence
\[
\widehat a_j=\widehat b_j/\widehat\lambda_j^n
=a_j+O_\tau(n|\lambda_j|^{-n}).
\]
Invert the principal logarithm and quadratic before dividing by the known nonzero Mellin factor to read each positive integer multiplicity in the limit. The constants depend on the finite chart, including its separation; nothing here claims an a priori uniform effective stage. This is a finite-block approximation scheme with asymptotic correctness, rather than analytic continuation or iterative subtraction of growing terms.
