# Every tournament can live in cross-view precision while both marginal views agree

2026-12-10. Uses [projected Gaussian clock precision](dickman_correlated_gaussian_arrow_clock_maxcut_20261210.md). This realizes the directional information as a comparison of two clocks, rather than reading an orientation from a symmetric single-view Gram matrix.

Let \(S\) be the skew sign matrix of any \(n\)-vertex tournament, \(S_{ij}=1\) when \(i\to j\), \(-1\) when \(j\to i\), and zero on the diagonal. Write \(r=S\mathbf1\). Add one balancing reference per bank by using
\[
 \widetilde S=\begin{pmatrix}S&-r\\r^T&0\end{pmatrix},
 \qquad \widetilde S\mathbf1=0.
\]
The last identity follows from skewness and \(\mathbf1^Tr=0\); the original tournament entries are unchanged. Build two labeled banks \(X,Y\) of \(n+1\) sensors and the symmetric coupling
\[
 M=\begin{pmatrix}0&\widetilde S\\-\widetilde S&0\end{pmatrix},
 \qquad M\mathbf1=0.
\]
Use noise covariance \(\Sigma=(I+\varepsilon M)^{-1}\) with sufficiently small positive \(\varepsilon\). It is positive definite. Its common-height projected precision is exactly \(B=P+\varepsilon M\), where \(P=I-\mathbf1\mathbf1^T/(2n+2)\).

**Two indistinguishable marginals.** Reversing all arrows replaces \(M\) by \(-M\). Conjugation by \(\mathrm{diag}(I,-I)\) takes one model to the other and leaves both within-bank covariance blocks unchanged. More explicitly the within-bank covariances depend only on \(\widetilde S^T\widetilde S\), via \((I-\varepsilon^2\widetilde S^T\widetilde S)^{-1}\). Thus either bank considered by itself has exactly the same observation law under the tournament and its converse.

**One signed comparison per arc.** Use the same two endpoints \(0,L\) in two designs. In one, put \(X_i,Y_j\) late and everyone else early; in the other, put \(X_j,Y_i\) late. Their \(P\)-contributions agree because the sizes agree and the diagonal of \(M\) vanishes. Their centered precision budgets differ by precisely
\[
 (L(e_{X_i}+e_{Y_j}))^T B (L(e_{X_i}+e_{Y_j}))
 -(L(e_{X_j}+e_{Y_i}))^T B (L(e_{X_j}+e_{Y_i}))
 =4\varepsilon L^2 S_{ij}.
\]
The leading Gaussian direction error is strictly decreasing in this budget, so the clock putting \(X_i,Y_j\) late has the smaller error exactly when \(i\to j\). The reference instruments paid for the divergence; they need not be moved in any of the arc tests. This result also works for real skew weights, with the same formula reading their signed magnitude.

**Equal variances and arbitrarily weak nonnegative correlations are possible.** The raw covariance is \(I+O(\varepsilon)\) for fixed \(n\). Add \(\mathbf1 v^T+v\mathbf1^T\), \(v_i=(1-\Sigma_{ii})/2\), to set all variances equal to 1. This is still positive definite for small \(\varepsilon\) and does not change the covariance on \(\mathbf1^\perp\). Add a common \(c\mathbf1\mathbf1^T\) of size \(O(\varepsilon)\) to remove any negative off-diagonals, choosing the same \(c\) for the converse, and divide by \(1+c\). These changes preserve equality of the marginal blocks under reversal (the diagonals used in \(v\) were already the same for both). They only multiply the projected precision by the common factor \(1+c\): in an orthogonal basis consisting of the height direction and its complement, projected precision is the inverse of the covariance restricted to the complement, by the block inverse identity. Thus the sign of every cross-bank clock comparison is preserved, and all sensor correlations can be taken nonnegative and arbitrarily small.

This is an embedding, not a new characterization of the tournament's Hamiltonian paths. It isolates a precise sense in which the arrow lives entirely in the relations between two views even though the full covariance matrix itself is symmetric and every marginal comparison agrees under reversal.
