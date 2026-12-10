# The pinned Smith Brownian bulk is independent of the programmed repair process

December 10, 2026. Combines Euler's pinned-word Brownian limit for partial rank-one Smith lengths with the [full-residue conditional Poisson theorem](affine_smith_full_residue_inhomogeneous_poisson_20261210.md). The result is joint, even when the deterministic intensity programs an atom or a singular measure. An address changes where its rare repairs land without correlating those repairs with its normalized central noise.

## Statement

Fix \(p\), and fix the positive integer endpoint rank offset \(k\). Let \(d,t\to\infty\) with \(\log t=O(d^C)\) for some constant \(C\). Condition on any sequence of nonzero full residues, written in the deficiency convention. Write \(D_j\) for its full normalized deficiency at rotation \(j\), \(\zeta_j\in(0,1)\) for the pinned fractional part, and \(A_j=D_j-\zeta_j\) for the integral carry. Assume the deterministic intensities
\[
 \mu_d=\sum_{j=0}^{t-1}V_{d-1}(k-1+\zeta_j)\,\delta_{j/t}
 \ \Longrightarrow\ \mu,\qquad 0<\mu(\mathbb T)<\infty .
\]
The pair consisting of the centered bulk carry path
\[
 W_d(x)=\frac{1}{\sqrt{dt}}\sum_{0\le j<\lfloor tx\rfloor}
       (A_j-\mathbb E[A_j\mid R]),\quad 0\le x\le1,
\]
and the repair point measure \(\sum_j\mathbf1_{\{D_j<k\}}\delta_{j/t}\) converges jointly to independent objects: Brownian motion of variance rate \((p+1)/(12(p-1))\), and the Poisson random measure of intensity \(\mu\). Reversing the sign of the centered carry gives the same limit, so the conclusion applies to the complementary rank-one Smith convention. No independence between the raw bulk and endpoint data at finite scale is claimed.

## Proof

The full residue deletes one coordinate exactly: the remaining \(n=d-1\) normalized rows are independent, with sum \(Y_j\), and \(A_j=\lceil Y_j-\zeta_j\rceil\). We may work with independent raw \(t\)-digit words, at total variation cost \(O(n p^{-t})\) for the first \(n\) words. This cost also changes the centered partial-sum paths by a deterministic \(o(1)\) in uniform norm, since the centering change per site is at most \(O(d n p^{-t})\).

Take \(L=\lceil 5\log_p(t+d)\rceil\). Replace \(Y_j\) by a sum \(Y'_j\) of the first \(L\) digits of each base-\(p\) fraction, and use the same ceiling to define \(A'_j\). In a coupling at any site, both sums differ from a sum of continuous uniforms by \(O(dp^{-L})\). Its density is at most 1. The carry changes only near one of \(O(d)\) possible integer-shift thresholds, so \(P(A_j\ne A'_j)=O(d^2p^{-L})\) at each site, and the change is at most 1 at large \(d\). Consequently no carry changes anywhere with probability \(1-o(1)\), and the change of centered paths is deterministically \(o(1)\) on that event. Repair comparisons may equally be taken as \(A'_j<k-\zeta_j\). The per-site truncated carry variance is \(O(d)\) because it differs by at most 2 from the sum of \(d-1\) independent truncated uniforms.

Let \(B\) be a power of \(d\) so large that \(L^2/B\to0\) and small enough relative to \(t\) that \(dB/\sqrt{dt}\to0\). Such a power exists because \(\log t=O(d^C)\) and \(\mu(\mathbb T)>0\) forces \(t\) to be at least factorial scale. Split the circle into length-\(B\) retained blocks separated by \(L\) discarded sites and one short remainder. Choose the offset so the expected repair count discarded is \(o(1)\), as in the full-residue law. Retained blocks and all observations within them are independent across blocks. The number of discarded sites is \(O(tL/B+B)\). For each fixed centered path readout time, the variance of the discarded contribution, after division by \(dt\), is \(O(L^2/B+LB/t)=o(1)\): covariances of truncated carries vanish outside digit overlap and are bounded in absolute value by \(O(d)\). It suffices to handle fixed readout times, since the two marginal process limits already give tightness.

Fix finitely many bulk times and a real linear combination of their readings. Its retained-block contribution \(X_b\) is bounded deterministically by \(\epsilon_d=O(d B/\sqrt{dt})=o(1)\), uniformly in the block. For a nonnegative continuous test \(f\) on the circle, write \(Z_b=\exp(-\sum_{j\in b}f(j/t)\mathbf1_{\{D'_j<k\}})\). Then
\[
 |\mathbb E[e^{iX_b}Z_b]-\mathbb E[e^{iX_b}]\mathbb E[Z_b]|
 \le 2\epsilon_d\,P(\text{a repair in block }b),
\]
by subtracting 1 from both factors before estimating the covariance. The sum of the probabilities is \(O(1)\). Telescoping the difference of the two products over independent blocks gives an \(o(1)\) joint characteristic–Laplace factorization. The marginal Poisson theorem and the pinned Brownian limit identify both factors, proving independence in the joint process. The same argument applies to any local hit mark and tight marked Poisson limit supported on this repair event, since its Laplace factor still equals 1 in blocks with no repair. In particular this proof does not rely on the limiting intensity having a density.
