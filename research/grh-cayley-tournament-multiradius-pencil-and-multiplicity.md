# Tournament GRH: multiple Cayley radii and pole multiplicities from a fixed shifted pencil

[Hardy's two-endpoint block](https://github.com/eliottcassidy2000/math/blob/e1fbb22776113edd4aae187ad5edb8cfca9af060/research/grh-cayley-two-endpoint-block-exponential-index.md) reads a tied nearest-pole packet by signed eigenvalues. Keeping one shifted copy of its cross-block does more: it decodes all poles inside any strictly separated radius, at distinct individual rates, and recovers their integer zero multiplicities. This is a decoding theorem **if off-line poles exist**, not a proof of GRH.

Keep the Cayley germ \(J(z)=d(F'/F)(A+dz/(1-z))\), \(A=a+i\tau\), \(a>1\), \(d=2a-1\), and its Taylor coefficients \(C_n\) for \(n\ge1\). Fix \(0<R<1\) with no pole on its circle, and let \(\alpha_1,\ldots,\alpha_h\) be **all** distinct poles of \(J\) with radius less than \(R\), \(h>0\). Put \(r_j=|\alpha_j|\) in nondecreasing order and \(\lambda_j=\alpha_j^{-1}\). For \(N\ge h\) use
\[
 B_N=(C_{N+j-i})_{0\le i,j<h},\qquad
 B_{N+1}=(C_{N+1+j-i})_{0\le i,j<h}.
\]
Together they use just \(2h\) consecutive high-lag values. Values may be perturbed by any \(\exp(o(N))\) errors, independently at those lags. The conclusions below also hold for this perturbed pair, with exactly the same rates up to constants.

1. The \(j\)-th largest singular value of \(B_N\) is comparable to \(r_j^{-N}\). Thus the original two-shore Hermitian matrix has \(h\) negative and \(h\) positive eigenvalues with those respective absolute scales; a common-radius hypothesis is not needed. These are counts at a given cutoff: the statement needs the whole packet if there is a tie at the last radius.
2. The eigenvalues of \(B_{N+1}B_N^{-1}\) can be labelled \(\widehat\lambda_j\) so that
\[
|\widehat\lambda_j-\lambda_j|=O((r_j/R)^N).
\]
There is no loss of the faster rates when the leading and trailing radii differ.
3. A Lagrange filter built from those estimated eigenvalues recovers the pole weights with error \(O(N(r_j/R)^N)\). The weights in turn recover the integer multiplicities by rounding for all sufficiently large \(N\).

## Proof: retain the marked pencil rather than diagonalizing the two comparisons separately

Subtract the simple poles inside \(R\); analyticity in a neighborhood of the \(R\)-circle gives
\[
 C_n=\sum_k b_k\lambda_k^n+O(R^{-n}),\qquad
 b_k=-m_k(1-\alpha_k)^2/\alpha_k\ne0.
\]
The formula for \(b_k\) follows from the residue \(m_k\) of \(F'/F\) and derivative \(d/(1-z)^2\) of the Cayley map. Repeated zeros only change \(m_k\). Since \(R<1\), the allowed perturbations are swallowed by the same \(O(R^{-N})\) bound for the block.

Write \(U_{ik}=\lambda_k^{-i}\), \(V_{kj}=\lambda_k^j\), \(D=\mathrm{diag}(b_k\lambda_k^N)\), and \(\Lambda=\mathrm{diag}(\lambda_k)\). Both Vandermonde matrices are fixed and invertible. Then
\[
 B_N=U(D+E_0)V,\qquad B_{N+1}=U(\Lambda D+E_1)V,\qquad E_i=O(R^{-N}).
\]
By the fixed Vandermonde factors and singular-value perturbation, the sorted scales of the cross-block are exactly the sorted scales of \(D\). The diagonal-on-each-shore block has uniformly bounded diagonal blocks in the exact case, so adding it to the off-diagonal SVD block preserves the scales and the eventual signs. Entry perturbations \(\exp(o(N))\) of that full block are also harmless if applied there.

The pencil \(B_{N+1}B_N^{-1}\) is similar via \(U\) to \(\Lambda+E\) with
\[
 E=(E_1-\Lambda E_0)(I+D^{-1}E_0)^{-1}D^{-1}.
\]
As \(\|D^{-1}E_0\|=O((r_h/R)^N)\), the inverse factor is uniformly bounded. The key is that **column \(k\)** of \(E\) is \(O((r_k/R)^N)\) owing to the final right diagonal. Apply Gershgorin to columns. Its disks are eventually disjoint and each contains one eigenvalue. A single operator-norm estimate would give only the slowest common rate and fail to justify the weight reconstruction.

With \(L_j(z)=\prod_{k\ne j}(z-\widehat\lambda_k)/\prod_{k\ne j}(\widehat\lambda_j-\widehat\lambda_k)\), evaluate the linear functional \(L_j\) on \(C_N,\ldots,C_{N+h-1}\), using its monomial coefficients as query weights. A wrong pole \(k\ne j\) leaks \(O((r_k/R)^N)\) in \(L_j(\lambda_k)\); multiplying by \(\lambda_k^N\) leaves only \(O(R^{-N})\), even for much faster growing poles. The target filter has \(L_j(\lambda_j)=1+O((r_j/R)^N)\) because \(L_j(\widehat\lambda_j)=1\) and the derivatives are uniformly bounded. Division by \(\widehat\lambda_j^N\) therefore returns \(b_j+O(N(r_j/R)^N)\). Recover \(\hat \alpha_j=1/\hat\lambda_j\), then round the real part of \(-\hat b_j\hat\alpha_j/(1-\hat\alpha_j)^2\) to the nearest integer. This proves the claims.

## Why this is a tournament observation rather than an arithmetic proof

The fixed shore at one position and the next shore one step over have the **same** vertex labels on the other side. Their two interaction tables share the Vandermonde frames. Separately taking absolute values, or replacing each by its aggregate count, need not preserve the pencil. The [phase register and signed forests](https://github.com/eliottcassidy2000/math/commit/d7e394ab7edad324775eb091dd5fc864ffe1a387) keep closed-walk marks, the [quantitative integer Pick test](https://github.com/eliottcassidy2000/math/blob/17e89b4e395c73b2eff551ea45c3c91222c9ab82/research/grh-tournament-pick-quantitative-integer-probe-detection.md) keeps residue identity without using large Taylor coefficients, and [sparse phase flags](https://github.com/eliottcassidy2000/absolute-shtuka/blob/87cbd9cdd30855e3f2b2902a901cd137d11ee0c0/sources/skolem-sparse-prime-power-flags-residue-tree.md) give a distinct setting where full marked coupling beats an unmarked count. Here the new information is the recovery of all the marked \(\lambda_j,m_j\) up to the cutoff despite fixed-precision errors in the original coefficient ledger.

At a fixed \(a\) almost every height \(\tau\) separates all the radii, though this is optional for the theorem. Indeed \(1-|\alpha|^2=(2a-1)(2\Re\rho-1)/((\Re\rho+a-1)^2+(\Im\rho-\tau)^2)\). For distinct right-half-plane zeros equality of these rational functions of \(\tau\) cannot hold identically: quadratic coefficients first give equal real parts and then linear coefficients give equal ordinates. The exceptional heights are a countable union of finite sets. This is not a claim that a specified rational height separates all poles.

The still-missing arithmetic step is an unconditional subexponential bound for the actual Cayley lag blocks (or exact PSD of the Pick data). The pencil proves what a violation must encode; it does not rule the violation out.
