# Two odd cyclotomic summands force an extra digit at truncated depth

Work in the [unramified polarized toric Kummer model](fermat_nonsplit_toric_unramified_recovery_horizon_20261210.md). The coefficient prime \(p\) is odd, \(G\) has order \(p\), and \(b=v_p(Q-1)\). The previous [one-cyclotomic-summand theorem](fermat_rank_three_cubic_toric_labels_no_extra_digit_20261210.md) gives recovery at \(R=a+r\) for every \(r\ge2\). [Euclid's full-label argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796942441808149) permits any number of cyclotomic summands at the full depth \(r=b+1\). Here the analogous claim for every *truncated* \(r\le b\) is false.

**Theorem.** For every \(2\le r\le b\) there are two models on \(T\oplus I^2\) with a common unimodular monodromy form (\(a=0\)) that match modulo \(p^r\) but have distinct arithmetic labels modulo \(p^r\), even after taking orbits under exact commuting isometries. They first distinguish at \(p^{r+1}\). This is a label obstruction, not just a failure to lift a designated comparison. At \(p=3\) the rank is five and all matrices can be taken explicitly over the integers.

## 1. Two cyclotomic summands admit unimodular symmetric monodromy

Represent \(I\) by \(\mathcal O=\mathbf Z_p[\zeta_p]\) with \(G_I\) acting by \(\zeta=\zeta_p\), and put
\[
 \gamma=(\zeta-\zeta^{-1})^{-(p-2)},\qquad
 \omega(x,y)=\operatorname{Tr}_{\mathbf Q_p(\zeta)/\mathbf Q_p}(\gamma x\overline y).
\]
The exponent \(p-2\) is odd, so \(\overline\gamma=-\gamma\). The element \(\zeta-\zeta^{-1}\) has uniformizer valuation one, so \(\gamma\) generates the codifferent, by the derivative of the cyclotomic polynomial. Thus \(\omega\) is a perfect integral alternating pairing, invariant under multiplication by \(\zeta\). Its inverse matrix \(S\) is unimodular alternating and satisfies \(G_I S G_I^T=S\). Consequently
\[
 N=1\oplus N_I,\qquad N_I=\begin{pmatrix}0&S\\-S&0\end{pmatrix},\qquad
 G=1\oplus G_I\oplus G_I
\]
give a symmetric unimodular invariant monodromy form. The alternating perfect form, unavailable as a symmetric perfect form on one cyclotomic summand, is what changes the truncated problem.

## 2. A finite comparison that changes the trivial label

Choose an integral row \(u\) on \(I^2\) which is nonzero and fixed modulo \(p\), supported on its first summand. Such a row exists because the cyclotomic representation modulo \(p\) is a single Jordan block on each summand. Choose a column \(y\) on that first summand with \(u y=1\bmod p\). Define
\[
 A=\begin{pmatrix}0&u\\-N_Iu^T&0\end{pmatrix},\qquad
 X=\begin{pmatrix}0&y^T\\y&0\end{pmatrix},\qquad
 P=I+p^{r-1}A,\qquad X'=PXP^T .
\]
The exact relation \(AN+NA^T=0\) is immediate. Also \(A\) commutes with \(G\bmod p\): the upper mixed part does by construction, and the lower one follows from \(G_I N_I=N_I G_I^{-T}\) on the two-copy cyclotomic lattice. Since \(2r-2\ge r\), \(P\) preserves \(N\bmod p^r\) and commutes with \(G\bmod p^r\). The symplectic matrix \(\operatorname{diag}(P,P^{-T})\) is therefore a comparison modulo \(p^r\) for the corresponding unramified inertia and Frobenius matrices.

But the trivial-block arithmetic parameter changes from zero to \(2p^{r-1}uy\bmod p^r\), which is nonzero. The trivial block of a Frobenius coboundary is a multiple of \(Q-1\) and hence vanishes mod \(p^r\). Every integral centralizer of \(G\) is block diagonal between the trivial and cyclotomic rational spectra, so an exact commuting isometry cannot turn the old zero into that nonzero label. Finally the [weighted Smith bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796941782342379) with \(c=1\) gives label recovery at \(R=r+1\), so there is no comparison at that next level. Equivalently, the one lost digit in the general truncated bound is attained.

This does not contradict full recovery at the split bound. The construction changes the trivial block, whose label has exponent \(p^b\); trying the same construction at \(r=b+1\) makes precisely that change vanish.

## 3. Explicit rank five and minimal rank in the unimodular case

For \(p=3\) take \(G_I=\left(\begin{smallmatrix}0&-1\\1&-1\end{smallmatrix}\right)\), \(S=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\), \(u=(1,1,0,0)\), and \(y=(1,0,0,0)^T\). Here \(r=b=2\) is possible with \(Q=64\). The two labels match as representations modulo 9 but their trivial labels are 0 and 6 modulo 9. The next comparison modulo 27 cannot exist. If a positive definite integer monodromy is desired for the local linear model, add a sufficiently large positive multiple of 3 of the positive definite invariant integer form \(\sum_{j=0}^2 G^j(G^j)^T\) on the cyclotomic block. The block remains unimodular over \(\mathbf Z_3\), and using this new \(N_I\) in \(A\) keeps all congruences and the same label calculation.

More generally, rank \(2p-1\) is minimal for such a truncated obstruction among order-\(p\) lattices with unimodular \(N\) and \(r\ge2\). By the prime-order census, a positive Smith loss requires both \(T\) and \(I\). If there is also a regular summand, the rank is already at least \(2p\). Otherwise \(N\) separates the trivial and cyclotomic summands rationally and integrally. A unimodular invariant symmetric pairing on \(I^v\) can be written as a trace Hermitian matrix; its determinant lies in the fixed field of conjugation and has even uniformizer valuation. Perfectness forces that valuation to equal \(-v(p-2)\), by the codifferent on each coordinate. Since \(p-2\) is odd, \(v\) must be even. Here \(v=2,u=1\) attains the smallest possible rank. The obstruction isolates a local polarized toric phenomenon, not an absolute shtuka construction.
