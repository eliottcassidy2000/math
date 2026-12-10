# Compact rational prime signs can also detect a real exceptional zero

The beta band tests use the fact that beta has no real zero in the detection interval. For arbitrary primitive nonprincipal **real** Dirichlet characters, an exceptional real zero can reinforce, rather than spoil, the usual eventual negative sign. A movable rational multiplier fixes that direction without sacrificing the critical-line bias. The result is a family of compact rational tests for each quadratic GRH, including both real and nonreal failures.

Let \(D_a F(X)=F(aX)\), \(x_+=\max(x,0)\), and
\[
 F_\chi(X)=\sum_{p>X}\chi(p)p^{-2}(1-X/p)_+^2,\qquad
 K=\prod_{j=0}^2(1-2^{-j}D_2),\qquad P=(1+D_2)(1+D_3).
\]
For each rational \(c\in(2^{-3/2},1/2)\) and \(n\ge0\), set
\[
 F_{\chi,c,n}=(c-D_2)P^n K F_\chi .
\]
This is a finite rational weighted prime sum at integer \(X\): \(K\) kills the quadratic tail exactly, and the outer operators only dilate its compact band. Its support lies in \((X,16\cdot 6^n X)\); endpoints with zero weight are harmless.

**Theorem.** GRH for \(L(s,\chi)\) is equivalent to the following statement: for every such rational \(c\), some \(n\) has \(F_{\chi,c,n}(X)\le0\) at every sufficiently large integer \(X\). If GRH holds, then for each \(c\) *all* sufficiently large fixed \(n\) have a strictly negative sign with a margin of order \(X^{-3/2}/\log X\). No assertion is made that these signs hold unconditionally. The quantifier over \(c\) is essential to the mechanism for detecting real zeros arbitrarily close to the critical line.

## Critical-line bias is never lost

The Mellin multiplier of this gate is
\[
 M_{c,n}(s)=B(s,3) \prod_{j=0}^2(1-2^{-s-j})
                 (c-2^{-s})[(1+2^{-s})(1+3^{-s})]^n .
\]
It is positive at \(s=3/2\). The \(K\) kernel is nonnegative, by the divided-difference mechanism in the [compact beta gate](beta_grh_compact_positive_prime_band_sign_20261210.md); only the moving \(c-D_2\) part can introduce negative weights.

Under GRH, write \(P(s)=(1+2^{-s})(1+3^{-s})\) for the multiplier of the corresponding dilation operator. On \(\operatorname{Re}s=3/2\), \(|P(s)|/P(3/2)\le1\), with strict inequality whenever \(\operatorname{Im}s\ne0\). Indeed equality in both triangle inequalities requires both \(\gamma\log2\) and \(\gamma\log3\) to be integral multiples of \(2\pi\), incompatible with \(\gamma\ne0\) by unique factorization. Therefore each noncentral normalized zero amplitude tends to zero as \(n\to\infty\), and the total does too by dominated convergence: the undilated beta kernel is \(O((1+|\gamma|)^{-3})\), the other fixed multipliers are bounded, and the usual Dirichlet zero count is \(O(T\log(qT))\) for conductor \(q\).

The real term from prime squares is \(-\tfrac12 M_{c,n}(3/2)X^{-3/2}\) for the log-weighted comparison. A zero exactly at the center only adds a negative term \(-m M_{c,n}(3/2)X^{-3/2}\), where \(m\) is its multiplicity. For the log-free comparison these leading terms and the absolutely summed oscillatory coefficients acquire a common \(1/\log X\). This follows as in the [eightfold beta proof](beta_grh_eightfold_prime_band_three_moment_zero_budget_20261210.md): integrate the log-weighted explicit formula in the extra exponent \(u\ge0\); the uniform contour and prime-power estimates apply on \(u\in[0,1]\) at each fixed \(c,n\), the omitted \(u\ge1\) part is \(O(X^{-2})\), and \((\log X)X^{-u}du\) selects the \(u=0\) coefficient. Thus for all sufficiently large fixed \(n\) the square and central terms beat the entire remaining sum.

## An exceptional real zero now spoils at least one sign

The factors other than \(c-2^{-s}\) cannot erase an off-line singularity in \(1<\Re s<3/2\). In this strip the prime Dirichlet term is \(\log L(2-s,\chi)\) minus an analytic prime-power remainder. The stationary root line of the movable factor is \(\Re s=-\log_2 c\).

If there is no real zero to the right of \(1/2\) but there is a nonreal off-line zero, choose any eligible rational \(c\) whose root line misses that particular zero's image \(s=2-\rho\). For no \(n\) can the associated gate have an eventual negative sign: its negative would have a nonnegative tail, hence a singularity on the real convergence boundary by Landau, whereas the real analytic continuation is regular throughout the detection interval. The retained nonreal logarithmic singularity forces the boundary to be inside or before its real part.

Otherwise let \(\beta_0\in(1/2,1)\) be the rightmost real zero, and set \(s_0=2-\beta_0\). Choose a rational \(c\) strictly between \(2^{-3/2}\) and \(2^{-s_0}\). Then \(M_{c,n}(s_0)<0\) for **every** \(n\), with all other multipliers positive there. As \(s\uparrow s_0\) along the real axis, \(\log L(2-s,\chi)=m\log(s_0-s)+O(1)\to-\infty\). The Mellin transform of the gate therefore tends to \(+\infty\), not \(-\infty\). If the gate were eventually nonpositive, Landau for its negative would force its tail integral to converge on the real interval up to \(s_0\): there is no earlier real singularity. Its value there is bounded below by the vanishing-free finite initial contribution, and hence cannot tend to \(-\infty\) at \(s_0\). This contradicts the opposite limit just found. If a nonreal singularity forces an earlier boundary instead, that is already a Landau contradiction. The argument also accounts for an even-multiplicity real zero.

In both cases, integer cutoffs suffice. Differentiating the fixed squared-tail combination gives \(F'_{\chi,c,n}(X)=O_{c,n}(X^{-2})\). Thus an eventual negative integer sign implies the real upper comparison \(O_{c,n}(X^{-2})\). Subtract a fixed positive majorant of that order before applying Landau to the resulting negative; its Mellin transform is regular in the entire detection strip and neither changes nor cancels the logarithmic singularities. This completes the equivalence.

For characters known independently to have no exceptional real zero, \(c-D_2\) can be omitted and the same proof uses only nonnegative rational compact kernels \(P^nK\). In that case a single suitably smoothed eventual sign suffices, without requiring localization of any individual zeros.
