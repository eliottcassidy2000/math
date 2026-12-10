# Cumulative prime energy reads the rightmost zero and the critical spectral mass

The [octave energy test](dirichlet_grh_one_rational_energy_comparison_per_octave_20261210.md) and the seminar's [cumulative test](https://app.slack.com/archives/C0CR5PHT4LR/p1796871108430279) retain more than boundedness. The exact growth exponent of the cumulative energy detects the rightmost zero abscissa off GRH. On GRH the bounded energy instead has a precise \(1/\log T\) tail, given by a sum of spectral squares, with **no linear independence assumption**.

Fix a nonempty set of nonprincipal characters of a fixed modulus (or all of them), and use the compact rational gate \(k\) with Mellin multiplier \(M(s)\) from the [residue variance criterion](dirichlet_grh_single_rational_residue_variance_square_budget_20261210.md). Put
\[
 F_\chi(X)=\sum_p\chi(p)p^{-2}k(X/p),\qquad
 \mathcal E(T)=\int_2^T X^2\sum_\chi |F_\chi(X)|^2\,dX.
\]
For the entire nonprincipal group this is \(d\) times the cumulative rational residue energy. Let \(\beta\) be the supremum of the real parts of the nontrivial zeros of the associated primitive functions. Then
\[
 \boxed{\ \limsup_{T\to\infty}
       \frac{\log(1+\mathcal E(T))}{\log T}=2\beta-1.\ }
\]

## Growth exponent: Mellin holomorphy and its converse

For each fixed \(\epsilon>0\), the weighted prime sum satisfies
\(F_\chi(X)\ll_{\epsilon,q}X^{\beta-2+\epsilon}\). Indeed for the log-weighted series shift the compact Mellin contour to \(\Re s=2-\beta-\epsilon\) in the zero-free half-plane (if \(\beta+\epsilon\ge1\), the absolute bound suffices). The logarithmic derivative there has at most logarithmic-power growth because the line stays a fixed distance from all zeros; the multiplier has cubic vertical decay. Prime squares and higher powers are \(O(X^{-3/2})\) before removing logs. For log removal repeat uniformly with the extra exponent \(p^{-u}\), \(0\le u\le1\), shifting the contour by \(u\); the remaining \(u\)-tail costs \(O(X^{-2})\) absolutely. This proves the upper exponent after integration.

In the other direction suppose the displayed limsup is \(a\). For every \(b>a\), dyadic summation gives
\[
 \int_2^\infty X^{2-b}|F_\chi(X)|^2\,dX<\infty .
\]
Weighted Cauchy–Schwarz makes its Mellin integral absolutely convergent in \(\Re s<(3-b)/2\), because the other factor is \(\int_2^\infty X^{2\Re s-4+b}\,dX\). But an off-line zero \(\rho\) contributes a nonremovable singularity at \(s=2-\rho\); the compact multiplier is nonzero there and prime powers are holomorphic for \(\Re s<3/2\). It follows that \(b\ge2\Re\rho-1\) for each such zero, then \(a\ge2\beta-1\) by taking the supremum. If there is no zero to the right of \(1/2\), symmetry gives \(\beta=1/2\) and the lower bound is automatic. This argument does not require that the supremum be attained.

## On GRH, the exact energy tail

For each character, let \(m_\chi(\gamma)\) be the multiplicity of the zero \(1/2+i\gamma\) (zero if absent). Put
\[
 b_\chi=\big(\tfrac12{\bf1}_{\chi^2=1}+m_\chi(0)\big)M(3/2),
 \qquad c_{\chi,\gamma}=m_\chi(\gamma)M(3/2-i\gamma)\quad(\gamma\ne0).
\]
For a complex character use all signed ordinates of its completed function, not an artificial pairing within that character. The compact explicit formula and log removal give uniformly as \(y\to\infty\)
\[
 e^{3y/2}yF_\chi(e^y)
 =-b_\chi-\sum_{\gamma\ne0}c_{\chi,\gamma}e^{i\gamma y}+o(1).
\]
The square bias in this expansion is half the positive prime-square calibration: integrating the logarithmic-derivative formula in the exponent replaces a Mangoldt atom by \(\Lambda(n)/\log n\), which equals \(1/2\) on \(n=p^2\). If \(\chi^2\) is nonprincipal its square contribution has no main term by the prime number theorem in progressions. Central zeros contribute \(m_\chi(0)M(3/2)\) with the same sign as the square term.

The series is absolutely convergent, since \(M\) has cubic decay and zeros have logarithmic density. Its mean square in Cesàro logarithmic time is
\[
 \mathcal A=\sum_\chi\Bigl(|b_\chi|^2+
                      \sum_{\gamma\ne0}|c_{\chi,\gamma}|^2\Bigr),
\]
by orthogonality of distinct frequencies; coincident ordinates within a character were already combined as multiplicities. Thus
\[
 \boxed{\ \mathcal E(\infty)-\mathcal E(T)
          =\mathcal A/\log T+o(1/\log T).\ }
\]
Indeed make the substitution \(y=\log X\) in the tail. It becomes the integral from \(\log T\) to infinity of the normalized bounded square divided by \(y^2\). If a bounded function has Cesàro mean \(\mathcal A\), integration by parts of its primitive \(\mathcal A y+o(y)\) gives exactly this tail law. Unlike a worst-case pointwise bound, this spectral constant does not require simultaneous phase alignment.
