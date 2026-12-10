# Lagged rational prime energies recover the zero ordinates and multiplicities on GRH

The [cumulative energy tail](dirichlet_grh_cumulative_energy_zero_abscissa_and_tail_constant_20261210.md) reads only total squared spectral mass at lag zero. Keeping two multiplicative cutoffs in the same Gram readout recovers the whole discrete measure of zero ordinates, including shared ordinates across characters. No linear independence assumption is used. This is a reconstruction theorem conditional on GRH, not a proof that the zeros all lie on the line.

Fix a modulus \(q\), put \(d=\phi(q)\), and use the [rational residue weights](dirichlet_grh_single_rational_residue_variance_square_budget_20261210.md) with the dilation-2 quadratic spline. Its Mellin transform \(M(s)\) is nonzero for \(\Re s>0\), including the detection line. Put
\[
 r_a(X)=W_a(X)-d^{-1}\sum_b W_b(X),\qquad
 r(X)=(r_a(X))_a .
\]
For each positive rational \(\lambda\), the matrix
\[
 C(\lambda)=
 \lim_{T\to\infty}
  \lambda^{3/2}\log T\int_T^\infty X^2\,r(X)r(\lambda X)^{\mathsf T}\,dX
\]
exists under GRH for the retained channels. The integral prior to the known external normalization is a limit of **exact rational matrices**: at rational finite endpoints, sweep the union of the two rational knot lists and integrate polynomial products. A version including \(\zeta\) replaces the subtracted average by the rationally approximated principal model divided by \(d\); an \(O(X^{-2})\) error does not affect the limit.

## Recover the phase measure

Choose the unitary character transform \(U_{\chi a}=\chi(a)/\sqrt d\). For each signed ordinate \(\gamma\ne0\), define
\[
 v_\gamma(\chi)=-\frac{M(3/2-i\gamma)}{\sqrt d}\,m_\chi(\gamma),
\]
where \(m_\chi(\gamma)\) is the multiplicity in the primitive function inducing \(\chi\), set to zero when absent; the principal row is omitted or set to zero in the unanchored version. At zero let \(v_0\) be the vector of negative square-plus-central biases divided by \(\sqrt d\). The same formula for nonzero ordinates applies to the optional anchored principal row with \(m_\chi\) taken from \(\zeta\). Then
\[
 \boxed{\quad U C(e^u)U^*
        =\sum_{\gamma}e^{-i\gamma u}v_\gamma v_\gamma^* .\quad}
\]
This is a discrete positive matrix measure, not just a list of unordered scalar norms. Its rank-one atoms record exactly which characters share each ordinate.

To prove the identity, put \(y=\log X\). The normalized residue vector \(e^{3y/2}y\,Ur(e^y)\) is \(\sum_\gamma v_\gamma e^{i\gamma y}+o(1)\) uniformly for large \(y\), by the compact GRH explicit formula and log removal. The series is absolutely summable. The lagged integral then uses \(dy/[y(y+u)]\) with the factor \(e^{3u/2}\) already accounted for by the normalization. For every fixed \(u\), this can be replaced by \(dy/y^2\) with \(o(1/\log T)\) error. The Cesàro mean of the product of the two almost periodic vectors keeps just equal frequencies, and gives \(e^{-i\gamma u}\) on the corresponding matrix coefficient. Integration by parts in the primitive of the Cesàro error converts the ordinary mean into the claimed weighted tail limit. No randomization is needed.

Values at positive rational \(\lambda\) determine the continuous function of \(u\) by density; the series also converges uniformly. For each \(\omega\in\mathbb R\), the Cesàro Fourier coefficient of \(UC(e^u)U^*\) at \(e^{-i\omega u}\) gives \(v_\omega v_\omega^*\). Thus the diagonal at a nonzero ordinate gives \(|M(3/2-i\omega)|^2m_\chi(\omega)^2/d\). The multiplier is never zero there and the multiplicity is a nonnegative integer, so take its positive square root. At zero, the known square bias is subtracted from the modulus of the diagonal amplitude to obtain the central multiplicity. Negative ordinates cause no extra ambiguity: they are separate when using both directions of the lag, and conjugation of characters accounts for the real residue-space matrix. In particular \(C(1)\) alone measures total mass, but the lagged Gram matrices determine the complete marked ordinate data.


## A single non-dense integer dilation sequence suffices

One need not read a dense set of lags to reconstruct the atoms. Use just
\[
 \lambda_m=2^m3^{m^2},\qquad m=1,2,\ldots .
\]
For any real trial ordinate \(\omega\),
\[
 v_\omega v_\omega^*
  =\lim_{N\to\infty}\frac1N\sum_{m=1}^{N}
        e^{i\omega\log\lambda_m}\,U C(\lambda_m)U^* .
\]
Indeed for two distinct frequencies their difference \(\delta\ne0\) gives the phase polynomial
\[
 \frac{\delta\log 3}{2\pi}m^2+\frac{\delta\log 2}{2\pi}m.
\]
The two coefficients cannot both be rational by the irrationality of \(\log 2/\log 3\); Weyl's polynomial equidistribution criterion therefore makes its exponential average zero. Matching frequencies give average one. Absolute convergence of the matrix series permits the interchange with the averages, uniformly even though the selected lags go to infinity. Each individual \(C(\lambda_m)\) is defined by the fixed-lag tail limit first; no uniform-in-lag tail estimate is assumed. This avoids the aliasing of a geometric lag sequence while using only a single increasing, predetermined integer list.
