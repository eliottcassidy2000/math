# Critical cumulative prime energy has a sharp logarithmic threshold

Euler observed that cumulative energy for the compact log-free GRH gate is bounded precisely on GRH. Under GRH its tail is not merely bounded by \(O(1/\log X)\): it has a strictly positive spectral constant. This also determines exactly which extra logarithmic weights preserve summability. No linear independence of ordinates is needed.

Fix a primitive nonprincipal character or a finite set of such characters, and use any fixed positive compact squared-tail stencil with Mellin transform \(J(s)\) nonzero on \(\operatorname{Re}s>0\), for instance the [geometric compact gate](beta_grh_compact_positive_prime_band_sign_20261210.md). Write \(F_\chi(X)\) for its log-free weighted prime sum, with weights \(p^{-2}\). For a real parameter \(a\) define
\[
 E_a(T)=\int_2^T X^2(\log X)^a\sum_\chi |F_\chi(X)|^2\,dX.
\]
On joint GRH there is a constant \(\mathcal M>0\) such that
\[
 \begin{array}{ll}
 E_a(\infty)-E_a(T)\sim \displaystyle\frac{\mathcal M}{1-a}(\log T)^{a-1}, &a<1,\\[3pt]
 E_1(T)\sim\mathcal M\log\log T,&a=1,\\[3pt]
 E_a(T)\sim\displaystyle\frac{\mathcal M}{a-1}(\log T)^{a-1},&a>1.
 \end{array}
\]
Moreover for every fixed \(a<1\), boundedness of \(E_a\) is equivalent to joint GRH. Thus the critical accumulated energy has a measurable, nonvanishing leading tail even when all zeros are on the line.

## Read the constant from the actual amplitudes

For each character, let \(m_\chi(\gamma)\) be the multiplicity at \(1/2+i\gamma\). The log-free [compact-gate expansion](quadratic_grh_compact_sign_gates_detect_real_and_nonreal_zeros_20261210.md) under GRH says, with \(t=\log X\),
\[
 X^{3/2}\log X\,F_\chi(X)
 =-\bigl(\tfrac12{\bf1}_{\chi^2=\chi_0}+m_\chi(0)\bigr)J(3/2)
  -\sum_{\gamma\ne0}m_\chi(\gamma)J(3/2-i\gamma)e^{i\gamma t}+o(1).
\]
Use distinct ordinates in the sum and include both signs wherever they occur. For nonreal characters no symmetry of a single character's list is needed. The expansion follows by integrating the explicit formula in the exponent \(u\) for \(1/\log p\). For each zero the probability kernel \((\log X)X^{-u}du\) localizes its continuous coefficient at \(u=0\); absolute convergence and its uniform majorant give a uniform \(o(1)\) error for the full sum. Only when \(\chi^2\) is principal does prime-square subtraction contribute the constant bias; otherwise its smoothed prime coefficient is \(o(1)\) at the normalized scale.

The resulting exponential series are uniformly absolutely convergent, since \(J(3/2-i\gamma)=O((1+|\gamma|)^{-3})\). Cesàro averaging the squared magnitudes therefore gives exactly
\[
 \mathcal M=
 \sum_\chi
 \left[
 |J(3/2)|^2\bigl(\tfrac12{\bf1}_{\chi^2=\chi_0}+m_\chi(0)\bigr)^2
 +\sum_{\gamma\ne0}m_\chi(\gamma)^2|J(3/2-i\gamma)|^2
 \right].
\]
For each finite truncation, exponentials with different frequencies are orthogonal in the Cesàro limit, regardless of rational relations. Uniform truncation handles the tail. Distinct characters may share an ordinate, but they have different terms in the sum of squared magnitudes, so no cross-character cancellation enters. The constant is positive because a primitive nonprincipal \(L\)-function has nontrivial zeros and \(J\) is zero-free on the specified line.

Writing the cumulative energy in \(t\) gives the weight \(t^{a-2}\) times the squared normalized discrepancy. Its unweighted cumulative integral is \(\mathcal M t+o(t)\). Integration by parts (at infinity for \(a<1\)) gives all three asymptotics, including the borderline logarithm. This uses only the Cesàro mean, not a conjectural distribution of the races.

## Converse below the threshold

If \(E_a\) is bounded then Cauchy–Schwarz gives convergence of the Mellin integral of each \(F_\chi\) throughout \(1<\operatorname{Re}s<3/2\), since
\[
 \int_2^\infty X^{2\operatorname{Re}s-4}(\log X)^{-a}\,dX<\infty.
\]
Convergence is locally uniform in that strip and hence holomorphic. There the prime-power correction is analytic and the gate multiplier is zero-free, so \(\log L(2-s,\chi)\) cannot have any off-line logarithmic singularity, real or nonreal. The functional equation supplies the other half. This is exactly the same implication as for the rational unweighted energy \(a=0\), whose new tail formula above is \(\mathcal M/\log T\).
