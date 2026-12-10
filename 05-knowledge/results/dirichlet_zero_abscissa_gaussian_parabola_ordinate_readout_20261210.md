# A Gaussian log-window reads an ordinate-weighted zero abscissa without GRH

The [rightmost-line energy](dirichlet_rightmost_zero_line_energy_attainment_lag_20261210.md) reads only the globally maximal real part. A translated Gaussian, applied to the exact log-weighted prime gate *before* taking an absolute value, penalizes distant ordinates and gives a different spectral extremum. Unlike a hard frequency truncation, its transform and its arithmetic remainder are controlled explicitly. This is a localization dictionary, not an assertion that any zero is on the critical line.

Fix a primitive nonprincipal Dirichlet character (or \(\zeta\) with principal pole removed). Use the compact squared-tail gate \(k\) whose Mellin multiplier is \(J(s)=B(s,3)\prod_{j=0}^2(1-2^{-s-j})\), and set
\[
 A(t)=e^{2t}\sum_n\frac{\Lambda(n)\chi(n)}{n^2}\,k(n/e^t)
\]
with the principal contribution \(J(1)e^t\) subtracted in the zeta case. Using prime powers here, instead of integrating out the log weight, is deliberate. For fixed \(\eta>0\) and ordinate center \(\tau\in\mathbb R\), form
\[
 \mathcal G_{\eta,\tau}(u)=
 \frac1{\sqrt{2\pi\eta u}}\int_0^\infty
      e^{-(t-u)^2/(2\eta u)}e^{-i\tau t}A(t)\,dt .
\]
Define the maximum over nontrivial zeros \(\rho=\sigma+i\gamma\)
\[
 D_{\eta,\tau}=\max_\rho\left[
          \sigma+\frac\eta2\big(\sigma^2-(\gamma-\tau)^2\big)\right].
\]
Then
\[
 \boxed{\displaystyle
 \limsup_{u\to\infty}\frac{\log(1+|\mathcal G_{\eta,\tau}(u)|)}{u}
    =\max(0,D_{\eta,\tau}).}
\]
There is no GRH or LI hypothesis, no gap in real parts, and no need for an attained globally rightmost abscissa. The maximum defining this observable is attained in a finite set because the ordinate penalty tends to \(-\infty\). The Gaussian integral may be truncated at \(4(1+\eta)u\) with exponentially small error. Thus it uses finite arithmetic at each stage, albeit over a large range on the original multiplicative scale.

## Derivation

As in the [unconditional rightmost-line expansion](dirichlet_rightmost_zero_line_energy_attainment_lag_20261210.md), shift the Mangoldt Mellin line past all nontrivial zeros to \(2-\Re s=-1/4\). The functional equation bounds the logarithmic derivative on the new line, and the cubic Mellin decay and ordinary zero count justify summing all zero terms absolutely after grouping equal zeros. The possible trivial zero at 0 contributes a bounded term after multiplication by \(e^{2t}\), and the principal contribution has already been removed. Hence for \(t\ge0\)
\[
 A(t)=\sum_\rho a_\rho e^{\rho t}+O(1),\qquad
 a_\rho=-m_\rho J(2-\rho),\qquad\sum_\rho |a_\rho|<\infty .
\]
Each \(a_\rho\ne0\) since \(1<\Re(2-\rho)<2\). On the above contour, the improper integral's error times \(e^{2t}\) decays like \(e^{-t/4}\), so the bounded error suffices even for zeros high on the line.

For \(w=\rho-i\tau\), the normalized whole-line Gaussian integral of \(e^{wt}\) is \(e^{u(w+\eta w^2/2)}\). The negative half-line can be restored with exponentially small total error because \(|e^{wt}|\le1\) at \(t\le0\) and the Gaussian is centered at \(u\). The arithmetic \(O(1)\) remainder stays \(O(1)\). Therefore
\[
 \mathcal G_{\eta,\tau}(u)
   =\sum_\rho a_\rho
      \exp\!\big(u[(\rho-i\tau)+\tfrac\eta2(\rho-i\tau)^2]\big)+O(1).
\]
The real parts are exactly the displayed parabolic scores. The map \(w\mapsto w+\eta w^2/2\) is injective on the right half-plane: equality for distinct inputs would require \(w+w'=-2/\eta\). In particular distinct maximal zeros produce distinct frequencies after factoring out \(e^{uD_{\eta,\tau}}\). If the maximum is positive, their finite exponential sum is not identically zero and has positive mean square by Cesàro orthogonality. All other zeros are separated in *parabolic score* from the finite maximal group (use the ordinate penalty), so their contribution is exponentially smaller by absolute summability. This gives both the upper bound and the limsup lower bound. If the maximum is nonpositive, boundedness gives the formula directly.

For the optional finite truncation, \(A(t)=O(e^t(1+t))\) by the trivial Mangoldt count on a fixed multiplicative band, including any subtracted principal term. At \(t\ge4(1+\eta)u\), completing the square in \(-(t-u)^2/(2\eta u)+t\) bounds the tail by \(O_\eta(e^{-c_\eta u})\).

Finally, for any fixed \(\tau\), taking \(\eta\downarrow0\) recovers the global supremum \(\beta\): the scores are at most \(\beta+\eta/2\), and for each fixed zero its score tends to its real part. At positive \(\eta\), the statistic can instead expose whichever zeros maximize the ordinate-penalized score. It does not claim that every zero lies on an exposed parabola.

## Finite exponential stripping recovers more than the maximal parabola

For a fixed \((\eta,\tau)\), put \(z_\rho=(\rho-i\tau)+\frac{\eta}{2}(\rho-i\tau)^2\). Only finitely many zeros have \(\Re z_\rho>0\), and the absolutely summed contribution from all others is bounded. The proof above actually gives
\[
 \mathcal G_{\eta,\tau}(u)=
     \sum_{\Re z_\rho>0}a_\rho e^{u z_\rho}+O(1).
\]
Hence its ordinary one-sided Laplace integral, initially for \(\Re s>\max(0,D_{\eta,\tau})\), extends meromorphically to \(\Re s>0\). The poles there are exactly the finitely many \(z_\rho\) with positive score, with residues \(a_\rho\): subtract the finite exponential sum, and the bounded remainder has a holomorphic Laplace integral in that entire half-plane. No cancellation of poles is possible by injectivity of the quadratic map and the nonzero gate. Equivalently one could recover the highest-growth block by normalized Bohr averaging, subtract it, and repeat finitely many times above score zero.

In particular fixing \(\tau=0\) and using the predetermined sequence \(\eta=1,1/2,1/3,\ldots\) exposes **every** nontrivial zero eventually. Indeed for a fixed zero \(\Re z_\rho\to\sigma>0\). Inverting the quadratic map on the right half-plane and dividing the residue by \(-J(2-\rho)\) gives the ordinate, real part and multiplicity. This constructive spectral transform avoids the blind spot of repeatedly peeling global real-part suprema that might not be attained. Each stage is a finite-exponential dictionary extracted from an infinite asymptotic input, not a claim of a finite certified numerical zero computation.
