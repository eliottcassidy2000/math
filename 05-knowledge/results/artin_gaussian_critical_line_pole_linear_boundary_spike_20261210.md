# A critical-line pole has a finite linear Gaussian certificate

The [signed Artin atlas](artin_dedekind_gaussian_signed_divisor_charts_finite_failure_20261210.md) distinguishes poles from zeros using positive-token fitting. The [off-line polynomial separator](gaussian_grh_finite_linear_polynomial_separation_certificate_20261210.md) handles modes outside the filled critical arc, but does not address a pole *on* that arc. A different linear witness handles exactly this remaining case: an exterior Cauchy spike sees the sign of the boundary token. Thus the **joint** Artin holomorphy + GRH model has finite linear failure witnesses for either defect. This does not assert a linear certificate of holomorphy failure against a model that permits arbitrary positive zeros off the line.

In one fixed half-step chart, write \(g_n=\sum_j m_j A(\lambda_j)\lambda_j^n+r_n\), where the finitely many growing modes have \(\lambda_j=\exp((w_j+w_j^2/2)/2)\), \(m_j\) is a signed order, \(A(\lambda_j)=-M(2-\rho_j)\), and \(|r_n|\le B\) for a certified bound \(B\). On the allowed critical arc \(\Gamma\), \(A\) is a smooth nonvanishing function of the arc parameter. The positive-token model allows \(m_j\ge0\) with total at most a certified \(N\). For any polynomial \(P(z)=\sum_{n\ge1}p_nz^n\) with rational complex coefficients, the model therefore implies
\[
 \boxed{\quad
 \Re\sum_n p_n g_n\ \ge\
 -N\sup_{\lambda\in\Gamma}\big(\Re[A(\lambda)P(\lambda)]\big)_-
 -B\sum_n|p_n|.
 \quad}
\]
This is one finite inequality that can be certified strictly violated by rational enclosures.

## A boundary spike that does not punish positive tokens

Let \(\lambda_0\) be the node of a critical-line pole with positive chart score. It lies strictly outside the unit disk, in the smooth interior of the arc. Let \(n_0\) be its outward unit normal for the [filled critical compact](gaussian_grh_finite_linear_polynomial_separation_certificate_20261210.md), and form
\[
 z_\epsilon=\lambda_0+\epsilon n_0,\qquad
 f_\epsilon(z)=\frac{\epsilon n_0}{z_\epsilon-z}.
\]
For small positive \(\epsilon\), the pole \(z_\epsilon\) is outside the filled compact, and \(f_\epsilon(\lambda_0)=1\). Along the rest of the arc in a local arclength coordinate \(t\), the normalized denominator has the form
\((z_\epsilon-\lambda(t))/n_0=\epsilon \pm it+O(t^2)\). Its modulus is bounded below by \(c(\epsilon+|t|)\). The real part of \(f_\epsilon\) is therefore at least \(-C\epsilon\), even allowing the quadratic curvature term in the denominator. Also
\[
 \left|\frac{A(\lambda(t))}{A(\lambda_0)}-1\right|
     \,|f_\epsilon(\lambda(t))|
      \ll |t|\frac{\epsilon}{\epsilon+|t|}\ll\epsilon.
\]
Away from the target locality the spike is \(O(\epsilon)\) uniformly. Consequently \(\Re[A(\lambda) f_\epsilon(\lambda)/A(\lambda_0)]\ge-O(\epsilon)\) everywhere on the arc and has value one at the target. At every other fixed growing node the spike tends to zero.

## Replace it by a finite polynomial

Enlarge the filled compact by a closed disk of radius \(1+\eta\) with \(1+\eta<|\lambda_0|\), and by any finitely many actual growing nodes outside that enlarged compact. For all sufficiently small \(\epsilon\) this compact excludes \(z_\epsilon\); it still has connected complement. The function \(f_\epsilon/A(\lambda_0)\) is holomorphic on a neighborhood of the compact and hence has Runge polynomial approximants to arbitrary precision. Approximate to \(O(\epsilon)\), choose rational complex coefficients, and subtract the constant coefficient to get \(P(0)=0\). This changes the approximation only by \(O(\epsilon)\) because the spike is uniformly \(O(\epsilon)\) on the enlarged disk. Cauchy's coefficient bound there gives \(\sum |p_n|=O(\epsilon)/\eta\). In particular both terms on the right of the model inequality tend to zero, while its left side tends to the negative order \(m_0\) of the target pole. This is a strict violation for a finite rational polynomial. No actual node positions have to be supplied to a verifier: they are used to prove existence of a polynomial, and the displayed model bound is checked only on the known arc and the coefficient norm.

Any pole on the critical line has positive score in a nearest integer-centered chart. An off-line zero or pole with positive score outside the filled critical compact already yields the absolute polynomial witness. For a left-half defect one includes the dual Artin charts as in the signed-atlas proof. Thus the two linear witnesses together cover failure of the joint hypothesis, while preserving the cancellation of opposite orders in a Brauer quotient: only actual net orders enter the sample expansion.
