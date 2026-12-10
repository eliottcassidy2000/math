# A single prime-side Toeplitz tower tests Artin holomorphy and GRH jointly

The [two finite Riesz tests](artin_holomorphy_grh_finite_rational_dual_power_tests_20261210.md) read \(L\) and \(1/L\) separately. A different single observable can keep both pieces: the completed logarithmic derivative reads zeros and poles as **oppositely signed multiplicities**. All its Toeplitz matrices at an ordinary Euler-product point are positive semidefinite if and only if that Artin \(L\)-function is entire and satisfies GRH. This applies to one representation, not just a trace over its character orbit. It is an equivalence, not a proof of the required positivity.

Let \(\Lambda(s)\) be the completed \(L\)-function of a nontrivial irreducible finite-image Artin representation. Use the meromorphic continuation and functional equation from Brauer theory (see [Booker](https://annals.math.princeton.edu/wp-content/uploads/annals-v158-n3-p11.pdf)). Put
\[
 s(w)=\tfrac12+\tfrac32\frac{1+w}{1-w},\qquad
 g(w)=\frac{\Lambda'}{\Lambda}(s(w))=\sum_{j\ge0} c_j w^j
\]
as a germ at zero, where \(s(0)=2\) is in the ordinary Euler domain. Set \(t_0=\Re c_0\), \(t_j=c_j/2\) for \(j>0\), and \(t_{-j}=\overline{t_j}\). The single tower is
\[
 \boxed{\quad (t_{i-j})_{0\le i,j\le n}\succeq0
                 \quad\hbox{for every }n\ge0 .\quad}
\]
For zeta or Dedekind zeta use the completion multiplied by \(s(s-1)\) to remove the known poles.

## Why joint positivity cannot hide a pole

Write \(z=s-1/2\) and \(H(z)=\Lambda(1/2+z)\). The Artin functional equation has the conjugate reflection \(H(z)=\varepsilon\,\overline{H(-\bar z)}\) directly for the same representation, because the contragredient completion is its conjugate. No multiplication by a second \(L\)-function and no cancellation between representations are used.

Under holomorphy, the completion is entire: apparent gamma poles on the left are removed by reflection from the regular right half-plane. Its entire order is at most one, by the Brauer factorization into completed finite-order Hecke functions (and the removal of their poles). If all zeros are on the line, Hadamard factorization in \(z\) writes \(H\) as the product over \(i\gamma\) with multiplicities, times an exponential of degree at most one. The linear coefficient has zero real part by the reflection, after factoring out any zero at \(z=0\). The canonical-product compensators \(1/(i\gamma)\) are purely imaginary. Hence in \(\Re z>0\)
\[
 \Re\frac{H'}H(z)=\sum_\gamma m_\gamma
                \frac{\Re z}{|z-i\gamma|^2}\ \ge0.
\]
The sum converges locally; order one implies summability with the displayed denominator. More strongly the positive-real kernel \((H'/H(z)+\overline{H'/H(w)})/(z+\bar w)\) is the Gram sum of the features \((z-i\gamma)^{-1}\), with weights \(m_\gamma\).

Conversely if the function has nonnegative real part on the open right half-plane, a zero or pole of \(H\) in that half-plane is impossible: its logarithmic derivative has principal term \(m/(z-z_0)\) with a nonzero signed integer \(m\), whose real part is negative on one horizontal approach to \(z_0\). Reflection excludes zeros and poles on the open left half-plane as well. A pole of \(H\) at \(z_0=i\gamma\) on the boundary has \(m<0\), so \(x\,\Re(H'/H)(i\gamma+x)\to m<0\) from the right, again impossible. Thus all surviving boundary multiplicities are nonnegative. The gamma factors have no zeros, so absence of poles of the completion implies absence of poles of the underlying Artin \(L\)-function. This is the step that a test only for off-line singularities misses.

## From the germ to the all-order Gram

If \(g\) is analytic and has nonnegative real part in the disk, the Fourier moment matrices of \(\Re g(re^{i\vartheta})\) are positive semidefinite; take \(r\uparrow1\) to obtain the displayed matrices. Conversely, their \(2\times2\) minors bound \(|t_j|\le t_0\), so the Taylor series extends throughout the disk. Testing the finite matrices on geometric vectors and then passing to the limit gives \(\Re g(w)/(1-|w|^2)\ge0\). This proves the needed Carathéodory–Toeplitz implication without any hypothesis that the original meromorphic germ already extends on the disk. By uniqueness the resulting series is the original meromorphic logarithmic derivative there. This proves the equivalence.

Under the two hypotheses the Toeplitz measure is atomic at the Cayley images of the critical-line zeros, with mass \((3/2)m_\gamma/((3/2)^2+\gamma^2)\) at each image. In particular the matrices of any finite order are actually positive definite: a finite polynomial cannot vanish on infinitely many distinct atoms. The latter infinitude follows also from Hadamard and Stirling, since finite zeros would give an exponential times a polynomial, while \(\Lambda(\sigma)\) on the positive real axis has the Gamma-factor growth of positive degree.

## Explicit prime filters and finite rational certificates

In the right half-plane the \(L\)-part of the derivative is
\[
  -\sum_{p,b\ge1}\operatorname{tr}(F_p^b\mid V^{I_p})\,\log p\,(p^b)^{-s}.
\]
At the disk center, \(s(w)=2+3w/(1-w)\). For \(n=p^b\), the \(j\)-th coefficient of \(n^{-s(w)}\) is \(n^{-2}\) for \(j=0\), and for \(j\ge1\) is
\[
 n^{-2}\sum_{h=1}^j\binom{j-1}{h-1}
                         \frac{(-3\log n)^h}{h!}.
\]
So each Gram entry uses a concrete polynomial filter of prime-power log weights. The archimedean part only uses the conductor and the derivatives of the digamma function at \(1,3/2\); those are computable by their standard convergent series. From \(|\operatorname{tr}|\le\dim V\), the prime-power cutoff error at order \(j\) is \(O_{\rho,j}(P^{-1}\log^{j+1}(2P))\). For any matrix order and any precision choose a rational Hermitian approximant \(R\) with certified operator error at most \(2^{-h}\). Then \(R+2^{-h}I\succeq0\) for every such prescribed order and precision is an equivalent family of finite rational tests. A negative minor cannot be hidden by rounding at all precisions. This is a single Gram tower including the ramified local traces and the archimedean correction, with no unknown special value at a zero.
