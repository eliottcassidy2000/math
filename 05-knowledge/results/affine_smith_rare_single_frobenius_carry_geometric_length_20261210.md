# Above half rank, almost every rare Artin carry has exactly one active Frobenius digit

December 10, 2026. Complements the seminar's half-rank Gaussian transition. The [rotated Smith grades](affine_subfield_scalar_marks_full_prime_power_smith_digits_20261210.md) have a different regime at any fixed rank fraction strictly above one half: repair is exponentially rare, and conditioned on a repair its total carry length has a geometric law. The digits do not become independent; rather, two simultaneous upward excursions carry an extra exponential cost.

Fix \(q=p^t\), an allowed unmarked subfield \(\mathbb F_{p^s}\), and \(m=p^s-1>1\). Choose an exponent tuple uniformly in \(\{0,\ldots,q-1\}^d\), conditioned on its degree \(D_0\) not being divisible by \(m\). Let \(r=\lfloor\alpha d\rfloor\) with \(1/2<\alpha<1\). Write \(H=q-1\), \(R_d=rH\); \(D_i\) is the sum of the \(i\)-th rotated exponents, and an active digit is one with \(D_i\ge R_d\). Let \(E_d=\sum_i (\lfloor D_i/H\rfloor+1-r)_+\) be the Smith valuation of this mode.

Define \(B\) uniform on \(\{0,\ldots,H\}\), \(\psi(\theta)=\log\mathbb E e^{\theta B}\). Let \(\theta_d>0\) solve \(\psi'(\theta_d)=R_d/d\), \(\sigma_d^2=\psi''(\theta_d)\), and \(I_d=\theta_d R_d/d-\psi(\theta_d)\). Then
\[
\Pr(E_d>0\mid D_0\not\equiv0\bmod m)
\sim
 \frac{t}{1-1/m}\,
 \frac{e^{-dI_d}}{\sqrt{2\pi d\sigma_d^2}}
 \left(\frac{z_d}{1-z_d}-\frac{z_d^m}{1-z_d^m}\right),
 \qquad z_d=e^{-\theta_d}.
\]
Conditional on having a carry and passing the noninvariance filter, the probability that **two or more digits are active** is exponentially small. And, writing \(\theta=\lim\theta_d\), the total carry length converges in distribution to
\[
\Pr(E=k)=\big(1-e^{-\theta H}\big)e^{-\theta H(k-1)},\qquad k=1,2,\ldots .
\]
In particular a typical nonzero *relative rank-up* factor far above half rank has order \(p\), even while the original factor may have longer \(p\)-power order. The subfield filter changes the number of rare factors but does not change their limiting geometric length law.

## Proof

For one digit, rotating the digits of each exponent permutes the uniform set. Thus \(D_i\) has the law of a sum of \(d\) independent copies of \(B\). The rotation multiplies the exponent by \(p^i\bmod H\) (with zero and \(H\) fixed), so \(D_i\equiv p^iD_0\bmod m\). Also \(R_d\equiv0\bmod m\). The noninvariant single-digit event is thus \(D_i=R_d+j\) with \(j\ge1,\ m\nmid j\).

Under the exponential tilt \(\theta_d\), the mean sum is \(R_d\), with lattice span one. The tilted local central limit estimate gives \(\Pr_{\theta_d}(D_i=R_d+j)\sim(2\pi d\sigma_d^2)^{-1/2}\) for each fixed \(j\), and an \(O(d^{-1/2})\) upper bound uniform in the integer \(j\). For example both statements follow by Fourier inversion: \(\theta_d\) stays in a fixed compact interval, the finite-support characteristic function has a uniformly quadratic Gaussian bound near the origin and modulus bounded strictly below one on the complement in \([-\pi,\pi]\); expanding at scale \(d^{-1/2}\) proves the local limit. Undoing the tilt multiplies that probability by \(e^{-dI_d}e^{-\theta_dj}\). Dominated summation in the overshoot gives the displayed geometric-series factor. The noninvariance event itself has probability \(1-1/m+O(q^{-d})\), by the finite Fourier formula modulo \(m\): every nontrivial residue Fourier coefficient of \(B\) is \(1/q\).

For distinct digit positions \(i,k\) in one exponent column, let their rotated values be \(Y_i,Y_k\). They have the same marginal law, but \(Y_i-Y_k\) is not constant. For every positive \(\theta\), strict Cauchy–Schwarz gives
\[
 \mathbb E e^{\theta(Y_i+Y_k)/2}
       <\mathbb E e^{\theta B}.
\]
If both digits are active, the sum of the \(d\) column averages of this pair exceeds \(R_d\). Chernoff at \(\theta_d\) therefore costs \(e^{-dI_d}\kappa^d\) for some \(\kappa<1\), since \(\theta_d\to\theta>0\); the finite number of pairs does not affect the exponential saving. This bound still holds upon imposing the subfield filter. Hence the single-digit asymptotic multiplies by \(t\), with multiple active digits exponentially negligible relative to the single-digit prefactor.

Finally only one digit affects \(E_d\) with asymptotic conditional probability one. Its overshoot has limiting mass proportional to \(e^{-\theta j}\) on \(j\ge1,\ m\nmid j\). The carry length is \(1+\lfloor j/H\rfloor\), and \(H\) is divisible by \(m\). Each successive block of length \(H\) contains the same permitted residue pattern, shifted by \(H\), which multiplies its mass by \(e^{-\theta H}\). That proves the geometric law and the claimed independence from the subfield at this normalized level.
