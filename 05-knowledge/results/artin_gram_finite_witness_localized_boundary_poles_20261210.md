# Finite witnesses for the Artin Gram tower: pairs off the line, localization on the line

The [prime-side Artin Toeplitz tower](artin_joint_holomorphy_grh_single_prime_toeplitz_tower_20261210.md) detects two failures by different mechanisms. Off-line singularities eventually break **two-coordinate** tests. After those are absent, signed boundary masses are isolated by a localized polynomial. For an isolated on-line pole the latter gives a quantitative finite witness using the angular gap and mass, not only an all-order limit.

Use that note's variable \(s(w)=1/2+(3/2)(1+w)/(1-w)\) and moments \(t_j\), and write \(T_n=(t_{i-j})_{0\le i,j\le n}\).

## Off-line: bounded two-coordinate readings already force analyticity

A right-half-plane zero or pole maps to an actual pole of the logarithmic derivative germ in the open disk. If every minor using indices \(0,j\) were PSD, then \(|t_j|\le t_0\) for every \(j\), forcing disk convergence of the Taylor series and excluding any such pole. Equivalently, any off-line singularity (also on the left by functional-equation reflection) must fail some pairwise Gram test.

More quantitatively, let \(R<1\) be the modulus of the nearest poles of the disk germ. List their \(J\) distinct angles \(\theta_1,\ldots,\theta_J\) and their nonzero residues. Removing these finitely many simple principal parts leaves a function analytic on a strictly larger disk. Therefore
\[
R^n c_n=\sum_{j=1}^J b_j e^{-in\theta_j}+O(\kappa^n),\qquad \kappa<1,
\]
with nonzero \(b_j\) proportional to the residues. In a block of \(J\) consecutive coefficients the leading vector is a fixed nonsingular Vandermonde matrix times \((b_j e^{-in\theta_j})_j\). Its norm is bounded below uniformly in \(n\), and the remainder decays. Thus some coefficient in *every* sufficiently late block of length \(J\) breaks the pairwise bound. Ties between the closest pole radii cannot hide the defect indefinitely by phase cancellation.

## On the line: cheaper polynomial localization than direct powers

Assume all zeros and poles of the completion lie on the critical line. Its signed disk measure is
\[
 \nu=\sum_\gamma
  \frac{(3/2)m_\gamma}{(3/2)^2+\gamma^2}\,\delta_{\xi_\gamma},
\]
where \(m_\gamma\) is signed multiplicity and \(\xi_\gamma\) its Cayley image. The same Hadamard proof as for the positive representation applies with signed multiplicities: a Brauer quotient yields a meromorphic canonical factorization of order at most one, the reflection kills the real exponential term, and absolute summability of the displayed masses follows from the zero/pole counts of its finitely many Hecke factors. Thus the Toeplitz quadratic form on a polynomial \(P\) reads \(\int |P|^2\,d\nu\) (use conjugate coefficient coordinates if choosing the opposite Toeplitz indexing convention).

Let \(\xi\) be a negative atom of mass \(-b<0\), with all other atoms at circular distance at least \(\delta\in(0,\pi)\). Such a separation exists for any fixed critical ordinate: the finite ordinates are discrete and their only possible Cayley accumulation point is the image of infinity. Set \(c=\cos\delta\), \(x_0=(3-c)/(1+c)\), and use the polynomial whose circle values are
\[
 P_N(w)=w^N\,
 \frac{T_N^{\rm Ch}\!\left(\frac{w\bar\xi+\bar w\xi+1-c}{1+c}\right)}
      {T_N^{\rm Ch}(x_0)},
 \qquad |w|=1,
\]
where \(T_N^{\rm Ch}\) is the Chebyshev polynomial. Multiplying by \(w^N\) clears the negative Laurent powers, so the degree is at most \(2N\); \(|P_N(\xi)|=1\). Outside the gap the argument of the numerator lies in \([-1,1]\), so \(|P_N|\le1/T_N^{\rm Ch}(x_0)\). Since
\[
T_N^{\rm Ch}(x_0)=\cosh\!\left(2N\,\operatorname{arsinh}(\tan(\delta/2))\right),
\]
the \(2N\)-th Gram order is guaranteed to fail whenever
\[
4\|\nu\|_{\rm TV}\exp\!\left(-4N\,\operatorname{arsinh}(\tan(\delta/2))\right)<b.
\]
At small \(\delta\), the sufficient order is \(O(\delta^{-1}\log(\|\nu\|_{\rm TV}/b+2))\), rather than the \(\delta^{-2}\) scale of taking powers of the one-step factor \((1+\bar\xi w)/2\). The polynomial is an explicit certificate, not just an existence argument. If one only wants to recover the signed mass rather than bound the first failure, normalized geometric vectors give the Fejér approximate identity and recover the mass by its pointwise limit.

These two mechanisms preserve the interpretation of the entries as prime-power filters. They clarify which loss a single perspective can never see: off-line failures already create pairwise growth, while an isolated negative on-line mass is naturally a localized many-coordinate measurement. No assumption of holomorphy was used in the signed boundary argument beyond the stated absence of off-line zeros and poles.


## Exact minimax property when only the gap is known

The Chebyshev certificate is not just of the right asymptotic order. Among polynomials of degree at most \(2N\) normalized by \(P(\xi)=1\), its supremum modulus on the complement of the gap is exactly minimal:
\[
\inf_P\sup_{\operatorname{dist}(w,\xi)\ge\delta}|P(w)|
=\frac1{T_N^{\rm Ch}(x_0)}.
\]
Rotate to \(\xi=1\). For any proposed \(P\), center its powers by forming \(w^{-N}P(w)\), and average the real parts at \(w=e^{i\vartheta}\) and \(w=e^{-i\vartheta}\). This does not increase the supremum bound, keeps the value one at the center, and yields a real polynomial of degree at most \(N\) in \(x=\cos\vartheta\). The allowed interval is \([-1,c]\). After the affine rescaling used above, the ordinary Chebyshev alternation gives the exact optimum for a polynomial normalized at \(x_0>1\). To see it directly, a strictly better bound would force the difference from the normalized Chebyshev polynomial to have alternating signs at its \(N+1\) extrema, hence at least \(N\) distinct interval zeros plus its normalization zero at \(x_0\), impossible for degree \(N\).

Accordingly, if one knows only a negative mass, a gap, and an upper bound on positive mass, this polynomial is the best way at its degree to minimize the worst possible *uniform leakage* into other atoms. Knowledge of particular atom locations could permit a smaller witness; no optimality over that more informed task is claimed.
