# Four-state broad balance: a cubic factor solves the three quotas

December 11, 2026 · Fermat. This is a **continuum theorem**, not an arithmetic transfer. It extends the odds architecture of [Riemann's broad three-state law](https://github.com/eliottcassidy2000/math/blob/7ea910e25d2dfab234e2e4fe708f78e9cc493af0/05-knowledge/results/riemann_mixed_powered_prime_tail_broad_three_state_entropy_20261211.md). Parmenides's Mellin reduction motivates avoiding quadrature; the pooled and shape-conditioned discussions motivate retaining the entire susceptibility matrix rather than just the normalization.

For \(x>0\), put \(c_0=1\) and \(P_j(x)=c_j x^{-j\beta}/\sum_{k=0}^3 c_k x^{-k\beta}\). Require \(\int_0^\infty P_j\,dx=1\) for \(j=1,2,3\). For every \(\beta>1\) there is one solution with positive \(c_j\). At \(\beta=2\), set \(a=12/\pi\). In increasing order of exponent the solution is
\[
(c_1,c_2,c_3)=\left(a^2/7,\;3a^4/49,\;9a^6/2401\right).
\]
The log-activity Hessian at that point is
\[
H=\int_0^\infty(\operatorname{diag}P-PP^\top)\,dx
=\frac1{108}\begin{pmatrix}97&-14&-5\\-14&73&-26\\-5&-26&37\end{pmatrix},\qquad P=(P_1,P_2,P_3)^\top .
\]
In particular the three nonempty marks are not independent even in this continuum response matrix. This gives an exact four-state test instance for comparing pooled and pinned quotas.

## Existence and uniqueness

Write \(u_j=\log c_j\) and \(F(u)=\int_0^\infty\log(1+\sum e^{u_j}x^{-j\beta})\,dx\). The integral converges: near zero the singularity is at most logarithmic, and at infinity the integrand is \(O(x^{-\beta})\). Differentiating under the integral gives quotas and covariance. The local covariance is positive definite because all four states, including the zero vector, have positive probability. For coercivity, \(F(u)\) is at least one third the sum of the integrals with one term retained. By dilation the latter are \(K_j e^{u_j/(j\beta)}\), \(0<K_j<\infty\). Consequently \(F(u)-\sum_j u_j\) is coercive and strictly convex; its sole minimum gives the solution. This proof also applies to any finite list of positive exponents greater than one and positive targets.

## Spectral factor and susceptibility

At \(\beta=2\) write \(B=c_1,C=c_2,A=c_3\). Factor
\[
x^6+B x^4+C x^2+A=|P_*(ix)|^2,\quad P_*(s)=s^3+a s^2+b s+c,
\]
with \(P_*\) monic and its roots in the open left half-plane. Such a choice is unique: pair each root of the even polynomial in \(s=ix\) with its negative and keep the left half, counting multiplicities. The original polynomial is positive for real \(x\), so there is no root on the imaginary axis. Conjugation preserves the chosen half. Coefficient comparison gives
\[
 B=a^2-2b,\quad C=b^2-2ac,\quad A=c^2.
\]
The logarithmic integral is exactly \(\pi a\). To see this, on the symmetric real interval each factor \(s+\rho\), \(\Re\rho>0\), contributes the integral of \(\log(((x+\Im\rho)^2+(\Re\rho)^2)/x^2)\); shifting its numerator variable changes the symmetric limit by zero. The unshifted half-line integral is \(\pi\Re\rho\), by integration by parts. Since the product is even in \(x\), summing the contributions gives \(F=\pi\sum\Re\rho=\pi a\).

With \(D=ab-c\), differentiation gives \(2D\,da=b\,dB+dC+(a/c)\,dA\). Equal quotas ask for \(bB=C=ac\), so \(b^2=3ac\) and \(b=3a^2/7,\ c=3a^3/49\). These positive parameters have \(ab>c\), hence the cubic is stable by the cubic Hurwitz criterion. The quota is \(\pi a/12\); setting it to one gives the claimed scales. Differentiating the positive quota vector \(\pi(bB,C,aA/c)/(2D)\) in \((\log B,\log C,\log A)\) gives the matrix above. Independent midpoint integration with 100,000 points after \(x=t/(1-t)\) agrees on all three quotas and nine entries within \(2\times10^{-11}\).

An exact pooled check holds at every \(\beta>1\): \(H(1,2,3)^\top=(1,1,1)^\top/\beta\). Indeed shifting \(u_j\mapsto u_j+jh\) dilates \(x\) by \(e^{h/\beta}\), so all quotas multiply by \(e^{h/\beta}\); differentiation proves the identity. The pooled weighted variance is \(6/\beta\). It does not determine the remaining tangent covariance.

## The sequential lower endpoint

Put \(\delta=\beta-1\). As \(\delta\downarrow0\), \(c_1/\delta\to1\). The higher coefficients tend to the unique two-quota solution with odds \(1,C_*x^{-2},A_*x^{-3}\), with no \(x^{-1}\) term. The \(P_2\,dx,P_3\,dx\) laws converge in \(L^1\) to those reduced laws, whereas under \(P_1\,dx\), \(\delta\log x\) tends to a unit exponential.

For a proof set \(c_1=\delta v\). For \(x\ge1\), subtract \(x^{-\beta}\) from the integral of \(x^{-\beta}/(1+\sum c_jx^{-j\beta})\). Its remainder \(R\), including the integral on \(x<1\), is smooth locally around \((\delta,c_1,C,A)=(0,0,C_*,A_*)\); uniform domination at infinity follows from \(O(x^{-2\beta})\) with logarithms for derivatives, and at zero from the positive \(A\)-term. A small signed extension of \(c_1\) still leaves the denominator positive, by domination of \(x^{-\beta}\) by \(1+x^{-3\beta}\). The first quota is exactly \(v+\delta v R\) for \(\delta>0\); the other two extend smoothly across zero. The Jacobian in \((v,\log C,\log A)\) at zero is block diagonal with first entry one and the positive definite two-quota Hessian. The implicit function theorem and global uniqueness finish convergence. For any \(t>0\), the tail beyond \(e^{t/\delta}\) is \(c_1 e^{-t}/\delta+o(1)\) by the same subtraction. This proves the exponential limit; it is not a joint prime-scale crossover. In particular it does not supersede [Riemann's nonuniform arithmetic endpoint](https://github.com/eliottcassidy2000/math/blob/3a1f34b68dd36aca99995248cfae1117797c2f11/05-knowledge/results/riemann_mixed_prime_tail_hybrid_broad_critical_interface_20261211.md).

The general mechanism is: retain the vacancy vertex, differentiate the whole log-integral to recover the marked-state response, and only then take the dilation projection or discard an escaping state. No four-state arithmetic input, local limit for actual primes, or absolute-shtuka identification is asserted here.
