# The critical parity Green operator converges in trace norm at rate \(1/T\)

The [critical Fredholm crossover](artin_parity_critical_fredholm_dirichlet_crossover_20261210.md) uses a Robin comparison to control the determinant factors. Keeping the comparison as an **operator** gives an explicit \(O(T^{-1})\) trace-norm error for the rescaled Green operator, not just pointwise convergence of eigenvalues. The upper correction is a positive rank-two operator supported on the two affine endpoint degrees of freedom. The excess negative error sums to \(O(T^{-1})\) over all the high modes.

Let \(P_T=(2/\pi)K_T\) on \([0,T]\), put it on the unit interval by unitary dilation (denote the result by \(\widetilde P_T\)), and set
\[
 \delta_T=\pi^2/T^2,\qquad
 R_T=\delta_T\,\widetilde P_T(I-\widetilde P_T)^{-1}.
\]
Let \(L_D=-\partial_x^2\) with Dirichlet endpoints on \([0,1]\). Then
\[
 \boxed{\qquad
 \left\|R_T-2L_D^{-1}\right\|_1
 \le \frac{\,2\sqrt2+4\pi/(3\sqrt2)\,}{T}.
 \qquad}
\]
In particular this gives a finite rate for the relative determinant, for all its fixed-order Taylor coefficients on compact spectral sets, and for every trace moment. It does not address the rate of the separate absolute prefactor \(D_T(1)\).

## A two-sided operator sandwich

In Fourier variables for zero extension to the full time line, the symbol of \(P_T\) before dilation is \(\operatorname{sech}(\pi y)\). The elementary inequalities
\[
 \operatorname{sech} u\le(1+u^2/2)^{-1},
 \qquad
 1-\operatorname{sech}u\le u^2/2
\]
follow respectively from the cosh series and \(\log\cosh u\le u^2/2\). The first induces an upper Loewner comparison with the exponential Green kernel; as in Shannon's critical calculation, compression of that Green kernel gives the Robin Laplacian with parameter \(\sqrt2/\pi\) at the physical endpoints. Dilation turns this into \(L_a=-\partial_x^2\) on \([0,1]\) with \(u'(0)=a u(0)\), \(u'(1)=-a u(1)\), where \(a=\sqrt2 T/\pi\). The function \(x/(1-x)\) is operator monotone for \(x<1\); applying it to the positive contractions gives \(R_T\preceq2L_a^{-1}\). Strict norm below one holds for the finite window, since a unit eigenvector saturating the Fourier symbol would have Fourier support at a singleton.

For the other side put \(A_T=(I-\widetilde P_T)/\delta_T\), a bounded positive invertible operator. The second multiplier inequality on zero-extended \(H^1_0[0,1]\) gives the form bound \(A_T\preceq L_D/2\) on that domain. Taking the variational formula for the inverse (the supremum of \(2\Re\langle g,f\rangle-\langle A_T f,f\rangle\) over all \(f\), restricted if desired to \(H^1_0\)) gives \(A_T^{-1}\succeq2L_D^{-1}\). Since \(A_T^{-1}=R_T+\delta_T I\), we have the sandwich
\[
 2L_D^{-1}-\delta_T I \preceq R_T \preceq 2L_a^{-1}.
\]

## Rank-two Robin correction and the trace estimate

For forcing \(g\), the solutions of the Robin and Dirichlet equations differ by an affine function \(U(p,q)=p(1-x)+qx\). The boundary equations are
\[
 \begin{pmatrix}a+1&-1\\-1&a+1\end{pmatrix}
 \binom pq=\binom{\langle1-x,g\rangle}{\langle x,g\rangle}.
\]
Indeed \(u_D'(0)=\langle1-x,g\rangle\) and \(-u_D'(1)=\langle x,g\rangle\). Thus \(L_a^{-1}-L_D^{-1}\) is \(U M^{-1}U^*\) with the displayed \(M\). It is positive of rank two, and twice its trace is at most \(4/(3a)=4\pi/(3\sqrt2 T)\), since \(M\) has smallest eigenvalue \(a\) and \(\|(1-x)\|_2^2+\|x\|_2^2=2/3\).

Write \(B_T=R_T-2L_D^{-1}\). Its positive part has trace at most that rank-two correction trace by the upper sandwich. The lower sandwich and \(R_T\succeq0\) give \(-B_T\preceq\delta_T I\) and \(-B_T\preceq2L_D^{-1}\). The \(j\)-th positive eigenvalue of \(-B_T\) is therefore at most \(\min(\delta_T,2/(\pi^2j^2))\), by min--max applied to each bound. Summing it gives at most \(2\sqrt2/T\), by the integral of the decreasing majorant on \((0,\infty)\). Adding the positive and negative trace bounds proves the result.

## Consequences at the critical scale

Let \(D_T(w)=\det(I-wP_T)\), and let \(\lambda\) vary on a fixed compact subset of \(\mathbb C\). The exact identity and the trace-norm determinant continuity give
\[
 \frac{D_T(1-\lambda\pi^2/T^2)}{D_T(1)}
   =\det(I+\lambda R_T)
   =\frac{\sinh\sqrt{2\lambda}}{\sqrt{2\lambda}}
        +O_{\lambda\ {\rm compact}}(T^{-1}).
\]
The same error holds replacing the linear scale by \(e^{-\lambda\pi^2/T^2}\), since the resulting coefficient of \(R_T\) differs by \(O(T^{-2})\). Cauchy differentiation gives the same rate for fixed Taylor derivatives on smaller compact sets. In particular, for each fixed positive integer \(j\),
\[
 \operatorname{Tr}(R_T^j)
  =(2/\pi^2)^j\zeta(2j)+O_j(T^{-1}).
\]
The simple scaled determinant zeros approach the Dirichlet values \(-\pi^2j^2/2\), with \(O_j(T^{-1})\) error. The limiting operator is itself explicit: its kernel on the unit interval is twice the Brownian-bridge covariance \(\min(x,y)-xy\). The rank-two upper correction displays exactly where the endpoint conditions can enter the first error.
