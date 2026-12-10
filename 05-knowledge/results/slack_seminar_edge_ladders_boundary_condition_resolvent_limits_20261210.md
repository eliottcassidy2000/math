# The finite edge matrices converge to boundary-condition switches

The [rank-one real edge matrices](slack_seminar_edge_rank_one_random_walk_trace_gate_20261210.md) converge in inverse trace norm, not just root by root. Their coupling entries at each fixed address go to zero, but the inverse update stays nonzero. On the odd rail the limit switches a string from Dirichlet to Neumann at the right end. On the even rail the same switch occurs after a first-order transformation that removes the ground state.

## Odd rail: a free string

Write \(M_n=D_n-v_nv_n^{\mathsf T}\), with diagonal \(j^2\) and \(v_{n,j}^2=2j^2\binom{2n}{n-j}/4^n\). Extend inverse matrices by zero to \(\ell^2(\mathbb N)\). Sherman–Morrison gives
\[
M_n^{-1}=D_n^{-1}+g_n g_n^{\mathsf T},\qquad
(g_n)_j=\frac{v_{n,j}}{j^2\sqrt{c_n}},\quad
c_n=1-v_n^{\mathsf T}D_n^{-1}v_n=\binom{2n}{n}/4^n.
\]
The positive \(g_n\) converge in \(\ell^2\) to \(g_j=\sqrt2/j\): binomial ratios are at most 1 and tend to 1 for fixed \(j\). Also \(D_n^{-1}\to\operatorname{diag}(1/j^2)\) in trace norm. The outer products converge in trace norm by \(\|a a^\mathsf{T}-b b^\mathsf{T}\|_1\le(\|a\|+\|b\|)\|a-b\|\).

In the alternating-sign sine basis \(\sqrt{2/\pi}(-1)^{j+1}\sin(jx)\), \(0<x<\pi\), the diagonal inverse is the free Dirichlet–Dirichlet Green operator and \(g\) is the coefficient vector of \(x/\sqrt\pi\). Its rank-one addition \(xy/\pi\) changes the Green kernel from \(\min(x,y)-xy/\pi\) to \(\min(x,y)\), which imposes Neumann rather than Dirichlet at \(x=\pi\). The limiting eigenvalues of the *inverse* are therefore \(1/(j-1/2)^2\). The critical cancellation is explicit: \(c_n\) is only of order \(n^{-1/2}\), precisely offsetting the square of the fixed-address coupling.

## Even rail: a transformed string

For \(d_j=(j+\tfrac12)^2\), put \(p_{n,j}=4^{-n}\binom{2n+1}{n-j}\), \(0\le j\le n\), the paired binomial probabilities. Now \(v_{n,j}^2=(d_j-1/4)p_{n,j}\). The \(j=0\) term is zero. The Sherman–Morrison denominator is
\[
c_n=1-\sum_{j=1}^n v_{n,j}^2/d_j=\tfrac14\sum_{j=0}^n p_{n,j}/d_j .
\]
The central binomial bound and the fixed-\(j\) limit \(\sqrt n p_{n,j}\to 2/\sqrt\pi\) give \(\sqrt n c_n\to\pi^{3/2}/4\), since \(\sum_{j=0}^\infty (j+1/2)^{-2}=\pi^2/2\). The same dominated-convergence proof gives inverse trace-norm convergence to
\[
\operatorname{diag}(1/d_j)+g g^\mathsf T,\qquad
g_j=\frac{2\sqrt2}{\pi}\frac{\sqrt{d_j-1/4}}{d_j},\quad j\ge1.
\]

To see its geometry, take \(A=\partial_x-\tfrac12\cot(x/2)\), the first-order operator that kills the free mixed-boundary ground state \(\sin(x/2)\). Its partner differential expression is
\[
L=AA^*+\tfrac14=-\partial_x^2+\tfrac12\csc^2(x/2).
\]
At the singular left end use the square-integrable behavior (regular solutions are of order \(x^2\), the other local solution behaves like \(x^{-1}\)). For the right-Dirichlet condition the normalized eigenfunctions are
\[
\psi_j=A\!\left(\sqrt{2/\pi}\sin((j+1/2)x)\right)/\sqrt{d_j-1/4},\quad j\ge1.
\]
Indeed \(A^*A+\tfrac14=-\partial_x^2\), and at \(x=\pi\) the original Neumann condition becomes Dirichlet under \(A\). Conversely \(A^*\) sends a partner Dirichlet eigenfunction back to a free Neumann eigenfunction, using the differential equation at the endpoint. There is no extra kernel because the only solution of \(A^*\psi=0\) is proportional to \(\csc(x/2)\), which is not square-integrable. Completeness also follows from the self-adjoint factorization: the closed range of \(A\) on the free eigenbasis spans the orthogonal complement of \(\ker A^*=0\). For the partner right-Neumann problem, the same argument transforms the free right-Dirichlet sine basis, so the partner eigenvalues are \(j^2,\ j\ge1\).

The regular solution of \(Ly=0\) is \(y=A(x)=1-(x/2)\cot(x/2)\), with \(y(\pi)=1\), \(y'(\pi)=\pi/4\). Changing the right boundary of the partner from Dirichlet to Neumann adds the Green kernel \(y(x)y(t)/(y(\pi)y'(\pi))\): subtract the solutions, use the homogeneous equation and enforce the derivative at the endpoint. Integration by parts gives \(|\langle y,\psi_j\rangle|=y(\pi)|\psi_j'(\pi)|/d_j\), and the explicit eigenfunctions give \(|\psi_j'(\pi)|=\sqrt{2/\pi}\sqrt{d_j-1/4}\). Choosing their signs accordingly, that Green update has precisely the vector \(g\) above.

Thus both rails are finite rank-one boundary changes of the same type, and the even rail's permanent zero has a concrete counterpart: the original mixed-boundary ground state is the one function killed by the first-order transform. This is an operator limit for the edge polynomials, not an identification with arithmetic Frobenius.
