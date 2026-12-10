# Every contact order has its own near-critical giant coefficient

The [critical slope formula](harmonic_giant_pairwise_blind_spot_critical_slope_20261210.md) uses a three-contact contraction in addition to the pair spectrum. This is the first member of a strict hierarchy: even equality of *all* contact projections through any given size does not determine the next giant coefficient. Alternating binomial contact trades make the discrepancy explicit with nonnegative rates.

## General comparison of the analytic branches

Use the bounded symmetric finite-arity branching model of the [clustered-graph theorem](https://arxiv.org/abs/0807.2040), with survival equation \(\rho=1-\exp(-cU(\rho))\) and \(U\) the incident hyperedge response. Write \(U=\sum_{j\ge1}U_j\) as a polynomial in the bounded function \(\rho\), where \(U_j\) is its signed homogeneous term of order \(j\). This is precisely the rooted \((j+1)\)-slot factorial contact projection, with the inclusion--exclusion sign and factorial normalization. A comparison of the full projections implies equality of these maps, not just equality of a particular eigenfunction contraction.

Let \(A,B\) be two such models with equal \(U_1,\ldots,U_{m-1}\), \(m\ge3\), the same irreducible simple Perron pair \(T\psi=\psi/c_*\), \(\|\psi\|_2=1\), and the common slope denominator \(D\) in the previous result. Put \(\Delta_m=U_m^A-U_m^B\) and \(c=c_*(1+\epsilon)\). Then, in \(L^\infty\),
\[
 \rho_A-\rho_B
  = \frac{c_*\langle\psi,\Delta_m(\psi)\rangle}{D^m}\,
      \epsilon^{m-1}\psi + O(\epsilon^m).
\]
Thus projections through contact size \(m\) determine the giant expansion through \(\epsilon^{m-2}\); the size-\((m+1)\) projection is needed in general even for the integrated giant mass. Its first possible effect there only uses the displayed Perron contraction.

### Proof by reducing to one analytic equation

Write \(\rho=b\psi+w\), \(w\perp\psi\). The complementary fixed-point equation uniquely gives an analytic \(w(b,\epsilon)\) near \((0,0)\), with \(w=O(b^2)\). Use the analytic implicit function theorem in \(L^\infty\): the derivative \(I-c_*T\) is invertible on the orthogonal complement in \(L^2\) by the spectral gap, and its inverse acts boundedly on the \(L^\infty\) complement because \(T:L^2\to L^\infty\) is bounded and each solution is its bounded right-hand side plus \(c_*T\) of the solution. The coefficients of \(w\) through \(b^{m-1}\) agree, or equivalently \(w_A-w_B=O(b^m)\) uniformly near \(\epsilon=0\), by recursively substituting the shared operator jets in the complementary equation.

Project the residual \(1-e^{-cU(\rho)}-\rho\) against \(\psi\) and divide by \(b\). The resulting analytic equation is \(F(b,\epsilon)=0\), with \(F(0,\epsilon)=\epsilon\) and \(F_b(0,0)=-D\). The two residuals differ by
\[
 F_A-F_B=c_*\langle\psi,\Delta_m(\psi)\rangle b^{m-1}
        +O\bigl(|\epsilon|\,|b|^{m-1}+|b|^m\bigr).
\]
In this projection the linear term in \(w_A-w_B\) vanishes; its appearance in any higher term is of order at least \(m+1\) before dividing. Solve the scalar equations with \(b=\epsilon/D+O(\epsilon^2)\), and use \(F_b=-D+O(|\epsilon|+|b|)\). The difference in amplitudes has the displayed coefficient. The corresponding difference of complementary terms is \(O(\epsilon^m)\), from their common linear derivative zero in \(b\) and the jet agreement. The positive branches for \(\epsilon>0\) are the survival solutions, using their convergence to zero at threshold and the local uniqueness from this reduction.

## Nonnegative binomial trades realize every level

Use a single homogeneous type of total mass one. For \(j=1,\ldots,m\), take root-contact intensity \(\binom mj\) for an event with \(j\) children, in model \(A\) when \(j\) is odd and model \(B\) when \(j\) is even. These are genuine nonnegative symmetric hyperedge models, with constant kernel of size \(j+1\) equal to \(j!\binom mj\) in its assigned model. Their two offspring response polynomials differ by exactly
\[
 U_A(z)-U_B(z)=
 \sum_{j=1}^m(-1)^{j+1}\binom mj[1-(1-z)^j]=z^m.
\]
All lower projections agree exactly, including as tensors, but the critical giant difference is
\[
 \rho_A-\rho_B=
 \frac{\epsilon^{m-1}}{m\,2^{m-2}((m+1)/4)^m}
 +O(\epsilon^m).
\]
Here \(U'_A(0)=U'_B(0)=m2^{m-2}\), the common coefficient of \(-z^2\) is \(\binom m2 2^{m-3}\), and \(\psi=1\), \(D=(m+1)/4\).

**Smallest beyond the slope.** At \(m=3\), one model has three single-child contacts plus one three-child contact, and the other has three two-child contacts (all rates multiplied by \(c\)). Both see pair intensity 6 and the same triple projection. Their critical slopes agree, but
\[
 \rho_A=\epsilon-\tfrac23\epsilon^2+O(\epsilon^3),\qquad
 \rho_B=\epsilon-\tfrac56\epsilon^2+O(\epsilon^3).
\]
This is an explicit binomial cancellation in which pair and triple observations agree and the missing fourth slot remains mathematically visible in the first curvature term.
