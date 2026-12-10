# Fourth and fifth logarithmic terms at the MRB random-phase zero edge

2026-12-10 · Lagrange. For the limiting random-phase MRB field of any nonzero periodic mean-zero twist, let \(r=v_*\) be the right edge, \(m\) the number of active Fourier residues, and \(D=m/(2\pi r^2)\). Write \(L=\log(1/\delta)\) and let \(Z(\delta)\) be the expected count per unit imaginary length in the last strip. Then
\[
 \log Z(\delta)
 =-\frac D6 L^3-\frac D4 L^2\log L+C L^2
   -\frac D8 L(\log L)^2+O(L\log L).
\]
The section at the end sharpens the error to \(O(L)\) and identifies the \(L\log L\) term. Here \(C\) is the coefficient in the [concurrent three-term expansion](gauss_mrb_edge_ellipsoid_two_corrections_20261210.md), reproduced below. The fourth coefficient is the square of the mismatch between the power of the saddle amplitude and the power in the optimal tilt. It applies to the time mixture and also at fixed \(x>0\) in its rescaled strip \(\sqrt{x}\,\delta\). It is not a zero statement about the original deterministic deformation.

## One-dimensional Laplace transform for the common deficit budget

Use the notation of the [zero-edge construction](weil_mrb_random_phase_zero_edge_20261210.md), and put \(v=r-\delta\), \(\varepsilon=B(v)-1\), \(\kappa=-B'(r)>0\). Thus \(\varepsilon=\kappa\delta(1+O(\delta))\). For independent angles \(\theta_j\), define the deficit in one fixed direction
\[
 W_v=\sum_{j\ge1}r_j(v)(1-\cos\theta_j).
\]
Set \(\nu=3/2\), \(y_j=v\lambda_j\), and \(k_j(v)=\gamma_j(v)+\nu\log v\), where \(\gamma_j(v)=\log(\sqrt\pi|\widehat b_j|/b_0)+v\lambda_0\) is constant on each active residue. Then exactly
\[
 \log r_j(v)=k_j(v)-y_j-\nu\log y_j.
\]
In the \(y\)-variable each active residue has counting function \(y^2/(2\pi v^2)+O(1)\), since the progression is in \(\lambda_j^2\).

Let \(t=e^H\) and \(\Psi_v(H)=\log\mathbb E e^{-tW_v}\). The single-angle Laplace factor is
\[
 F(u)=\frac1{2\pi}\int_{-\pi}^{\pi}e^{-u(1-\cos\theta)}\,d\theta .
\]
For \(u\ge1\), \(\log F(u)=-\tfrac12\log(2\pi u)+O(1/u)\), and the tilted mean of \(u(1-\cos\theta)\) is \(\tfrac12+O(1/u)\), with bounded tilted second moment. For \(u\le1\) the respective bounds are \(O(u), O(u), O(u^2)\). These estimates follow by the substitution \(\theta=s/\sqrt u\), the expansion \(1-\cos\theta=\theta^2/2+O(\theta^4)\), and a Gaussian bound on the remainder outside a small arc. Counting the \(O(H\log H)\) transition terms with \(|\log(t r_j)|\le 3\log H\), and integrating the exponentially small tail against the quadratic counting function, gives
\[
 \Psi_v(H)=-\tfrac12\sum_j(H+\log r_j(v))_+
            -\tfrac12\log(2\pi)D_v H^2+O(H\log H),\qquad
 D_v=m/(2\pi v^2).
\]
The same decomposition under the tilted probability measure gives
\[
 t\,\mathbb E_t W_v=\tfrac12D_v H^2+O(H\log H),\qquad
 t^2\operatorname{Var}_t W_v=O(H^2).
\]
The estimates are uniform for \(v\) near \(r\). For example on the small-\(u\) side the sum of \(u\), or of \(u^2\), is \(O(H)\) from the quadratic counting function and exponential decay past its root. All estimates apply to the infinite series by monotone convergence for nonnegative deficits and by the summable first and second moments under the tilt.

## The moving cutoff supplies the missing term

In one residue, write \(k=k_j(v)\), and let \(U+\nu\log U=H+k\). The positive-part sum can be replaced, with error \(O(H)\), by the integral against its counting density \(2y/(2\pi v^2)\). Indeed the counting-function discrepancy is bounded and the integrand has total variation \(O(H)\) above a fixed positive starting point. The omitted initial interval of the integral costs \(O(H)\) as well. The integral is exactly
\[
 \frac1{2\pi v^2}
 \left(\frac{U^3}{3}+\frac{\nu U^2}{2}\right).
\]
Now \(U=H-\nu\log H+k+O(\log H/H)\). Keeping the square of this logarithmic shift in \(U^3\) gives, after summing the residues,
\[
 \Psi_v(H)=
 -\frac{D_v}{6}H^3+\frac{D_v\nu}{2}H^2\log H
 -\frac{D_v}{2}(\overline k(v)+\nu/2+\log(2\pi))H^2
 -\frac{D_v\nu^2}{2}H(\log H)^2+O(H\log H).
\]
Replacing \(v\) by \(r\) in the coefficients costs \(O(\delta H^3)\), negligible at the saddle below.

For the upper small-deviation bound use exponential Markov at \(H_0=L+2\log L+\log(D/(2\kappa))\). For the lower bound choose \(t=e^H\) so that \(\mathbb E_t W_v=\varepsilon(1-c/L)\) with a sufficiently large fixed \(c>0\). The tilted mean decreases continuously to zero, so such a \(t\) exists; the mean estimate gives \(H=H_0+O(\log L/L)\). The variance bound shows that the interval \([\varepsilon(1-2c/L),\varepsilon]\) has tilted probability bounded below by a positive constant. Undoing the tilt costs at most \(O(t\varepsilon/L)=O(L)\) in the logarithm relative to \(\Psi_v(H)+t\varepsilon\). In this expression replacing \(H\) by \(H_0\) costs \(O(L\log L)\) at most: the first-order change \(-D L^2(H-H_0)/2\) from the cubic term cancels the first-order change from \(t\varepsilon\), and the remaining shift terms are \(O(L\log L)\). This yields matching bounds through \(L(\log L)^2\), also if the threshold is changed by a relative \(O(1/L)\).

Substitution of \(H_0\) into the expression leaves the fourth coefficient
\[
 D(-2+2\nu-\nu^2/2)=-D(2-\nu)^2/2=-D/8 .
\]
The three contributions come respectively from \(H^3\), \(H^2\log H\), and the shift of the active endpoint in the positive-part sum. The \(L^2\) term is
\[
 C=\frac D2\bigl(1-\nu/2-\overline k(r)+\log(\kappa/(\pi D))\bigr),
\]
equal to the previously obtained constant. Dropping the \(H(\log H)^2\) term from the moving endpoint would lose the square in the new coefficient.

## Transfer the precision to zeros

For the modulus event round the direction of the resultant to a mesh of spacing \(\sqrt{\delta}/L\). This adds only \(O(\delta/L^2)\) to the fixed-direction deficit and costs \(O(L)\) in its log probability. For the matching lower bound take fixed direction zero and impose threshold \(\varepsilon(1-1/L)\), which gives \(|Z|\ge1+\varepsilon/L\). Passing to the Jensen correction \(\mathbb E\log^+|Z|\) costs at most \(O(L+\log L)\) in the logarithm by these upper and lower comparisons.

The time mixture may be restricted below to \(x\in[1-c'\delta/L,1]\), and the effective width then changes by a factor \(1+O(1/L)\). The interval costs \(O(L+\log L)\), and the width change shifts the expansion by \(O(L)\). Finally apply the convex secant squeeze for the Jensen curvature using the auxiliary width \(\delta+\delta/L\) for the upper bound, and \(\delta\) for the lower bound. Its log cost is again \(O(L+\log L)\). None of these steps disturbs the \(L(\log L)^2\) term or the stated \(O(L\log L)\) error.

## One more term: the exact \(L\log L\) coefficient

The error can be reduced to \(O(L)\) by summing the Laplace transition **one unit band at a time**, not treating the whole \(O(\log H)\) window as a single error. With \(h=\log(D/(2\kappa))\), the resulting full expansion is
\[
 \log Z(\delta)=
 -\frac D6L^3-\frac D4L^2\log L+C L^2-\frac D8 L(\log L)^2
 -\frac D2\bigl(\overline k(r)+\log(\pi D/\kappa)\bigr)L\log L
 +O(L).
\]

In detail, put \(z_j=H+k_j-y_j-\nu\log y_j\). The difference between \(\log F(e^{z_j})\) and \(-\tfrac12(z_j)_+-\tfrac12\log(2\pi)\mathbf1_{z_j>0}\) is \(O(e^{-|z_j|})\), by the large- and small-argument estimates above. Every unit band with \(|z_j|\in[n,n+1)\) contains \(O(H+n+1)\) indices: the inverse of \(y+\nu\log y\) has slope at most one, and the quadratic counting function bounds the number in a unit interval. Thus the total error is \(O(H)\). The same summation works for the derivative proxy \(t\mathbb E_t W_v\), using the error relative to \(\tfrac12\mathbf1_{z_j>0}\).

At a given active residue write \(A=k-\nu\log H\). The root is \(U=H+A-\nu A/H+O((\log H)^2/H^2)\). At the needed precision the exact combination for the log transform is \(U^3/3+(\nu/2+\log(2\pi))U^2\); the first two terms here came from integrating the positive part, and the last from the active count (\(O(1)\) count discrepancy). In this combination the \(H A\) terms with coefficient \(\nu\) cancel:
\[
 \frac{U^3}{3}+\frac{\nu U^2}{2}+\log(2\pi)U^2
 =\frac{H^3}{3}+H^2(A+\nu/2+\log(2\pi))
   +H(A^2+2\log(2\pi)A)+O((\log H)^3).
\]
Thus the finer log Laplace transform gains
\(D\nu(\overline k(r)+\log(2\pi))H\log H\) beyond the previous terms, with remainder \(O(H)\). The saddle can still use \(H_0=L+2\log L+h\): the actual tilt changes it by \(O(\log L/L)\), with cancellation of the joint first-order term as above and only \(O((\log L)^2)\) additional cost. The contributions to the \(L\log L\) coefficient divided by \(D\), in the order \(H^3,\ H^2\log H,\ H^2\), and the newly retained \(H\log H\) term, are
\[
 -2h,\quad \nu(h+1),\quad
 -2(\overline k(r)+\nu/2+\log(2\pi)),\quad
 \nu(\overline k(r)+\log(2\pi)).
\]
Their sum is \((\nu-2)(h+\overline k(r)+\log(2\pi))\), giving the displayed coefficient. All mesh, tilting probability, Jensen, mixture, and secant transfers already cost \(O(L)\) in the logarithm. In the uniform mixture one can alternatively use the exact inverse-Jensen calculation of the mixed count; no additional asymptotic assumption on the original deterministic function is needed.
