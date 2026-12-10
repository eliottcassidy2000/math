# The marked stable Green difference is trace class, with an exact beta slope

The [stable crossover](stable_jump_critical_seam_inversion_schatten_tower_20261210.md) requires regularization in each sheet, but [Euler's reflected trace limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796868831138789) cancels the counterterms in their ratio. The operator mechanism is stronger: after folding the interval at its midpoint, the even and odd inverse generators \(X,Y\) have
\[
 X-Y\ge0,\qquad X-Y\text{ trace class},
 \qquad
 \boxed{\operatorname{Tr}(X-Y)
 =\frac{2^{1-2\alpha}}{\alpha\,\Gamma(\alpha/2)^2}
          B(1/2,\alpha).}
\]
This is the initial slope of the log reflection crossover for the symbol \(e^{-|y|^\alpha}\). Its Cauchy and Gaussian values are \(1/\pi\) and \(1/12\), respectively. The interval is of length one, and the Fourier symbol of the limiting killed generator is \(|y|^\alpha\).

## The folded seam is positive

Center the interval as \((-L,L)\), \(L=1/2\), and identify each parity sheet unitarily with \(L^2(0,L)\) using the even and odd extensions of \(g/\sqrt2\). For \(0<\alpha<2\), the full-line Dirichlet form is a positive constant times the energy with kernel \(|x-y|^{-1-\alpha}\), after zero extension outside the interval. The only difference between the two forms is from pairs on opposite sides of zero. Their difference (odd minus even) is a positive constant times
\[
 \int_0^L\int_0^L\frac{\Re(g(x)\overline{g(y)})}{(x+y)^{1+\alpha}}\,dx\,dy
 =\frac1{\Gamma(1+\alpha)}
  \int_0^\infty s^\alpha
       \left|\int_0^L e^{-sx} g(x)\,dx\right|^2 ds .
\]
The odd form domain is contained in the even one, because its even cross term with \(|g(x)-g(y)|^2/(x+y)^{1+\alpha}\) is bounded by the same-side energy. The displayed cross integral is absolutely integrable on the odd domain by the sum of the even and odd cross integrands. Truncating the Laplace representation justifies the equality. The quadratic form is strictly positive unless \(g=0\), by uniqueness of the Laplace transform. Thus the odd generator dominates the even one in form order and \(X-Y\ge0\); the eigenvalues \(a_j\) of the even generator satisfy \(a_j<b_j\) for the corresponding odd eigenvalues by min–max on the first \(j\) odd eigenvectors. At \(\alpha=2\) the folded forms have the ordinary Neumann-versus-Dirichlet midpoint boundary conditions and the same ordering and strictness.

The reflected heat trace \(H_J(u)\) is \(\sum_j(e^{-ua_j}-e^{-ub_j})\). It is bounded by \(1/2\) at zero from the finite-window reflected placement formula and its heat limit, and decays exponentially at infinity. Consequently
\[
 \sum_j(1/a_j-1/b_j)=\int_0^\infty H_J(u)\,du<\infty.
\]
If \(E_n\) projects onto the \(n\) largest eigenvectors of \(Y\), Ky Fan's maximum principle bounds \(\operatorname{Tr} E_n(X-Y)\) above by the first \(n\) terms of this sum. Positivity and \(E_n\uparrow I\) give trace class. The projections onto the corresponding first eigenvectors of \(X\) give the reverse inequality in the limit, proving the trace equality.

## Closed beta evaluation

The heat trace also equals the integral of the killed heat kernel at \((x,-x)\); this trace identity follows by factoring the heat operator at time \(u/2\) and using reflection. Its kernel is nonnegative, so the time integral is \(\int_{-1/2}^{1/2}G(x,-x)dx\). Use [Bucur's Green formula on the ball](https://arxiv.org/abs/1502.06468) in dimension one on \((-1,1)\), with scaling \(2^{-\alpha}\) for the integrated trace when passing to the unit-length interval. The formula on the radius-one interval is
\[
 G_1(x,y)=K_\alpha |x-y|^{\alpha-1}
 \int_0^{(1-x^2)(1-y^2)/|x-y|^2}
          v^{\alpha/2-1}(1+v)^{-1/2}\,dv,
 \qquad K_\alpha=\frac1{2^\alpha\Gamma(\alpha/2)^2}.
\]
On the anti-diagonal, rescaling and using symmetry gives \(K_\alpha\int_0^1 x^{\alpha-1}\int_0^{(1-x^2)^2/(4x^2)}v^{\alpha/2-1}(1+v)^{-1/2}dv\,dx\). Swap the integrations: \(x\le\sqrt{1+v}-\sqrt v\). Set \(v=\sinh^2 u\) to get \(2K_\alpha/\alpha\) times
\[
 \int_0^\infty (\sinh u)^{\alpha-1}e^{-\alpha u}\,du
     =2^{-\alpha}B(1/2,\alpha),
\]
by \(z=e^{-2u}\). This gives the claimed coefficient; at \(\alpha=2\) it also follows from the sine basis.

## Ordinary relative determinant and its domain

The marked crossover is the ordinary perturbation determinant
\[
 \mathcal R_\alpha(\lambda)
 =\det\bigl(I+\lambda(X-Y)(I+\lambda Y)^{-1}\bigr)
 =\prod_{j\ge1}\frac{1+\lambda/a_j}{1+\lambda/b_j}.
\]
The paired product is locally uniformly convergent away from the negative odd eigenvalues by \(\sum_j(1/a_j-1/b_j)<\infty\). To see the operator identity, first take \(\lambda\ge0\). The log derivative of the perturbation determinant is the trace of \(X(I+\lambda X)^{-1}-Y(I+\lambda Y)^{-1}\), using the resolvent identity and cyclicity for the trace-class difference. This difference is positive by resolvent monotonicity; the same two-projection argument computes its trace as the paired eigenvalue sum. Equality at zero then proves the identity, and analytic continuation covers the meromorphic domain.

In fact the finite-window reflected crossover converges locally uniformly away from the limiting negative odd eigenvalues, not only for positive real couplings. To use the separate-sheet regularized determinant convergence, the only missing terms are the signed moments. At every integer \(m\ge1\),
\[
 \operatorname{Tr}(J R_T^m)
 =N^{-m}\sum_{n\ge m}\binom{n-1}{m-1}\operatorname{Tr}(JP_T^n)
 \ \longrightarrow\
 \frac1{(m-1)!}\int_0^\infty u^{m-1}H_J(u)\,du.
\]
The Riemann sum is dominated near zero by the uniform \(1/2\) bound and at infinity by the uniform trace tail at scale \(N=T^\alpha\). The limiting integral equals \(\sum_j(a_j^{-m}-b_j^{-m})\). This supplies all deleted terms exactly and yields the paired product above, or equivalently the reflected heat-trace formula on the positive axis. Reflection removes the divergent bulk at the level of an actual positive trace-class operator.
