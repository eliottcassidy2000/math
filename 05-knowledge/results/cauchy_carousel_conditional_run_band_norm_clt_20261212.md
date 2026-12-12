# A finer Gaussian law inside one adjacent-square norm band

2026-12-12. The leading random norm fluctuation [counts erased runs](cauchy_carousel_random_adjacent_square_mask_norm_clt_20261212.md). [Lagrange's norm–rank law](lagrange_random_square_mask_joint_rank_and_norm_clt_20261212.md) retains additional arithmetic variation at fixed run count. The real norm itself retains smaller Gaussian variation too: after fixing the run-count band, its first varying transfer coefficient reads the numbers of deleted runs of lengths one and two.

Fix \(m\) projective slots, \(h\) erased adjacent comparisons, and exactly \(j\) erased runs, uniformly over such cyclic masks. Suppose \(h/m\to\rho\in(0,1)\) and \(j/m\to\gamma\in(0,\min(\rho,1-\rho))\). Put \(\eta=\gamma/\rho\). Let \(L\) be a positive geometric variable with \(\Pr(L=s)=\eta(1-\eta)^{s-1}\), and let \(Y=80\,1_{\{L=1\}}+10\,1_{\{L=2\}}\). The correct conditional variance is
\[
\sigma_\eta^2=\operatorname{Var}Y-
 \frac{\operatorname{Cov}(Y,L)^2}{\operatorname{Var}L}>0 .
\]
There is a deterministic band center \(\Lambda_*\), given below, such that the unnormalized real norm satisfies
\[
m^{7/2}(\Lambda-\Lambda_*)\Longrightarrow
 {\cal N}\!\left(0,\frac{\pi^6}{400}\,\gamma\,\sigma_\eta^2\right).
\]
Thus the width inside an interior band is of order \(m^{-7/2}\) under typical sampling, even though the unconditioned width is \(m^{-3/2}\).

## The fifth phase coefficient

Set \(r=m-h\), \(N_1=r-j\), and \(a=\pi/2\). The [transfer phase](lagrange_discrete_square_mask_largest_norm_placement_20261212.md) reads
\[
\Phi(u)=mu-C_3u^3/3+C_5u^5/5+O(mu^7),\qquad
C_3=13m-18r+6N_1,\quad
C_5=201m-450r+250N_1+80N_2+10N_3 .
\]
Here \(N_2,N_3\) count erased runs of lengths one and two, respectively. \(C_3\) is constant in the band. Use \(\eta_m=j/h\), let \(Y_m\) be the corresponding geometric score, and set \(\bar C_5=201m-450r+250N_1+j\mathbb EY_m\). Define \(\Lambda_*=2/u_*\), where \(u_*\) is the first root near \(a/m\) of \(mu_*-C_3u_*^3/3+\bar C_5u_*^5/5=a\). The exact norm is similarly \(2/u\) at phase \(a\). All these roots lie at \(a/m+O(m^{-3})\), and the phase derivative there is \(m+O(m^{-1})\). Subtract the root equations and use \(C_5-\bar C_5=O(m)\) to obtain uniformly in the band
\[
\Lambda-\Lambda_*=\frac{\pi^3}{20m^4}(C_5-\bar C_5)+O(m^{-5}).
\]
For example the direct phase remainder \(O(mu^7)\) costs only \(O(m^{-5})\) after solving the root and taking \(2/u\).

## Conditional composition Gaussian

Mark a uniformly random erased run start; this adds the same factor \(j\) to every mask. Its ordered erased run lengths are a uniform positive composition of \(h\) into \(j\) parts (the retained composition and cyclic start give a constant multiplicity). Equivalently take independent positive geometric \(L_i\) with parameter \(\eta_m\), conditioned on \(\sum L_i=h\), their mean sum. In that model \(C_5-\bar C_5=\sum_i(Y_i-\mathbb E Y_m)\).

To verify the conditional limit, Fourier-invert the lattice event in \(\sum_i (L_i-\mathbb EL_i)\). For the conditional characteristic function of the score divided by \(\sqrt j\), the numerator is proportional to
\[
\int_{-\pi}^{\pi}
  \bigl[\mathbb E e^{i\theta(L-\mathbb EL)+it(Y-\mathbb EY)/\sqrt j}\bigr]^j\,d\theta ,
\]
and the denominator is its value at \(t=0\). Away from zero the span-one geometric law gives a fixed contraction uniformly as \(\eta_m\to\eta\), unchanged by the vanishing score perturbation. Near zero, the Taylor bound gives \(O_t(e^{-c j\theta^2})\) for the powered integrand (absorb the mixed term by a quadratic inequality), using the uniformly bounded third moments and \(\operatorname{Var}L>0\). Under \(\theta=v/\sqrt j\) the limit is the exponential of minus half the covariance quadratic in \(v,t\). Integrating out \(v\) and dividing by the denominator gives the Gaussian characteristic function of variance \(\sigma_\eta^2\). It is strictly positive because the bounded nonconstant score \(Y\) is not affine in the unbounded \(L\). Finally \(j/m\to\gamma\) in the phase formula, giving the claimed normalization and variance.

This remains an adjacent-square mask result, not a fluctuation law for random tournaments. It uses the same archived seam and residual methods: fixing the cubic read does not erase the distinct fifth-order marks.

## Joint refined norm and rank at a fixed band

Replace \(Y\) in the conditional Fourier argument by \((Y,I)\), where \(I=1_{\{L\equiv1\bmod3\}}\). The limiting covariance matrix is exactly
\[
\operatorname{Cov}((Y,I))-
 \frac{\operatorname{Cov}((Y,I),L)\operatorname{Cov}(L,(Y,I))}
      {\operatorname{Var}L}.
\]
Up to bounded parity rounding, the ordinary rank is \(m-\sum I_i\). Thus the conditional rank and the **refined** norm are correlated even though the leading norm has been fixed by conditioning. At \(\eta=1/2\), the two conditional variances in score units are \(2475/4\), \(460/2401\), and their conditional covariance is \(450/49\). The rank sign reversal yields correlation \(-30/\sqrt{1265}\approx-0.8435\), distinct from the unconditioned leading-norm correlation. These numbers follow from geometric sums, using \(\operatorname{Cov}(Y,L)=-40\) and \(\operatorname{Cov}(I,L)=-16/49\) at this parameter.
