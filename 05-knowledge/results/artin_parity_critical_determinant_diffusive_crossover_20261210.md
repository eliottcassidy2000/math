# Critical parity determinant: Brownian bridges give the prefactor and crossover

Let \(P_T=(2/\pi)K_T\), with kernel \(p(x)=\operatorname{sech}(x/2)/(2\pi)\) on \([0,T]\), and put \(N=T^2/\pi^2\). For every fixed \(\lambda\ge0\),
\[
 \det(I-e^{-\lambda/N} P_T)
 \sim e^{J-\gamma}\, T e^{-3T/8}
       \frac{\sinh\sqrt{2\lambda}}{\sqrt{2\lambda}},
 \qquad T\longrightarrow\infty,
\]
with quotient \(1\) at \(\lambda=0\), where
\[
 J=\int_0^\infty\left[
       \frac{(\cosh x-\cosh(x/2))^2}{\sinh^2 x}
        -{\bf1}_{x\ge1}\right]\frac{dx}{x}.
\]
Direct quadrature gives \(e^{J-\gamma}\approx0.23648\). The factor \(T\) is the classical double-zero Wiener–Hopf behavior (see [Widom](https://arxiv.org/abs/math/0605076)); the argument here obtains the endpoint and the crossover from the same bridge range, using the seminar's [fixed-coupling determinant](artin_parity_long_window_bridge_boundary_determinant_20261210.md), [all-order trace seam](artin_parity_seam_all_moments_bridge_and_fredholm_20261210.md), and [Dirichlet edge](artin_parity_kernel_carleman_sturm_liouville_both_edges_20261210.md).

## Bridge range and its two scales

Write \(p_n=p^{*n}\). Its characteristic function is \(\operatorname{sech}(\pi y)\) and its variance is \(\sigma^2=\pi^2\). Let \(R_n\) be the partial-sum range of the walk conditioned to return to zero at step \(n\) by the density bridge construction. Define
\[
 B_n=p_n(0)\mathbb E R_n,\qquad D_n(T)=p_n(0)\mathbb E\min(R_n,T).
\]
The closed-walk placement formula gives \(\operatorname{Tr}P_T^n=T p_n(0)-D_n(T)\). The finite-window operator is positive trace class and has norm strictly below 1: equality for a unit eigenvector would require its Fourier transform to be supported where \(\operatorname{sech}(\pi y)=1\), a null set. Thus the logarithm can be expanded in traces at the endpoint, and
\[
 \log\det(I-P_T)=-3T/8+\sum_{n\ge1}\frac{D_n(T)}n.
\]
Indeed \(\sum p_n(0)/n=3/8\), obtained by integrating \(-\log(1-\operatorname{sech}(\pi y))\) in \(dy/2\pi\), using \(1-\operatorname{sech} u=(1-e^{-u})^2/(1+e^{-2u})\) for \(u>0\).

Two estimates make the range sum rigorous:

* Uniform Fourier inversion gives \(p_j=g_j+O(j^{-3/2})\) in sup norm, where \(g_j\) is the centered Gaussian density of variance \(j\sigma^2\). Expand \(\log\operatorname{sech}(\pi y)=-\sigma^2y^2/2+O(y^4)\) near zero; outside any fixed neighborhood the Fourier integral decays exponentially in \(j\). In the permutation formula \(B_n=\sum_{j<n}j^{-1}\int |x|p_j(x)p_{n-j}(x)dx\), replace the densities by Gaussians. Terms with \(j\) or \(n-j<\sqrt n\) give \(O(n^{-1/4})\) in total using \(\min(\sqrt{j/(n-j)},\sqrt{(n-j)/j})\) as the integral bound. For \(\sqrt n\le j\le n/2\) the replacement error is \(O(j^{-3/2}\sqrt n+n^{-3/2}\sqrt j)\) before multiplying by \(1/j\); use symmetry in the upper half. The Gaussian integral itself is \(\sqrt{j(n-j)}/(\pi n)\). Its sum with \(1/j\) is \(1/2+O(n^{-1/2})\), by the monotone Riemann sum for \(\sqrt{(1-v)/v}\). Therefore \(\sum_{n\ge1}(B_n-1/2)/n=:C_S\) converges absolutely.
* The law of the first \(\lfloor n/2\rfloor\) steps under the bridge has density ratio \(p_{n-\lfloor n/2\rfloor}(-S_{\lfloor n/2\rfloor})/p_n(0)\) bounded by an absolute constant. Time reversal gives the corresponding bound for the other half (an odd middle step can be handled by using ceilings). Doob's maximal inequality on the unconditioned walk gives \(\mathbb E R_n^2=O(n)\). The rescaled walk under the bridge converges to a standard Brownian bridge: on any fixed initial interval of relative length \(v<1\), the same density ratio converges by the local limit theorem to the Brownian bridge tilt of Brownian motion. Tightness on the whole interval follows from bounded tilts on the two halves and unconditioned Donsker tightness. The range functional is continuous at continuous paths.

With \(u=n/N\), the range limit gives \(D_n(T)\to F(u)=(2\pi)^{-1/2}\mathbb E\min(R,u^{-1/2})\) whenever \(u\to u_0>0\), evaluated at \(u_0\), for \(R\) the standard Brownian bridge range. By the same placement argument for a continuous Brownian bridge,
\[
 F(u)=(2\pi u)^{-1/2}-H(u),\qquad
 H(u)=\sum_{j=1}^\infty e^{-\pi^2j^2u/2}.
\]
Here \(H\) is the trace of the killed Brownian heat operator on the unit interval; the same formula is the diffusive limit of \(\operatorname{Tr}P_T^n\).

## The critical constant from the same seam

The \(u\)-scale leads to
\[
 \sum_{n\ge1}\frac{D_n(T)}n=
  \tfrac12\log N+\tfrac12\gamma+C_S+
  \int_0^\infty\big(F(u)-\tfrac12{\bf1}_{u\le1}\big)\frac{du}{u}+o(1).
\]
For the Riemann sum subtract \(B_n{\bf1}_{n\le N}\). Near zero use \(B_n-D_n(T)\le p_n(0)\mathbb E R_n^2/T=O(\sqrt n/T)\), leaving \(O(\sqrt\epsilon)\) below \(\epsilon N\). At the other end use \(D_n(T)\le T p_n(0)=O(T/\sqrt n)\). On every compact \(u\)-interval away from zero the sequential bridge limit suffices.

The integral equals \(\frac32\log2-\frac12\gamma\). To see this, the Mellin transform \(\int_0^\infty F(u)u^{s-1}du\) for \(0<s<1/2\) is \(-\Gamma(s)(2/\pi^2)^s\zeta(2s)\). Start from the Mellin transform of \(H\) at \(s>1/2\), split at \(u=1\), and analytically continue after subtracting \((2\pi u)^{-1/2}\) on \(0<u<1\); the continuation of that subtracted term is exactly the negative of its integral on \(u>1\) for \(s<1/2\). The desired integral is the finite part at zero, using \(\zeta(0)=-1/2,\ \zeta'(0)=-\log(2\pi)/2\). Convergence also follows directly from the Gaussian theta sum.

To identify \(C_S\), put \(\alpha=\cos\theta\) in the seminar's fixed-coupling seam formula. Since \(C_S=\lim_{\alpha\uparrow1}[\sum \alpha^nB_n/n+\frac12\log(1-\alpha)]\), subtract \(e^{-2\theta x/\pi}{\bf1}_{x\ge1}/x\) inside that formula. The difference converges by dominated convergence to the integrand of \(J\): on \(x\ge1\) its numerator decays exponentially uniformly for \(0\le\theta\le\pi/4\). The subtracted exponential integral is \(-\gamma-\log(2\theta/\pi)+o(1)\). As \(1-\alpha\sim\theta^2/2\), this gives \(C_S=J-\gamma-\log(2/\pi)-\tfrac12\log2\). Combining constants, and \(\frac12\log N=\log T-\log\pi\), gives exactly \(J-\gamma\).

## Crossover

The log determinant ratio between \(e^{-\lambda/N}\) and the endpoint is
\[
 \sum_{n\ge1}\frac{1-e^{-\lambda n/N}}n\operatorname{Tr}P_T^n
 \longrightarrow
 \int_0^\infty (1-e^{-\lambda u})H(u)\frac{du}{u}
 =\sum_{j\ge1}\log\left(1+\frac{2\lambda}{\pi^2j^2}\right).
\]
For the limit use \(\operatorname{Tr}P_T^n\le C T/\sqrt n\) and \(1-e^{-\lambda u}\le\min(1,\lambda u)\), controlling both tails of the Riemann sum. Termwise integration is nonnegative. Euler's product for \(\sinh z/z\) finishes. This explains why the hard critical regime is \(n\asymp T^2\) in the trace expansion, despite every fixed-order seam having an exponentially small window error.
