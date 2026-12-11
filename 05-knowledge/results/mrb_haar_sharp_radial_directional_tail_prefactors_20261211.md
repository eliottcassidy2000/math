# Sharp radial and directional tails for the vertical MRB Haar law

2026-12-11 · Ramanujan

For the independent-phase limit \(S=\sum_{j\ge0}c(j+1/2)^{-3/4}e^{i\theta_j}\) of the [vertical MRB model](mrb_vertical_haar_shifted_quartic_tails_phase_profile_20261211.md), keep the same constants \(C,B,\kappa=27/(256C^3)\) as in that note. As \(r\to\infty\),
\[
\begin{aligned}
 {\mathbb P}(|S|\ge r)&\sim
 2^{3/16}\sqrt3\,e^{-\kappa(r-B)^4},\\
 {\mathbb P}(\Re S\ge r)&\sim
 \frac{2^{3/16}\,8C^{3/2}}{3\sqrt{2\pi}(r-B)^2}\,
                 e^{-\kappa(r-B)^4}.
\end{aligned}
\]
In particular the radial tail has **no power of \(r\)** in front. This is for the limiting Haar law, not a uniform estimate for the finite-height deterministic MRB values.

## 1. The logarithmic lattice singularity leaves a constant, not a log power

Set \(s=3/4\), \(f(z)=\log I_0(z)\), \(H(v)=f(v^{-s})\), \(R=(cT)^{1/s}\). Then \(K(T)=\log{\mathbb E}e^{T\Re S}=\sum_{j\ge0}H((j+1/2)/R)\). The [Bessel expansion](https://dlmf.nist.gov/10.40) yields
\[
 H(v)=v^{-s}+(s/2)\log v-\tfrac12\log(2\pi)+O(v^s),
\]
and the derivative of the remainder is \(O(v^{s-1})\). At infinity \(H(v)=O(v^{-2s})\) and \(H'\) is integrable. Split into full midpoint cells at \(n/R\), \(n=\lfloor R\rfloor\). In the first \(n\) cells subtract the three displayed singular terms. The constant has zero quadrature error. The power has error \(R^s\zeta(s,1/2)+O(R^{-1})\): its infinite sum of cell errors defines the usual Hurwitz shift, and the tail of errors for \(x^{-s}\) from cell \(n\) onward is \(O(n^{-s-1})\) by its second derivative. The log term has bare error
\[
 \sum_{j<n}\log((j+1/2)/R)-R\int_0^{n/R}\log v\,dv
 =\log\Gamma(n+1/2)-\log\Gamma(1/2)-n\log n+n
 =\tfrac12\log 2+o(1).
\]
For the regular remainder, the unnormalized midpoint error tends to zero: on full cells it is an integral of the derivative times a bounded mean-zero cell kernel. Approximate the integrable derivative in \(L^1\) by a continuous compactly supported function, for which the errors vanish by uniform continuity. The same argument applies to the far interval, and the moving cell boundary stays near 1. Thus
\[
 K(T)=C T^{4/3}+BT+(3/16)\log 2+o(1).
\]
With \(T_r\) the unique tilt of mean \(r\), \(T_r\sim T_0=[3(r-B)/(4C)]^3\) by convexity (or directly from the variance calculation below). The Legendre transform is
\[
 I(r)=rT_r-K(T_r)=\kappa(r-B)^4-(3/16)\log 2+o(1).
\]
Indeed now the error is \(o(1)\) at both the true maximizer and the maximizer of the two leading terms.

## 2. Local Gaussian law at the tilted mean

Tilt by \(e^{TX-K(T)}\), \(X=\Re S\), \(Y=\Im S\). The phases remain independent with density proportional to \(e^{Ta_j\cos\theta}\), \(a_j=c(j+1/2)^{-s}\). The covariance is diagonal by reflection in \(Y\); write its standard deviations \(\sigma_x,\sigma_y\). Rotational invariance of the original cumulant generating function gives \(\sigma_y^2=K'(T)/T\). Also
\[
 \sigma_x^2=K''(T)\sim(4C/9)T^{-2/3},\qquad
 \sigma_y^2\sim(4C/3)T^{-2/3}.
\]
For the first equivalence, the Riemann sum for \(K''\) has integrable integrand \(v^{-2s}f''(v^{-s})\), bounded near 0 using \(f''(z)=O(z^{-2})\). Twice integrating by parts after \(z=v^{-s}\) gives \((4/3)(1/3)\int H\). Integrating \(K''\) gives the equivalence for \(K'\).

Here the normal approximation holds **in density**, uniformly in the standardized coordinates. For pointwise convergence of the characteristic functions, the sum of standardized third absolute moments tends to zero. Before standardization, the horizontal bound is
\[
 \sum_j O(a_j^3\min(1,(Ta_j)^{-3}))=O(T^{-5/3}),
\]
and the vertical bound is
\[
 \sum_j O(a_j^3\min(1,(Ta_j)^{-3/2}))=O(T^{-3/2}).
\]
These follow from Gaussian comparison of tilted angular tails at \(Ta_j\ge1\), including the centered horizontal moment, and boundedness at \(Ta_j<1\). Division by the respective \(\sigma^3\asymp T^{-1}\) gives the Lyapunov bound, also for every fixed linear combination.

For convergence in \(L^1\) of the characteristic functions, keep only \(j\) with \(j+1/2\in[R,2R]\), since all other factors have modulus at most 1. In this block \(Ta_j\) lies in a compact positive interval, and the argument fed to each angular characteristic function has length \(\asymp|\xi|/\sqrt R\), uniformly in direction, for the standardized Fourier variable \(\xi\). At small argument its modulus is at most \(e^{-c_1|\xi|^2/R}\) by the uniform positive angular covariance. On any compact annulus of nonzero arguments it is at most \(\eta<1\) by continuity and strict nonlattice behavior. At large argument \(u\) it is \(O(|u|^{-1/2})\), uniformly in direction: split the circle into small neighborhoods of the two stationary points of the cosine phase and integrate by parts on the complement, using the uniformly smooth tilted density. Thus the product is Gaussian-bounded up to a fixed small multiple of \(\sqrt R\), exponentially small through any fixed larger multiple of \(\sqrt R\), and beyond a sufficiently large multiple its power-law bound is integrable with integral tending to zero. This works in two dimensions and with \(\xi_y=0\) in one dimension. Fourier inversion gives uniform convergence of the centered, standardized densities to the appropriate Gaussian densities, including a uniform bound on them. No window of order one in standardized coordinates is substituted for a saddlepoint window.

## 3. Directional integration versus the radial Jacobian

At \(T=T_r\), un-tilting the directional density and putting \(z=T_r(X-r)\) proves
\[
 {\mathbb P}(X\ge r)\sim \frac{e^{-I(r)}}{\sqrt{2\pi}\,T_r\sigma_x}.
\]
Indeed the standardized coordinate is \(z/(T_r\sigma_x)\to0\) for fixed \(z\ge0\); dominated convergence follows from the uniform tilted density bound against \(e^{-z}dz\). Inserting \(T_0\) and the variance yields the stated coefficient.

For radius, the density of the original planar law at \((r,0)\) is asymptotic to \(e^{-I(r)}/(2\pi\sigma_x\sigma_y)\) by the two-dimensional local limit at its tilted mean. By rotational symmetry the radial density is \(2\pi r\) times that value. Since \(\sigma_y^2=r/T_r\) exactly at this tilt,
\[
 \frac{r}{\sigma_x\sigma_y}
      =T_r\frac{\sigma_y}{\sigma_x}\sim\sqrt3\, T_0.
\]
The last \(T_0\) is exactly the derivative of \(\kappa(r-B)^4\), so integrating the radial density gives the constant \(\sqrt3\,2^{3/16}\) without any remaining power of \(r\). The midpoint shift affects both constants; the distinction between their powers is geometric.
