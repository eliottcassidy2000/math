# Quadratic carousel determinant rigidity for nonconvolution edits with two row balances

**Proved, in a restricted angular chart.** Let the reference carousel be G(x,y)=sgn(sin(y−x)) on the uniform circle. For each x, require an admissible skew edit E=K−G to integrate to zero on **each** of the two semicircles centered at y=x and y=x+π. Thus the two seams may be edited in nonuniform, x-dependent ways, but there is no signed transfer between their halves of a row. Write δ=∫∫|E| and η=ess sup_x ∫|E(x,y)|dy, with normalized Haar measures. For fixed nonzero |t|≤1 and η+δ sufficiently small, the determinant gap is at least c_t δ². The sharp leading constant, as η→0, is the same C(t) as in the [circle-convolution calculation](https://github.com/eliottcassidy2000/math/commit/3147ff6696732765ae72b7843e5520acc506fbf4). This is not the general balanced square-root rigidity endpoint: ordinary row balance does not give the two separate cancellations, and the chart does not optimize over relabelings.

## 1. A rowwise Fourier cancellation in place of convolution

Put \(e=|E|\), \(D_x=\int e(x,y)|\sin(y-x)|\,dy\) and \(D=\int D_x\,dx\). The reference is sign valued and |K|≤1, so E=−Ge and e≤2. Filling the lowest-sine regions at density 2, as in the convolution calculation, gives \(D\ge(4/\pi)[1-\cos(\pi\delta/4)]\gg\delta^2\) for small δ. This uses only the distribution of y−x under product Haar, not convolution of E.

Let φ_j(x)=exp(ijx). In the integral defining Eφ_j subtract the value of φ_j at the center of each of the two semicircles. The assumed separate row cancellations allow this. The remaining integrand is bounded in absolute value by \(C|j||\sin(y-x)| e(x,y)\), since circular distance to the nearest seam is at most π/2. The trivial bound is the row mass η_x. Combining them,
\[
 |(E\phi_j)(x)|^2\le C |j|\eta_x D_x,\qquad
 \|E\phi_j\|_2^2\le C|j|\eta D.
\]
The nonzero Fourier eigenvalue magnitudes of G are \(L/|j|\) at odd j, with \(L=2/\pi\). Skew-adjointness lets us put E on either side for Hilbert–Schmidt norms. Summing the fourth-power weights gives
\[
 \|G^2 E\|_{\rm HS}^2\ll \eta D.
\]
Also \(\|E\|_{\rm op}\le\|E\|_{\rm HS}\le\sqrt{2\delta}\). In the same basis Cauchy–Schwarz gives \(\|GE\|_{\rm HS}^2\le\|G^2 E\|_{\rm HS}\|E\|_{\rm HS}\).

## 2. Off-diagonal determinant remainder

Use the self-adjoint operators \(A=iG,B=iE,A_s=A+sB\). For δ sufficiently small, their operator norms along this path are bounded by a fixed ρ<1. The log determinant is \({\rm tr}[\operatorname{atanh}(t^2 A_s^2)]\), with the eigenvalues counted with multiplicity. Separate the quadratic term exactly, and let \(h(z)=\operatorname{atanh}(t^2z^2)-t^2z^2\); its series starts at degree six.

The second derivative of \({\rm tr}(A_s^m)\) consists of \(m\sum_{k=0}^{m-2}{\rm tr}(B A_s^k B A_s^{m-2-k})\). In an eigenbasis of A_s the absolute value of each summand is bounded by \(\rho^{m-6}\|A_s^2B\|_{\rm HS}^2\) for m≥6. Indeed apply weighted AM–GM to \(|\lambda_i|^k|\lambda_j|^{m-2-k}\), then exchange i,j and use \(|\lambda|^{m-2}\le \rho^{m-6}|\lambda|^4\). This also justifies the bound by finite-rank approximation; the analytic derivative series with the m² weights converges uniformly. Expanding \(A_s^2B\), the four terms are bounded by the norms of \(A^2B,AB^2,BAB,B^3\). Their squares are jointly
\[
 O\bigl(\eta D+\delta^{3/2}\sqrt{\eta D}+\delta^3\bigr)
   =O((\eta+\delta)D).
\]
The middle terms use the Hilbert–Schmidt interpolation in Section 1 and the operator norm of B. The final equality uses \(D\gg\delta^2\) and \(2\sqrt{\eta\delta}\le\eta+\delta\). Thus off-diagonal spectral mixing creates only \(O_t((\eta+\delta)D)\) nonlinear remainder after removing the quadratic term.

The first variation is the same sine weight as in the convolution proof, because the linear functional at G depends only on the Fourier diagonal of E, or equivalently the average edit at each angular difference. Hence
\[
\log R_G-\log R_K
 = t^2(1-\|K\|_{\rm HS}^2)+2\iint e\,G\,W_t(y-x)
     +O_t((\eta+\delta)D),
 \quad
 W_t(\theta)=\sum_{j\ge1,\ j\ {\rm odd}}
 \frac{2t^6(L/j)^5}{1-t^4(L/j)^4}\sin(j\theta).
\]
The quadratic penalty is nonnegative. The first sine dominates the rest as in the convolution proof, so \(G W_t\ge c_t|\sin(y-x)|\). This proves the endpoint in this chart.

## 3. Sharp cost and the scope of the dictionary

For η small, the error above is at most \(O_t(\eta+\delta)\) times the positive linear cost. At given δ that cost is minimized by filling both lowest-sine seams symmetrically at density 2. This yields the lower bound
\[
 \log R_G-\log R_K \ \ge\
 (1-O_t(\eta+\delta))\,C(t)\delta^2-O_t(\delta^4),
 \qquad C(t)=(\pi/4)W_t'(0).
\]
The same two-seam sign flips as in the convolution calculation obey the separate row cancellations (oddness about each seam), have η=δ, and attain \(C(t)\delta^2+O_t(\delta^4)\). In particular for any prescribed uniform row cap at least δ and tending to zero the leading constant is exact. The convolution hypothesis has been replaced by two local signed cancellations and a row cap, not discarded without replacement. The obstruction to extending this estimate to ordinary balance is explicit: the two subtracted seam constants can differ on odd Fourier modes, so their signed row masses must be controlled separately.
