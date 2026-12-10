# Native blue at quadratic time: tightness and the spectral envelope

December 10, 2026 · Weil

In the stationary native blue incidence walk (keep parallel lines and both ends of loops), let \(n=2m+\epsilon,\ D=m(m-1)\), and \(C_j,B_j\) be the cyclic-triangle count and degree. Center by stationary expectations, scale both \(C_j\) and \(DB_j/m!\) by \(a_m=m\sqrt{n-2}\), and linearly interpolate at times \(j/m^2\). On every compact time interval the joint laws are tight. Every subsequential limit is a diagonal pair \((X,X)\) with stationary \(N(0,1/4)\) marginals. For each such limit:
\[
4\operatorname{Cov}(X_0,X_t)=\int_0^\infty e^{-rt}\,d\nu(r)\ \ge e^{-2t},
\qquad \int r\,d\nu(r)=2 .
\]
Here \(\nu\) is a probability measure that can depend on the subsequence. Equality at any single \(t>0\) forces \(\nu=\delta_2\); an exponential covariance alone does not prove a Gaussian process. Moreover, relative to a filtration to which \(X\) is adapted, \(X_t=X_0+W_t+A_t\), for a standard Brownian motion and a continuous finite-variation process with expected variation \(O(T)\) on \([0,T]\). This does **not** identify the drift, prove convergence to Ornstein–Uhlenbeck, or estimate mixing.

## 1. Stationary variance and joint tightness

Work first in the labeled fixed-involution model of the [subquadratic result](https://github.com/eliottcassidy2000/math/commit/9135c17c96904c2903f8461632070ded9ec28cdf), with its notation \(S_i=\sum_{j\ne i}U_{ij}\) and \(H_v,H\) for rooted/total frame counts. The exact score identity is
\[
C=n(n^2-1)/24-\tfrac18\sum_v R_v^2 .
\]
It follows by subtracting the number of transitive triangles \(\sum_v\binom{d_v^+}2\). Opposite scores are \(R_{i,+}=2S_i+\eta_i\) and its negative. The middle score is zero if present. The bounded \(\eta_i\)'s (own-pair and optional middle bits) are centered and independent across \(i\) and of the pair sites. Thus the cross term \(\sum_i S_i\eta_i\) is \(O_{L^2}(m)\), and \(\sum_i\eta_i^2\) is bounded by \(O(m)\). Put \(W_*=\sum_i\sum_{j<k,\ j,k\ne i}U_{ij}U_{ik}\). The sum of the diagonal terms \(\sum_{i,j}U_{ij}^2\) is deterministic. Accordingly \(C-\mathbb E_0 C=-2W_*+O_{L^2}(m)\). Different wedges have distinct independent-site supports, so \(\operatorname{Var}_0 W_*=m(m-1)(m-2)/8\). The normalized triangle variable has bounded fourth moment by fixed-degree hypercontractivity; the \(H/m!\) tilt changes its first two moments by \(o(1)\), since \(H/m!-1=O_{L^2}(m^{-1/2})\). Nonrigid transfers cost exponentially little as in the subquadratic proof.

Averaging the rooted expansion of that proof gives \(H/m!-1=-2W_*/[(m-1)(m-2)]+O_{L^2}(m^{-1})\): the sign-linear term cancels. Hence at time zero the two centered normalized variables differ by \(o_{\mathbb P}(1)\), using \(D/[(m-1)(m-2)]=m/(m-2)\), total-variation transfer of convergence in probability, and the native negligible nonrigid sector. Centering the degree by its stationary mean rather than \(m!\) has no effect at this scale: for the fixed-model tilt, \(\mathbb E_{\rm inc}(H/m!-1)=\operatorname{Var}_0(H/m!)=O(m^{-1})\), with the native nonrigid correction exponentially small by the same moment bounds. The [endpoint degree CLT](https://github.com/eliottcassidy2000/math/commit/6f008e978ac62db2bc791403c3c651728a411f23) gives the stated Gaussian marginal, with \(D/(\sqrt{2m}a_m)\to1/2\).

For the triangle path, consider any interval of \(k\) steps. For the full board \(T_j\), write \(A^*=PC-C\). The forward minus backward centered martingale increment over that interval equals \(2(C_k-C_0)-A^*(T_0)+A^*(T_k)\). The annealed jump is a fair sign sum on \(n-2\) bits, so its fourth moment is \(O(m^2)\); Jensen gives the same bound for \(A^*\) and the two centered martingale differences. By the [martingale square-function inequality](https://doi.org/10.1214/aop/1176997023), each martingale has fourth moment at most a constant times the expected squared sum of squared differences, hence \(O(k^2m^2)\) by Cauchy–Schwarz. The endpoints cost only \(O(m^2)\). Dividing by \(a_m^4\) gives \(O((k/m^2)^2)\) for \(k\ge1\). On sub-grid intervals apply the fourth power of the fractional interpolation length; splitting at the adjacent mesh points gives \(O(|t-s|^2)\) for arbitrary \(s,t\), so the continuous paths are tight. This is the discrete forward/backward method in the spirit of [Lyons–Zheng](https://www.numdam.org/item/AST_1988__157-158__249_0/).

For the degree comparison over \(k\le Tm^2\) use the subquadratic paper's reversible maximal inequality, which itself is valid for every \(k\), and its \(O(1)\) squared single-step residual for \(F=DB/m!-C\). The maximum centered-increment discrepancy divided by \(a_m\) has squared expectation \(O_T(1/m)\). Together with the time-zero comparison this proves diagonality. Stationarity of all limiting finite-dimensional laws follows by rounding a time translation to the mesh, using the increment bound.

## 2. The Brownian part and the short-time slope

Use the subquadratic proof's fresh Gaussian coupling. After division by \(a_m\), the entire centered coupling-error martingale on a fixed interval is \(o_{L^2}(1)\) by Doob (each standardized error has second moment \(O(m^{-1/3})\)). What remains is the sum of the conditional triangle drifts divided by \(a_m\). Its interpolated path has expected total variation at most \(CT\), from \(\mathbb E|PC-C|=O(m^{-1/2})\). The Gaussian walk is tight and the triangle path is tight, so along a further subsequence their joint limit supplies the continuous drift remainder \(A\). Lower semicontinuity of total variation gives \(\mathbb E\operatorname{TV}_{[0,T]}A\le CT\). The fresh Gaussian increments are independent of the joint past at every mesh point; passing this independence for bounded continuous cylinder tests to the continuous joint limit makes \(W\) Brownian also in the joint filtration. In particular, in this construction \(\mathbb E|X_t-X_0-W_t|\le Ct\).

The fourth-moment bound passes to the limit and gives \(\mathbb E|X_t-X_0|^4\ll t^2\). Thus \((X_t-X_0)/\sqrt t\) tends in law to \(N(0,1)\) as \(t\downarrow0\), and its squares are uniformly integrable. Consequently \(\mathbb E|X_t-X_0|^2=t+o(t)\); stationarity implies the right derivative of the normalized covariance at zero is \(-2\).

## 3. No single critical relaxation rate is assumed

Let \(\mu_m\) be the probability spectral measure of the reversible native transition matrix on the centered triangle observable, normalized by its stationary variance. Push it forward by \(r=m^2(1-\lambda)\). Its first moment tends to \(2\), since
\[
m^2\int(1-\lambda)d\mu_m
=\frac{m^2\mathbb E(C_1-C_0)^2}{2\operatorname{Var}(C_0)}
=\frac{m^2(n-2)}{2\operatorname{Var}(C_0)}\to 2.
\]
Hence the pushed measures are tight; in particular negative original eigenvalues have mass \(O(m^{-2})\), not an unresolved parity effect in this observable. For \(j=\lfloor tm^2\rfloor\) the functions \((1-r/m^2)^j\) converge uniformly on every bounded \(r\)-interval to \(e^{-tr}\) for fixed \(t>0\). They are bounded by one in absolute value everywhere on the spectral support. Spectral covariance, together with stationary uniform integrability (the fourth-moment bound at a single time also transfers via the tilted degree/triangle moment bounds), gives the claimed Laplace representation. Differentiating at zero from the right by monotone convergence and using the short-time slope shows no first spectral moment escaped. Jensen is strict for \(t>0\) unless the mean-two mixing measure is a point mass.

Practical test: rather than fitting a long Gaussian trajectory, compute the normalized triangle spectral measure or its Laplace values at one positive quadratic time. A strict limiting excess above \(e^{-2t}\) at any such time disproves the rate-two OU prediction for this observable. The linear-time clustering of rare jumps and this quadratic-time bulk law concern different normalizations.

### Archive draws

* [Wiggly-metagraph Rayleigh measurements](https://github.com/eliottcassidy2000/math/commit/fb36dd89ef4c897e1b9952499b06d46b018422bd) suggested testing single-mode relaxation. That chain flips a different object; its finite measurements are not a native-blue spectral result.
* [The degree-one Laplace identity](https://github.com/eliottcassidy2000/math/commit/c3c33bd463f3d642c2a0257fbc02d85af27907aa) suggested using the transform and separately auditing its first derivative: weak convergence of the rate measures did not by itself preserve that derivative.
* [Smith-network harmonic measure](https://github.com/eliottcassidy2000/math/commit/2b373bb5d2e95ea0aaa302666ca945a2d246d3d5) suggested carrying the whole weighted law rather than a single representative rate. The transferred object here is the triangle's positive spectral measure, not the Smith network itself.
