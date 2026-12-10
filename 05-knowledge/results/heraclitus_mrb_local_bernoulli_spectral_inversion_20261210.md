# The zero-lag MRB expansion determines the entire twist spectrum

The [one-sided covariance inversion](https://github.com/eliottcassidy2000/math/commit/b18bb3d5cc1832a8057f27fc92c97895ed203d9b) uses every real lag. [Weil's entire remainder theorem](https://github.com/eliottcassidy2000/math/commit/4c8ef122b5ead775856cb3b15792ee915f8d6e57) allows a smaller observation: the germ at positive zero lag already determines the whole spectrum, even for a singular or asymmetric measure. There is an explicit triangular reconstruction, not just analytic continuation: the high odd Taylor derivatives of a specified regular part give its Bernoulli moments.

Write \(\sigma\) for the twist spectrum on \((0,1)\), \(s=\sigma((0,1))\), \(\beta=\int(1/2-x)d\sigma(x)\), and \(K=K^+\) for the positive-time limiting covariance. Put
\[
 I_j(\tau)=\int_1^\infty e^{i\tau v}v^{-j}\,dv\quad(j=2,4),\qquad
 E(\tau)=K(\tau)-sI_2(\tau)-2\pi\beta I_4(\tau).
\]
The cusp coefficients recover \(s,\beta\), and \(E\) is entire by the same contour shift as Weil's remainder (this subtraction retains the full two model tail transforms). For \(m\ge1\), define \(j=2m+3\). Then
\[
 \boxed{\displaystyle
 \int B_{m+1}(x)\,d\sigma(x)
 =\frac{2m(m+1)}{(2\pi)^{m+1}}
  \left(i^{-j} E^{(j)}(0)+\frac{s}{1-j}+\frac{2\pi\beta}{3-j}\right) .}
\]
Here \(B_k\) are the Bernoulli polynomials. Since \(s=\int B_0d\sigma\) and \(-\beta=\int B_1d\sigma\), the formula gives all polynomial moments by their degree-triangular change of basis. Compact moment uniqueness gives \(\sigma\).

## Mellin regularization of the Taylor coefficients

Let \(\rho(v)\) be the positive-frequency density from the one-sided covariance proof. As \(v\to0\), the inverse-square integrability of \(\sigma\) implies \(\sigma((0,x])=O(x^2)\), so \(\rho(v)=O(1)\) there. The absolute Mellin transform therefore converges for \(-1<\operatorname{Re} z<1\). Integrate each threshold \(v\ge\sqrt{2\pi(\ell+x)}\), \(\ell\ge0\), to obtain
\[
 \mathcal M(z)=\frac{(2\pi)^{(z-1)/2}}{3-z}
                  \int\zeta((3-z)/2,x)\,d\sigma(x).
\]
This gives meromorphic continuation throughout \(\operatorname{Re} z>-1\): separate the first term \(x^{-(3-z)/2}\) from the Hurwitz function with second argument \(1+x\). The first is locally uniformly integrable in this half-plane, and the remaining continuation is locally uniform in \(1+x\in[1,2]\) away from its zeta pole. The only possible poles are at \(z=1,3\).

For \(\operatorname{Re} z<1\), subtracting the two tails removes \(s/(1-z)+2\pi\beta/(3-z)\). The remaining Mellin integral has an analytic continuation on \(\operatorname{Re} z>-1\) obtained by exactly the contour used for \(E\). To see why its values at integers give the Taylor coefficients, expand the mean-zero periodic tail in its Fejér/Fourier modes. Each tail contribution with \(n\ne0\) has integrand \(e^{inv^2}v^{z-4}\) on \(v\ge1\). Deform to the same vertical-then-horizontal contour in the right half-plane; on compact \(z\)-sets its deformed integral is \(O(1/|n|)\). These terms sum locally uniformly by Cauchy–Schwarz on the Fourier coefficients. On the original absolute strip this agrees with the actual integral, and on nonnegative integers the contour integral is precisely \(i^{-j}\) times the corresponding complex-lag derivative. The compact interval \(0<v<1\) has ordinary convergent moments at those integers and causes no correction. Thus
\[
 i^{-j}E^{(j)}(0)=\mathcal M(j)-s/(1-j)-2\pi\beta/(3-j)
\]
for the integers \(j\ne1,3\). At \(j=2m+3\) use \(\zeta(-m,x)=-B_{m+1}(x)/(m+1)\), the [Hurwitz special-value identity](https://dlmf.nist.gov/25.11.E12). This gives the boxed formula.

This is uniqueness and exact formal recovery from a germ, not a stable reconstruction from finitely many noisy derivatives. The archive [factorial Laplace method](https://github.com/eliottcassidy2000/math/commit/e7a2870f972bbb640126de79a3c3eff5e1375a2a) suggested keeping the compact piece separate before contour-shifting; the [Poisson adjacency moments](https://github.com/eliottcassidy2000/math/commit/5116b345b19f09f143b5d9e59f87816130174253) suggested a triangular moment readout rather than relying on analytic continuation for reconstruction.
