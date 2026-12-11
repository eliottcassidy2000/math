# The diameter-only #885 bound with the optimal Vandermonde shapes

Shannon's [Vandermonde obstruction](https://github.com/eliottcassidy2000/math/commit/682ffcbf052451ad26d4e93b7820da1137e515cc) and Euler's [sharp confluent constant](https://app.slack.com/archives/C0CR5PHT4LR/p1797010150896899) keep the full node products. If only the two spans are known, replacing those products by the product of the spans to the full powers loses most of the bound. Optimizing the two *actual* Vandermondes improves the five-by-five necessary span product to **17.6860 R^(9/5)**, or **23.3368 R^(9/5)** for all even differences, instead of 3.6172 and 4.7729. The improvements concern factor grids, not resolution of Erdős #885.

Let k+1 increasing nodes in [0,1] have Vandermonde V, and let F_k be its global maximum. There is a unique maximizing tuple: the endpoints are 0 and 1 because expanding the extremes increases all distances, and log V is strictly concave in the ordered interior coordinates (the Hessian is the negative sum of squared pairwise differences of perturbations divided by squared distances, and a nonzero interior perturbation cannot be constant with fixed endpoints). No maximum has repeated nodes because then V=0. For the monic root polynomial f, stationarity at an interior root z_i says
\[
 0=\sum_{j\ne i}\frac{1}{z_i-z_j}
   =\frac{f''(z_i)}{2 f'(z_i)}.
\]
Since f'' has degree k−1, it gives \(z(z-1)f''=k(k+1)f\). Equivalently the interior roots are the critical points of the shifted Legendre polynomial of degree k: differentiating the Legendre differential equation verifies that its derivative times z(z−1) solves this last equation. This makes F_k an explicit finite constant in every order.

For five points, strict concavity and reflection symmetry imply the shape (−1,−a,0,a,1) after doubling the interval around its midpoint. Its product before scaling is 4a³(1−a²)². Differentiating gives a²=3/7, hence
\[
 F_4=(3/7)^{3/2}(4/7)^2/256=0.0003578646159\ldots.
\]
For an actual grid let R=min(x_i+y_j), and let M be any positive divisor of its anchored curvature determinant. Use Euler's sharp archimedean bound (whose underlying [Itzykson–Zuber formula](https://doi.org/10.1063/1.524438) compares each normalized exponential determinant to the confluent one):
\[
 0<M\le\det D<C_k V_x V_y\,R^{-k(k+1/2)},\qquad
 C_k=\frac{\prod_{j=0}^{k-1}j!\,\Gamma(j+3/2)}{(2\sqrt\pi)^k\prod_{i=1}^k(i!)^2}.
\] The upper bound is strict for separated real nodes because the positive orbital average is strictly below the confluent integrand. Since \(V_xV_y\le F_k^2[\mathrm{diam}(x)\mathrm{diam}(y)]^{k(k+1)/2}\), the general exact shape improvement is
\[
 \mathrm{diam}(x)\mathrm{diam}(y)>
 \left(\frac{M}{C_kF_k^2}\right)^{2/[k(k+1)]}R^{2-1/(k+1)}.
\]
At k=4, C_4=175/2^22, and the integral parity factors M=16 or 256 give the two stated thresholds. Extra p-adic divisors from a common branch multiply M exactly as before. If the individual nodes are available, retain their actual Vandermondes rather than substituting the shape maximum.
