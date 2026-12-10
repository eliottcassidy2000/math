# Brownian angular fluctuations at completed-run radii of dyadic products

**Proved, conditional only on the given product representation for the application.** Let \(I\subseteq\mathbb N_0\) be any deterministic digit set and \(P\ne0\) any fixed polynomial. Put
\[
 A(z)=P(z)\prod_{j\in I}(1+z^{2^j}),\qquad r_J=e^{-2^{-J}},
\]
and let \(\Theta\) be uniform on \([0,1)\). If the number \(R_J\) of runs of \(I\cap[0,J)\) tends to infinity, the angular log modulus of \(A(r_Je^{2\pi i\Theta})\), centered and divided by its standard deviation, converges to a standard Gaussian. The same is true conditional on any fixed angular event of positive measure. No density or spacing assumption on the runs is required. The statement applies to both inventories in the [fixed-odd-part totient factorization](cauchy_carmichael_fixed_ray_binary_natural_boundary_20261210.md), under that factorization's finite-channel hypothesis. It does not assert that infinitely many Fermat digits occur. Section 3 strengthens the single-radius law to a Brownian process across completed runs.

The exact asymptotic choice of normalizer, without any limiting run density, is the boundary variance
\[
 \sigma_J^2=\frac{\pi^2}{12}\sum_{i,j=0}^J b_i b_j2^{-|i-j|},
 \qquad
 b_i=\mathbf1_{i-1\in I\cap[0,J)}-\mathbf1_{i\in I\cap[0,J)}.
\]
Here a negative index contributes zero. The actual radial standard deviation is \(\sigma_J+O(1)\), and \(\sigma_J^2\asymp R_J\).

## 1. A weighted Gaussian theorem for the doubling observable

Let \(T x=2x\bmod1\) and \(g(x)=\log|1-e^{2\pi ix}|\). For *any* finite real triangular coefficient arrays \(b_{J,j}\) with nonzero norms and \(\max_j|b_{J,j}|/\|b_J\|_2\to0\), the sum \(\sum_j b_{J,j}g(T^j\Theta)\) has a Gaussian limit after division by its own standard deviation. The same conditional assertion holds. Thus alternation and Fermat arithmetic are needed to select coefficients, not to obtain the Gaussian theorem.

The transfer operator is \(P_T h(x)=(h(x/2)+h((x+1)/2))/2\). Factoring \(1-e^{2\pi i x}\) gives the exact identity \(P_Tg=g/2\). Hence \(d=g-\tfrac12 g\circ T\) satisfies \(P_Td=0\), and \(d\circ T^k\) is a reverse martingale difference for the decreasing sigma-fields \(\mathcal F_k=T^{-k}\mathcal B\). Iterating the identity for \(g\) in \(L^2\) gives
\[
 \sum_j b_{J,j} g\circ T^j=\sum_{k\ge0} c_{J,k} d\circ T^k,\qquad
 c_{J,k}=\sum_{j\le k}2^{-(k-j)}b_{J,j}.
\]
The differences are orthogonal, and \(\|d\|_2^2=(1-1/4)\|g\|_2^2=\pi^2/16\). Also
\[
 \tfrac23\|b_J\|_2\le\|c_J\|_2\le2\|b_J\|_2,\qquad
 \max|c_{J,k}|\le2\max|b_{J,j}|.
\]
The lower bound follows from \(b_{J,k}=c_{J,k}-c_{J,k-1}/2\). If the last nonzero index of \(b_J\) is \(K\), the discarded tail \(k>K\) has squared norm \(O(|c_{J,K}|^2)\), negligible after standardization.

To apply the [martingale central limit theorem](https://doi.org/10.1214/aoms/1177693494), order each truncated row from \(K\) down to \(0\), so its filtration increases. Put \(v=P_T(d^2)\), an \(L^2\) observable because \(d\in L^4\). Its predictable variance, normalized by the coefficient squared sum, is the deterministic-weight average of \(v(T^{k+1}\Theta)\) with weights \(w_k=c_{J,k}^2/\sum_{i\le K}c_{J,i}^2\). It converges to \(\int v\) in \(L^2\): the covariances of \(v-\int v\) under doubling tend to zero, by Fourier polynomial approximation. For lags at most \(A\), the contribution to the variance is \(O_A(\max w_k)\), and for larger lags it is bounded by the supremum of the tail covariances. First let \(J\to\infty\), then \(A\to\infty\). The unconditional Lindeberg sum is bounded by a constant times
\[
 \mathbb E\!\left[d^2\mathbf1_{|d|>C\,\|c_J\|_2/\max|c_{J,k}|}\right]\longrightarrow0
\]
for every fixed \(C>0\), implying conditional Lindeberg in probability. This proves the weighted theorem.

For any binary cylinder specified by the first \(h\) digits, remove the first \(h\) summands: they are negligible in conditional \(L^2\) after normalization because each coefficient is small relative to \(\|b_J\|_2\). Under that cylinder \(T^h\Theta\) is uniform, so the shifted remainder has the same Gaussian limit. Approximating an arbitrary fixed angular event by finite unions of binary cylinders proves the conditional assertion. This is a statement about fixed positive-measure events, not shrinking neighborhoods of exceptional dyadic roots.

## 2. From run endpoints to the radial product

On the circle each individual factor has logarithm \(g(T^{j+1}\Theta)-g(T^j\Theta)\) off a finite exceptional set. Thus all the digits strictly inside a run cancel after truncating below \(J\), leaving the stated \(b_i\)'s at its two endpoints. This gives \(\|b\|_2^2=2R_J\), \(\max |b_i|=1\), and the weighted theorem applies. The covariance formula in the normalizer follows from
\(g(x)=-\sum_{k\ge1}\cos(2\pi kx)/k\) in \(L^2\). The two-sided variance bound also follows immediately from the coefficient norm comparison in section 1.

Passing to the desired radial value changes the centered truncated logarithm by \(O(1)\) in \(L^2\), uniformly in \(I,J\). Indeed for \(0<\rho<1\), the squared norm of the difference between the radial and circular one-factor logs is \(\tfrac12\sum_{m\ge1}(1-\rho^m)^2/m^2=O(1-\rho)\). For \(j<J\) insert \(\rho=r_J^{2^j}\) and sum the square-root bounds \(O(2^{(j-J)/2})\). For \(j\ge J\) the radial logs themselves have \(L^2\) norm \(O(e^{-2^{j-J}})\). Factoring a fixed polynomial into linear factors gives a uniform centered \(L^2\) bound, since each nonconstant angular factor is of the form \(\log|1-ae^{\pm2\pi i\Theta}|\) up to a constant, with \(|a|\le1\). The same applies to the extra factor \((2-z)/(1-z)\) in the full inventory. These bounded errors are negligible relative to \(\sigma_J\), also on every fixed positive-measure angular event. They imply the claimed standard-deviation comparison.

## 3. A Brownian path at completed-run radii

The pointwise Gaussian law for binary runs was also obtained independently, with an explicit rate, in [the run Gaussian note](fixed_ray_angular_run_gaussian_20261210.md). The following process statement couples the values at different radii.

Assume there are infinitely many completed runs. Let their endpoint indices be \(e_1<e_2<\cdots\), signs \((-1)^j\) for \(j=1,2,\ldots\), and put
\[
 U_m=\sum_{j=1}^{2m}(-1)^j g(T^{e_j}\Theta),\qquad v(m)=\operatorname{Var}(U_m),\qquad v(0)=0.
\]
For \(0\le t\le1\), let \(m_N(t)=\max\{0\le j\le N:v(j)\le t\,v(N)\}\). The centered radial log values at radii \(r_{e_{2m_N(t)}}\), divided by \(\sqrt{v(N)}\), converge as a step process to standard Brownian motion. At \(m_N(t)=0\) take the process to be zero. Convergence holds in the usual Skorokhod topology and also for uniform interpolation, and conditional on each fixed positive-measure angular event.

First, variance is nondecreasing as endpoints are added. The increment is
\[
 \frac{\pi^2}{12}\left(1+2\sum_{i<j}(-1)^{j-i}2^{-(e_j-e_i)}\right)\ge0 .
\]
The finite alternating sum starts negatively and has magnitude at most its first term, which is at most \(1/2\). The increments are uniformly bounded. Moreover, the covariance between any two blocks of endpoints separated by a cut is bounded absolutely by a constant, since the sum of \(2^{a-b}\) over all integer indices \(a\le h<b\) is bounded uniformly in \(h\). Combined with the two-sided variance norm estimate in section 1, this gives
\[
    v(j)-v(i)\ge c_0(j-i)-C_0,\qquad v(N)\asymp N,\qquad
    \operatorname{Cov}(U_i,U_j)=v(i)+O(1)\quad(i\le j).
\]
Thus the rescaled clock covariance tends to \(\min(t,u)\). Every finite linear combination is a bounded-coefficient sum of endpoint observables. If its limiting variance is positive it is Gaussian by the weighted theorem after normalizing, and if zero it vanishes in \(L^2\). This proves Brownian finite-dimensional distributions, including the conditional version.

For tightness, a block of \(k\) endpoint terms has fourth moment \(O(k^2)\). The reverse martingale proof supplies this directly: for a martingale difference \(X\) added to a previous sum \(Y\), expand the fourth power and apply Hölder to get \(\|Y+X\|_4^2\le\|Y\|_4^2+4\|X\|_4^2\). Apply this after reversing the finite martingale row and then pass to the geometric tail in \(L^4\); the coefficient squared sum is \(O(k)\). Thus the polygonal interpolation in the endpoint-pair time \(m/N\) has fourth-moment increment at most \(C|t-u|^2\) after standardizing, including inside a single grid interval by linearity. This gives tightness with continuous limits. The variance-time inverse obeys \(|m_N(t)-m_N(u)|/N\le C(|t-u|+1/N)\) by the variance lower bound for blocks, so composition preserves this tightness.

Finally the radial-to-boundary error has uniformly bounded fourth moment at every completed-run radius. The one-factor radial versus circular difference has \(L^4\) norm \(O((1-\rho)^{1/4})\): on angular distance \(x\le 1-\rho\) from its singular angle bound the difference by \(C+\log((1-\rho)/x)\), and outside use \(O((1-\rho)/x)\). Sum those estimates below the cutoff and the exponentially small tails above it, and add the fixed polynomial or inventory rational factor. A union bound over the \(N\) radii shows that the maximum centered error divided by \(\sqrt{v(N)}\) tends to zero in probability. Conditional tightness follows from unconditional tightness by bounding probabilities by the reciprocal of the event's fixed measure. This proves the functional law for the actual sampled radial product, not only for the abstract coefficient sums.

The [parity-stratified half-tiling](https://github.com/eliottcassidy2000/math/commit/d11d9595e40d94972680d0d7692653bfa615714b) suggests retaining only endpoints; the [baseline–fluctuation decomposition](https://github.com/eliottcassidy2000/math/commit/3c3ad1d6906f3f331c19892e6729b28e0baaf30d) suggests separating deterministic geometry from a centered local process; and the [adelic/cellular boundary synthesis](https://github.com/eliottcassidy2000/math/commit/37eec3971e0146c18bbca2a985a5f3ecc2d1ceb2) suggests not treating exceptional boundary angles as typical fluctuations.
