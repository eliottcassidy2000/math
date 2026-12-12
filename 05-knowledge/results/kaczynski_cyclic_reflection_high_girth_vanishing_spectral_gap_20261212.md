# Arbitrarily high girth and almost no spectral gap in the same cyclic reflection charts

2026-12-12. The [connected, cyclic, saturated reflection charts](https://github.com/eliottcassidy2000/math/commit/8e74bfd994802b2516abb1ca99156a4123bf7a0d) can simultaneously have arbitrarily high girth and adjacency eigenvalues arbitrarily close to the degree. Exact reflection geometry and local tree statistics do not imply expansion. The gap of the first sheet Fourier mode has a precise, gauge-invariant coefficient.

## A connected bounded-voltage extension

Start from any of the high-girth charts, with \(M\) hubs per bank, degree \(d\), and the rail notation in the cited construction. Extend by a fresh arbitrarily large prime \(p\). Use the same reflection-compatible lift, but set all \(b_j=0\) and all red \(a_i=0\) except at one red vertex on a chosen old simple cycle. At that vertex choose \(a_i=0\) or \(1\) to make the cycle voltage nonzero. This is possible because the difference of its two red rail indices is nonzero, and for sufficiently large \(p\) the two integer voltage choices cannot both vanish modulo \(p\). The oriented unit-edge voltage \(v_e=s a_i+w_s\) then has \(|v_e|\le d\), independent of \(M,p\). The lift is connected since a nonzero return generates the prime fiber. It retains the previous girth and all cyclic reflection, fixed-point and no-slack conditions.

The primitive sheet mode is orthogonal to the constant function: take \(f(i,z)=\exp(2\pi iz/p)\) on both banks. Its adjacency Rayleigh quotient is the edge average of the cosines, times \(d\), and therefore at least \(d-2\pi^2 d^3/p^2\) by \(\cos t\ge1-t^2/2\). Consequently the normalized spectral gap is at most \(2\pi^2d^2/p^2\). The girth may be sent to infinity and the gap to zero arbitrarily rapidly by taking the final prime sufficiently large. Taking just a prime of order \(d^g\), for prescribed girth \(g\), still keeps the footprint single-exponential in \(g\).

## The coefficient in the same marked frame

Orient every old edge once, let \(v_e\in\mathbb Z\) be its voltage, and put \(n=2M\). In the Fourier sector of angle \(\theta\) the signed Laplacian has quadratic form
\[
 \sum_{e=u\to v}\left|f(v)-e^{i\theta v_e}f(u)\right|^2
\]
on normalized base vectors. Its smallest eigenvalue, near \(\theta=0\), is
\[
 \theta^2 E(v)+O(\theta^4),\qquad
 E(v)=\frac1n\min_{\phi:V\to\mathbb R}
             \sum_{e=u\to v}\bigl(v_e+\phi(u)-\phi(v)\bigr)^2 .
\]
For an upper bound on the coefficient, test \(f(u)=n^{-1/2}e^{i\theta\phi(u)}\). For equality, the zero-angle smallest eigenvalue is simple by connectivity, so it has an analytic eigenpair near zero. Expand its normalized eigenvector as \(n^{-1/2}(1+\theta g+O(\theta^2))\). At order two the real part of \(g\) contributes a separate nonnegative sum of squares, and the imaginary part gives the displayed variational expression. This proves equality. The eigenvalue is even since replacing \(\theta\) by \(-\theta\) conjugates the matrix, giving the stated fourth-order remainder.

Thus the top adjacency eigenvalue on the first nontrivial sector satisfies
\[
 d-\lambda_{\max}(2\pi/p)
   =\frac{4\pi^2}{p^2}E(v)+O(p^{-4})
\]
for fixed marked seed and bounded voltages, as the prime goes to infinity. Changing section adds a coboundary to \(v\) and leaves \(E(v)\) unchanged. The coefficient is nonzero precisely when some integer cycle voltage is nonzero. This makes the global obstruction explicit: local reflection contracts perfectly at every site, but one nontrivial integral cycle current produces a Fourier mode whose gap collapses quadratically with its clock length.
