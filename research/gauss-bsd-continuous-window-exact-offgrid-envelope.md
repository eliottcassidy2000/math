# Exact continuous off-grid envelope above a notch budget

Combine [Shannon's finite profile ellipses](https://github.com/eliottcassidy2000/math/blob/7e15704bfce541ff4e0e93b2400984423245a09d/research/shannon-bsd-fejer-boundary-profile-exact-alias-dimension-and-envelope.md) with [the continuous notch optimum](https://github.com/eliottcassidy2000/math/blob/a882e639043877867a8d9295f947a078121841e6/research/gauss-bsd-continuous-positive-window-prescribed-notches.md) and [Lagrange's surplus estimates](https://github.com/eliottcassidy2000/math/blob/2022ffc4b7556cea1500b71b98e1152ee90548f4/research/lagrange-bsd-moving-band-positive-guard-stability.md).

Let the continuous real even window have support \([-L,L]\), nonnegative Fourier transform, unit area, and a fixed symmetric finite set of prescribed nonzero notches. Let \(V\) on \(I=[-L/2,L/2]\) be the real orthogonal complement of the notch sines and cosines, \(g_0=\Pi_V1/\|\Pi_V1\|^2\), and \(W=V\cap1^\perp\). Fix \(f(0)=\|g_0\|^2+\varepsilon\). At a test frequency \(\xi\), write
\[
 v=\langle g_0,\cos(\xi x)\rangle,\quad
 a=\|\Pi_W\cos(\xi x)\|,\quad b=\|\Pi_W\sin(\xi x)\|.
\]
The attainable interval of \(\widehat f(\xi)\) has exact endpoints
\[
 \min=(\max\{|v|-a\sqrt\varepsilon,0\})^2,\qquad
 \max=\max_{|s|\le\sqrt\varepsilon}\{(v+as)^2+b^2(\varepsilon-s^2)\}.
\]
The maximum is the larger endpoint of this quadratic unless it is concave and its vertex \(s=va/(b^2-a^2)\) lies inside the interval. This prices off-grid ambiguity at any surplus, not just its first derivative.

Every feasible real factor is \(g_0+h\), \(h\in W\) and \(\|h\|^2=\varepsilon\). The projected sine and cosine are perpendicular by parity. The remaining factor norm can be placed in their infinite-dimensional perpendicular complement. Thus the exact complex amplitude is the filled ellipse \((v+as,bt)\), \(s^2+t^2\le\varepsilon\), including degenerate axes. The displayed endpoints are the smallest and largest squared distances to the origin. Every real factor builds a valid window by autocorrelation. For example, with no prior notches and \(\xi=2\pi/L\), the exact range is \([0,L\varepsilon/2]\); here \(v=0\), \(a=b=\sqrt{L/2}\).

## Every continuous feasible window has a real interval factor

For necessity start with the mesh polynomials of the previous note. Their ordinary Fejér–Riesz factors can be chosen real: the factor with no zeros in the open disk and positive constant is unique, and conjugating its coefficients does not change the real even modulus. Give the resulting real step function \(g_N\) support \(I\), with bins of width \(\Delta=L/N\), as in the previous proof. Its autocorrelation \(R_N\) is exactly \(f\) on the grid of translation lags by coefficient comparison. It is affine between grid lags by overlap of the step intervals, hence \(R_N\to f\) uniformly. The equality \(\|g_N(\cdot+s)-g_N\|_2^2=2R_N(0)-2R_N(s)\) now gives uniform small-translation control. Together with fixed support and bounded norm this gives compactness in \(L^2\): bin averages on a sufficiently fine fixed partition approximate all members uniformly and form a bounded finite-dimensional family. A strong limit \(g\) has autocorrelation \(f\), real coefficients, and integral 1 by the phase normalization at zero. Its squared norm is the exact central height, and its Fourier evaluation vanishes at each prescribed notch since its magnitude squared equals \(\widehat f\). Thus taking the ellipse over interval factors exhausts the continuous feasible class. No information about actual elliptic zero locations enters.
