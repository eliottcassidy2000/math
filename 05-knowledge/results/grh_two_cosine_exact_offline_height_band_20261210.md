# The exact off-line zero band of a two-cosine GRH gate

An extension of [Gauss's two-ordinate safety phases](https://github.com/eliottcassidy2000/math/commit/404fc4344098a38b3ca2e4f2a885be8859505f0d) and [Euler's commensurate threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796917319319329). The question here is weaker than having **only** real zeros: a Mellin gate can exclude zeros in the specific open strip used for detection, while allowing them farther out. This note gives the exact geometric criterion for the irrational two-radius filter. It proves no prime-side sign and no Riemann hypothesis.

Write \(0<s<t\), \(A>0\), and \(F(z)=\cos(tz)+A\cos(sz)\). If \(A\le1\) there are no nonreal zeros, regardless of the radius ratio. If \(A>1\), define \(Y_+\) by
\[
  \frac{\cosh(tY_+)}{\cosh(sY_+)}=A,
\]
and define \(Y_-=0\) when \(A\le t/s\), otherwise by
\[
  \frac{\sinh(tY_-)}{\sinh(sY_-)}=A.
\]
Every nonreal zero satisfies \(Y_-\le|\operatorname{Im}z|\le Y_+\), for every radius ratio. If \(t/s\) is irrational, the closure of the positive zero heights is **exactly** \([Y_-,Y_+]\); in fact every point there is an accumulation height of zeros at unbounded real part. A positive endpoint itself is not attained at irrational ratio.

Consequently for irrational ratios and \(H>0\), the open strip \(0<|\operatorname{Im}z|<H\) is free of zeros if and only if
\[
      A\le1\quad\text{or}\quad A\ge\frac{\sinh(tH)}{\sinh(sH)} .
\]
There are two safe regimes: outer dominance, and sufficiently strong inner dominance. In the latter case the gate generally still has nonreal zeros, but they lie beyond the relevant strip. Rotating the Fourier coordinate gives the same vertical-strip statement for \(G(w)=\cosh(t(w-\sigma))+A\cosh(s(w-\sigma))\), measured around \(\Re w=\sigma\).

## Two ellipses give the exact heights

At height \(y>0\), the image of the phase \(\theta\mapsto\cos(\theta+i ty)\) is the centered ellipse with horizontal and vertical semiaxes \(\cosh(ty),\sinh(ty)\). The other ellipse has semiaxes \(A\cosh(sy),A\sinh(sy)\), and negation does not change its image. They intersect exactly when neither contains the other strictly, namely
\[
 \frac{\cosh(ty)}{\cosh(sy)}\ \le A\ \le\
 \frac{\sinh(ty)}{\sinh(sy)}.
\]
To see sufficiency, compare radial distances on the two coordinate axes and use continuity of the radial difference through the quadrant. Necessity follows directly from the ordered axes if the comparison fails. The sinh ratio is always the larger one, since \(\tanh(ty)>\tanh(sy)\). Both ratios increase for \(y>0\): their logarithmic derivatives are differences of \(x\tanh(xy)\) and \(x\coth(xy)\), respectively, both increasing in \(x>0\). The cosh ratio starts at 1, the sinh ratio starts at \(t/s\), and both diverge. This proves the bounds and their exact inverse formulas.

Fix an interior height and choose intersecting phases \(\theta,\phi\) giving opposite vectors. The entire function \(F_{\theta,\phi}(z)=\cos(tz+\theta)+A\cos(sz+\phi)\) then vanishes at \(iy\). Irrationality lets the phases \((tX,sX)\) approach \((\theta,\phi)\) mod \(2\pi\) along \(X\to+\infty\), by the elementary density of irrational rotations. So \(F(z+X)\to F_{\theta,\phi}(z)\) uniformly on compact sets. Apply Rouché on a small circle isolating that zero and then shrink the circle. This gives the required accumulation heights. At a positive band endpoint, tangency forces either both real sine phases or both real cosine phases to vanish. The cosine case requires a ratio of odd integers; the sine case with irrational ratio requires \(X=0\), whose two terms have the same sign. Thus neither tangency yields an actual endpoint zero for the irrational filter.

## A quantitative rational check and use for the gate

At an interior height with strict ellipse inequalities the intersections are transverse: otherwise the two centered quadratic equations and their normals would force an intersection on a coordinate axis, the endpoint case. The derivative of \(F_{\theta,\phi}\) is a sum of positive multiples of the two nonparallel complex tangent vectors (with their phase orientations). Hence its zero at \(iy\) is simple.

For a commensurate ratio \(s/t=m/n\) in lowest terms, one may match the outer phase exactly and the inner phase to within \(\pi/n\): vary \(tX=\theta+2\pi j\) over \(n\) values; the second phases are a uniformly spaced grid. Thus along rational approximations with \(m,n\to\infty\) a strictly interior height for the limiting parameters is matched by zeros at height error \(O(1/n)\) relative to the *same height*, using the smoothly varying intersecting phases and the simple-zero argument. The implied constant is uniform in a compact neighborhood of strict parameters and the chosen height. Commensurabilities can still change whether zeros exist near a tangency, consistent with the separate Chebyshev classification.

Conversely any strict strip inequality \(A>\sinh(tH)/\sinh(sH)\) is open in the radii and weights, and suffices for every phase or commensurability. Approximate the two radii by \(m\log b,n\log b\) for rational squares \(b>1\) tending to 1 and \(A\) by a positive rational, preserving the inequality. This realizes a rational positive Mellin gate that is safe in the required strip, even though its nonreal zeros outside the strip are not removed. Any desired prime-side attenuation or sign budget is a separate test.

The phase-translation argument is a direct two-frequency instance of the classical almost-periodic zero framework in [Jessen–Tornehave](https://projecteuclid.org/journals/acta-mathematica/volume-77/issue-none/Mean-motions-and-zeros-of-almost-periodic-functions/10.1007/BF02392225.pdf); the explicit band and strip criterion here come from the two ellipses.
