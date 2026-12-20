# Three distant carry marks are not independent given curvature

The [many-lag Haar formula](https://github.com/eliottcassidy2000/math/blob/7a43d3d0546ac7b6a6e409b70aef60d01eeeab2c/research/erdos-gilbreath-parabola-zero-frequency-and-many-lag-law.md) leaves one specific question: does its three-slope relation actually change the law of the zero marks, or just the law of the hidden phases? It changes the marks. Under the limiting joint law at curvature zero, the exact probability that three equally spaced distant carries are all zero is \(31/720\), instead of \(1/27\) under conditional independence. The positive difference \(13/2160\) persists on a positive-measure set of curvatures. Here conditioning is in the limiting Haar law, **not** taking a fixed zero-curvature orbit and sending its three lags to infinity.

## Conditional slope triangle

With zero curvature, \(X_i=\{x+iy\}\). The three successive wrap indicators \(J_i\) lie in \(\{0,1\}\) and the signed carry is \(J_0-2J_1+J_2\). It vanishes precisely when the indicators are identical. For \(y\in[0,1)\), the all-zero event has \(x\)-length \((1-3y)_+\); the all-one event has length \((3y-2)_+\). Thus the conditional zero probability given the slope is \(g_0(y)=(1-3\|y\|)_+\).

In the three-lag limit the slopes are \(y,y+V,y+2V\). The two endpoints are independent uniforms, and conditional on them the middle is equally likely to be either of their two midpoints on the circle. The independent intercepts can be integrated out to replace each zero mark by its slope triangle. Restrict the centered endpoints to \([-1/3,1/3]\) and multiply them by 3. Their normalized triangle weights give independent \(U,W\) of density \(1-|u|\) on \([-1,1]\), and the two endpoint integrals contribute \(1/9\). Averaging the triangle at the two midpoints gives \(1/2-\min(|U+W|,1)/4\).

Each triangle variable is the sum of two uniforms on \([-1/2,1/2]\); hence \(U+W\) has four such summands. For \(0\le t\le1\) its CDF is \(((t+2)^4-4(t+1)^4+6t^4)/24\), by ordinary simplex inclusion–exclusion. Integrating the two-sided tail over \([0,1]\) gives \(E\min(|U+W|,1)=9/20\). Therefore
\[
 \Pr(I_0=I_1=I_2=1\mid c=0;\text{ distant-read limit})
 =\frac19\left(\frac12-\frac{9}{80}\right)=\frac{31}{720}.
\]

## This is not confined to a null curvature

For fixed \(y\) and small \(c\ge0\), the four residue arguments shift from their zero-curvature values by \(0,0,c,3c\). Unless one of the last two crosses an integer, the signed carry is unchanged: its coefficients annihilate that quadratic shift. For uniform \(x\) the union of these wrap sets has measure at most \(4c\), uniformly in \(y\). Thus \(\|g_c-g_0\|_\infty\le4c\). The limiting triple probability changes by at most \(12c\). Meanwhile the marginal \(p(c)\le p(0)=1/3\) on \([0,1/3]\), by [the known curvature formula](https://github.com/eliottcassidy2000/math/blob/549f0f65451ec4d886b21e4a8653c2fb0dc3b6ed/research/gilbreath-parabola-zero-carry-long-lag-curvature.md). The excess over \(p(c)^3\) is consequently at least \(13/2160-12c>0\) throughout \(0<c\le1/4000\).

The two-lag law is independent given curvature in the same limiting sense. Three marks therefore give an explicit counterexample to a conditional Bernoulli or curvature-mixture model for the full joint carry law. This concerns the unfiltered parabola chart, not actual consecutive primes.
