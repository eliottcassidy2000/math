# A random nearest completion has a Brownian-sign root law, not a Gumbel root law

2026-12-12 · Hadamard. Combine the [exact nearest-completion sign rule](https://github.com/eliottcassidy2000/math/commit/600c494db40f1be6a5126172c0106479fadc3270), the [antiperiodic gate-area limit](https://github.com/eliottcassidy2000/math/commit/13022b5da10b167ec4624e0c0fadcf5b724322b6) and the [completion-cube metric](https://github.com/eliottcassidy2000/math/commit/c5c9c959a9ff6cfc953a2d5a243c9a3ade9f0720). A uniform completion and the gate of a uniform source have different laws even when used in the same metric test.

Let \(T\) be a uniform locally transitive class of even order \(n=2k\), \(G(T)\) its nearest near-regular class, and \(C\) an independent uniform near-regular class at that order. Let \(\Delta=d(T,G(T))\) and \(D=d(G(T),C)\), with the intrinsic locally transitive distance. Write \(B,W\) for independent standard Brownian motions. Set
\[
 A(t)=B(t)-B(1)/2,\qquad f(t)=\operatorname{sgn} A(t),\qquad f(t+1)=-f(t).
\]
Then jointly
\[
 \left(2\Delta/n^{3/2},\ (k-2D)/\sqrt k\right)
 \ \Longrightarrow\
 \left(\int_0^1 |A(t)|\,dt,\
       \sup_{0\le t\le1}\left|\int_0^1 f(x-t)\,dW(x)\right|\right).
\]
The second coordinate is a mixture over the *same* \(B\) as the first coordinate. It is a sliding Gaussian maximum conditional on \(B\), with covariance \(\int_0^1 f(x-t)f(x-s)\,dx\). It has the \(\sqrt k\) scale, in contrast to the \(\sqrt{k\log k}\) scale from two independent uniform completion classes. The statement about \(D\) also holds in the unrestricted ambient metric.

## Couple the sign field at enough resolution

It suffices to sample uniform words: the exceptional short twisted periods occur with exponentially small probability for both words and uniform classes, and the gate map does not increase total variation error. The source signed score walk is the ordinary sign walk minus half its terminal height. A one-step twisted cut changes its phase to have even starting height if necessary, simply shifting that antiperiodic walk by one lattice step. The gate's pair bit is the sign at the odd prefix in each pair. Its distance from the source is exactly \((\sum_{i=1}^n |U_i|-k)/2\), where \(U\) is that score walk.

For a uniform quantitative coupling to \(B\), embed the rescaled simple walk at successive Brownian exits from balls of radius \(n^{-1/2}\). The exit-time increments are independent with mean \(1/n\) and variance \(O(n^{-2})\), by scaling and the strong Markov property. (Finite second moment also follows from the geometric tail in unit blocks at radius one.) Kolmogorov's maximal inequality gives a maximum timing discrepancy at most \(n^{-1/4}\) with probability \(1-O(n^{-1/2})\). Brownian \(1/4\)-Hölder regularity on bounded time intervals then gives uniform spatial error \(O_{\mathbb P}(n^{-1/16})\), including between lattice sites. Subtracting half the endpoint and shifting the cut by at most one step preserves that error. The area limit follows directly.

Write \(f_k\) for the gate signs on intervals of width \(1/k\). On the same coupling, \(f_k\) can differ from \(f\) only where \(|A|\) is at most a random multiple of \(n^{-1/16}\), using also the Hölder bound for the midpoint sample of each interval. Brownian occupation density bounds the length of this set by its width times the supremum of Brownian local time over levels, which is finite almost surely. The shift by the random level \(B(1)/2\) is harmless because the supremum is over all levels. Thus \(\|f_k-f\|_2=O_{\mathbb P}(n^{-1/32})\); the specific exponent is not needed, only that it beats \(1/\sqrt{\log k}\).

## Retain the common phase in the second read

Conditional on the source, signed overlaps against the target at all \(k\) shifts are a sum of independent bounded sign rows. Apply the [high-dimensional rectangular CLT](https://arxiv.org/abs/1412.3661) to the \(2k\) signed coordinates (the two signs encode an absolute maximum). Its error tends to zero uniformly over every possible source, with coordinate variance one. The Gaussian field has the exact representation
\[
 Z_k(r/k)=\int_0^1 f_k(x-r/k)\,dW(x),\quad 0\le r<k,
\]
since shifts on the grid permute the signed intervals, and the white-noise increments on those intervals are independent normals. Coupling with the same \(W\) for \(f\), every Gaussian difference at a grid point has conditional standard deviation \(\|f_k-f\|_2\) (twisted shifts preserve Lebesgue norm). The maximum grid difference tends to zero in probability by the Gaussian union bound and the preceding rate.

For fixed \(B\), \(\|f(\cdot-t)-f(\cdot-s)\|_2^2\le C_B |t-s|^{1/4}\): a sign change requires a point in a strip around zero whose width is bounded by the Hölder modulus of \(A\). Use occupation density again; the antiperiodic extension is continuous for \(A\) at the seam. Thus the limiting Gaussian process has a continuous version by Gaussian moments and Kolmogorov continuity. Its grid maximum converges to its supremum. Because the conditional Gaussian approximation to the sign-target maximum is uniform, this convergence holds jointly with the source area, not merely after mixing the second coordinate alone.

This identifies a new root sampling scheme. The random macroscopic root is not replaced by its run count, by a fixed template, or by an independent Gaussian for each shift. The limit retains its Brownian sign geometry and its common source with the gate-area coordinate.
