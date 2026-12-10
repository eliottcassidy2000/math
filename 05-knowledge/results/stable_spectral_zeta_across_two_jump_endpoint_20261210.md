# Quantitative rare-jump tails continue stable spectral zeta past both endpoints

The [spectral-zeta Mellin calculation](stable_bridge_spectral_zeta_two_sided_mellin_20261210.md) obtains one-sided endpoint limits at \(-2\) and \(-1\) for the ordinary and reflected zeta functions, respectively. Those limits can instead be made actual holomorphic values. For \(0<\alpha<2\), put
\[
 \eta_\alpha=\frac{1}{3+6\alpha},\qquad
 c=\frac{\Gamma(1+\alpha)\sin(\pi\alpha/2)}{\pi}.
\]
Then the ordinary spectral zeta continues meromorphically to \(\Re s>-2-\eta_\alpha\), with no singularities there other than the leading Weyl pole; the reflected spectral zeta continues holomorphically to \(\Re s>-1-\eta_\alpha\). In particular
\[
 Z(-2)=\frac{c^2}{\alpha(1+2\alpha)},\qquad
 Z_J(-1)=\frac c\alpha.
\]
The method quantifies the Poisson split rather than interchanging the rare-jump asymptotic with analytic continuation.

## A growing cutoff inside the rare-event scale

For a large threshold \(x\), let \(\kappa=2\alpha/(3+6\alpha)\), \(h=x^{1-\kappa}\) and \(b=x^{1-\kappa/2}\). Split the real stable process \(X\) on unit time into the jumps larger than \(h\) and the centered independent small-jump martingale \(Y\). The large-jump count is Poisson of mean \(O(h^{-\alpha})\), with normalized size density bounded by \(O(h^{-1})\).

A tilt at \(\theta=h^{-1}\) gives
\[
 \log\mathbb E e^{\theta Y_1}
 =2c\int_0^h(\cosh(\theta v)-1)v^{-1-\alpha}\,dv=O(h^{-\alpha}),
\]
since \(\cosh(\theta v)-1\le C(v/h)^2\). With both signs, the exponential maximal inequality gives \(\Pr(\sup_t |Y_t|>b)=O(e^{-c_0 b/h})\). This error also holds in sup norm as an endpoint density for the bad small path: split into independent half-paths, one of which must have its own increment supremum \(>b/2\); the other half has a uniformly bounded density by Fourier inversion, since removing the large-jump measure changes the characteristic exponent by \(O(h^{-\alpha})\). Convolution with any independent large jumps preserves this uniform density bound.

For the reflected reading \(V=\sup_t |2X_t-X_1|\), at just one large jump of size \(v\) the reading differs from \(|v|\) by \(O(b)\) on the good small path. The relative threshold error is \(O(b/x)\); the Poisson zero-count factor costs \(O(h^{-\alpha})\); the absolute error for two or more jumps is \(O(h^{-2\alpha})\). Thus with \(\delta=\kappa/2\),
\[
 \tfrac12\Pr(V>x)=\frac c\alpha x^{-\alpha}+O_\alpha(x^{-\alpha-\delta}).
\]
Here \(\alpha(1-2\kappa)\ge\delta\).

## Endpoint conditioning costs a second jump

Let \(\mu(R>x)=p_1(0)\Pr(R>x\mid X_1=0)\) be the density-weighted full bridge range. A good small path with zero or one large jump cannot make a returning bridge exceed \(x\): the lone jump is forced to have size at most \(b\) by the endpoint constraint. Three or more large jumps have total endpoint density \(O(h^{-1-3\alpha})\) since the sum density conditional on the count is bounded by the supremum of one normalized large jump density. With precisely two, take the first size \(v\) and force the second to be \(-v-Y_1\). Between the jump times the path lies within \(O(b)\) of \(v\), and elsewhere within \(O(b)\) of zero. The times are distinct almost surely. Thus the range threshold is \(|v|>x+O(b)\), both jumps then exceed \(h\), and in the integral over that domain the two intensity densities are \(c^2|v|^{-2-2\alpha}(1+O_\alpha(b/x))\). Ordered jump times contribute \(1/2\), and the probability mass of good small paths is \(1-O(e^{-c_0 b/h})\). The Poisson zero-count factor again has relative error \(O(h^{-\alpha})\). Consequently
\[
 \mu(R>x)=\frac{c^2}{1+2\alpha}x^{-1-2\alpha}
           +O_\alpha(x^{-1-2\alpha-\delta}),
\]
because \(\alpha-\kappa(1+3\alpha)=\delta\) by the choice of cutoff. The same proof on sampled meshes multiplies the leading two-jump term by the different-cell probability; the density error estimate is unchanged.

## Heat trace and Mellin continuation

Since \(\delta/\alpha=\eta_\alpha\), integrating the bridge-range tail to get its clipping loss, and substituting \(x=u^{-1/\alpha}\), yields
\[
 \operatorname{Tr}e^{-uA}
 =p_1(0)u^{-1/\alpha}-\alpha/4
  +\frac{c^2}{2\alpha(1+2\alpha)}u^2+O_\alpha(u^{2+\eta_\alpha}),
\]
\[
 \operatorname{Tr}(J e^{-uA})
 =1/2-(c/\alpha)u+O_\alpha(u^{1+\eta_\alpha}).
\]
Use the exact placement identities and the previously computed bridge mean \(p_1(0)\mathbb E R=\alpha/4\). The Mellin representations divided by \(\Gamma(s)\) now admit continuation on the stated strictly larger half-planes by subtracting all displayed small-time terms on \((0,1]\); the large-time integrals decay exponentially. For the ordinary trace the coefficient of \(u^2\) produces a simple pole of the heat Mellin transform at \(-2\), canceled by the zero of \(1/\Gamma(s)\) with derivative \(2\) there. For the reflected trace the coefficient of \(u\) gives the value at \(-1\) because that derivative is \(-1\). This is an exact special-value result for the stable comparison generator and is not a claim about zeros or special values of the arithmetic Artin functions.
