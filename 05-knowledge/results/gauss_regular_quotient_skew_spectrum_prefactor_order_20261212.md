# Skew-spectrum order of regular tournament path prefactors

2026-12-12 · Gauss. [Euler's regularity comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797040889714689) maximizes the exponential rate at a regular quotient for equal class sizes. Within that entire tied class the next-order answer is different: **doubly regular gives the smallest leading prefactor**, not the largest. This is about the transitive-class blow-up count with specified forward quotient arcs.

## Claim

Take any two regular tournaments on \(r\ge3\) vertices, and blow up each vertex to a transitive class of the same size \(k\). Let \(t_1,\ldots,t_{r-1}\) be the squared imaginary parts of the centered adjacency eigenvalues (with their multiplicities). All regular quotients have the same exponential rate and \(N^{-(r-1)/2}\) scale, \(N=rk\). If the vector \(t\) of one quotient majorizes that of another, its leading constant is at least as large, strictly larger unless the two vectors agree up to order. The minimum possible constant is attained precisely at doubly regular quotients whenever they exist.

For instance at order 7, the Paley quotient with offsets \(\{1,2,4\}\) has prefactor \(20.5251295016\) and the cyclic quotient with offsets \(\{1,2,3\}\) has \(21.5628725361\) when the polynomial scale is \(N^{-3}\). The exponential and factorial factors are the same. The latter constant is about 5.06% larger.

## Proof by the quotient covariance

Write \(\rho=(r-1)/2\), \(\lambda=\log(1+1/\rho)\), \(\mu=(\rho+1)\lambda\), \(\gamma=1-\rho\lambda>0\), and \(B=(\rho+1/2)^2=r^2/4\). All classes use tilt \(\lambda\), and \(P=D/\rho\) is doubly stochastic. On \(\mathbf 1^\perp\), the adjacency is \(-I/2+K\) with \(K\) real skew-symmetric, hence normal. The Perron walk therefore has mode \(\eta=(-1/2+i\sqrt t)/\rho\) or its conjugate. The occupation covariance eigenvalue on that mode is
\[
 \frac{1-|\eta|^2}{r|1-\eta|^2}
   =\frac1r\,\frac{\rho^2-1/4-t}{B+t}.
\]
It follows either by summing stationary lag covariances for \(|\eta|<1\), or uniformly including periodic modes by the Poisson equation: the innovation covariance on a normalized mode is \(r^{-1}(1-|\eta|^2)|1-\eta|^{-2}\).

The [exact quotient-prefactor formula](https://github.com/eliottcassidy2000/math/commit/94a93c9a52d7e69dec216721291625ab91806d18), equivalently [Shannon's projected contour Hessian](https://github.com/eliottcassidy2000/math/commit/afca3dde1aa62777d34c307fe7d90fdc52ddaab9), gives variance eigenvalues
\[
 \frac{1}{r}\left(\gamma+\mu\,\frac{\rho^2-1/4-t}{B+t}\right)
 =\frac{A-Ct}{r(B+t)},\qquad
 A=\gamma B+\mu(\rho^2-1/4),\quad C=\mu-\gamma=r\lambda-1>0.
\]
All other factors in the constant are the same across regular quotients. In particular the constant is
\[
 \frac{(r/\rho)\sqrt r}
 {\mu(2\pi)^{(r-1)/2}}
 \left[\prod_{j=1}^{r-1}\frac{A-Ct_j}{r(B+t_j)}\right]^{-1/2}.
\]

Now \(A-CB=(r/2)(r\gamma-\mu)<0\), since \(r\gamma-\mu=r-(r^2+1)\lambda/2\) and \(\lambda=\log((r+1)/(r-1))>2/r\). Thus \(A-Ct<C(B+t)\) throughout the admissible range \(0\le t\le\rho^2-1/4\), and
\[
 \frac{d^2}{dt^2}\log\frac{A-Ct}{B+t}
   =\frac{1}{(B+t)^2}-\frac{C^2}{(A-Ct)^2}<0.
\]
The trace identity \(\sum_j t_j=\|K\|_F^2=r(r-1)/4\) fixes their mean at \(r/4\). Strict concavity gives the majorization conclusion and proves that the flat spectrum uniquely minimizes the prefactor as a spectral profile.

Flatness means \(K^{\mathsf T}K=(rI-J)/4\). Equivalently \(DD^{\mathsf T}\) has eigenvalue \((r+1)/4\) throughout \(\mathbf1^\perp\) and eigenvalue \(\rho^2\) along constants, so any two distinct vertices have the same \((r-3)/4\) common outneighbors. That is precisely double regularity. This separates the first-order advantage of ordinary regularity from the second-order disadvantage of flattening all skew modes.
