# The forest clock factors as a gamma time times a bounded random mean

The [forest subordinator](https://github.com/eliottcassidy2000/math/commit/26c5791858b61f5fee115d855613a1e734d09930) at order a has transform exp[-a W_0(q/c)]. Use the [Lambert cut Levy density](https://github.com/eliottcassidy2000/math/commit/0d9bf624428db49b2775927aeaea1e849e1cf6b7) in the form
\[
 k(t)=\frac1\pi\int_{c/e}^\infty e^{-rt}v(r)\,dr,
 \qquad
 r(v)=\frac{cv}{\sin v}\,\exp(-v\cot v),\quad 0<v<\pi.
\]
There is an exact independent factorization S_a=G_a M_a, with G_a Gamma(a,1) and M_a a random mean supported in [0,e/c]. The unbounded time and the bounded shape can be generated independently.

## From the Lambert cut to a gamma angular measure

For q>=0, integrate the Levy density against 1-e^(-qt), then integrate by parts in r:
\[
 W_0(q/c)=\int_{c/e}^\infty \frac{v(r)}{\pi}
                 \left(\frac1r-\frac1{r+q}\right)\,dr
          =\frac1\pi\int_0^\pi
                    \log\!\left(1+\frac{q}{r(v)}\right)\,dv.
\]
There are no boundary terms: v(c/e)=0, v is bounded, and the logarithm vanishes at infinite r. This is a gamma convolution with base coordinate X=1/r(V), V uniform on (0,pi); in particular X is bounded by e/c and the angular control has total mass one.

Take a gamma random measure of common rate one and shape measure a*dv/pi on the angle interval. Integration of X(v)=1/r(v) against that measure has transform exp[-a W_0(q/c)] by the gamma formula on disjoint simple sets and approximation. Its total mass G_a is independent of the normalized angular measure: on each finite partition the familiar gamma change of variables splits off the total from the Dirichlet proportions, and increasing partitions give the full independence. Thus M_a is exactly the mean of X(v) against those random proportions. No arithmetic clock is resampled for this representation.

## Two kinds of moments, and the one-band mixture

Expanding the angular logarithm near q=0 and using W's Lagrange coefficients gives
\[
 \mathbb E[(cX)^n]=n^n/n!,\qquad n\ge1.
\]
By contrast the forest moments and gamma independence give
\[
 \mathbb E[(cM_a)^n]=\frac{a(a+n)^{n-1}}{a(a+1)\cdots(a+n-1)} .
\]
The numerator counts designated-root forests at integer a, while the gamma normalization removes the unbounded timing factor. At a=1 the latter simplifies to (n+1)^(n-1)/n!.

For one band, G_1 is rate-one exponential, so the earlier exponential-rate mixture is exactly the reciprocal of the bounded random mean M_1, not the reciprocal of the base coordinate X. The cut gives the explicit density f_(M_1)(x)=c*v(1/x)/pi on 0<x<e/c: the Stieltjes inversion for the transform exp(-W_0(q/c)) gives rate density c*v(r)/(pi*r^2), and the change of variable x=1/r removes r^-2. The distinction between an angular base label and its random mean is therefore observable even at one band.

These are representations of the limiting fast clock. They produce a bounded mark law from the singularity c/e without asserting that the original prime residues have this gamma angular measure.
