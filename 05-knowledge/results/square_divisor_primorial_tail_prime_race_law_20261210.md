# Consecutive primorial windows have a different mod-four prime race

The [nested-wheel construction](square_divisor_nested_wheel_sign_oscillation_progressions_20261210.md) can choose the sign by excluding selected primes. For the ordinary wheel \(Q(Y)=\prod_{p\le Y}p\), the limiting share \(\nu_{Q(Y)}\) instead tends to \(1/2\) unconditionally. Its next-order fluctuations have a prime-race distribution, conditional on GRH for \(L(s,\chi_4)\) and the linear independence of its positive zero ordinates.

Specifically, in logarithmic measure on the real cutoff \(Y\),
\[
 \boxed{\sqrt Y\big(\nu_{Q(Y)}-\tfrac12\big)
 \ \Longrightarrow\
 \frac16+\sum_{\gamma>0}\Re\!\left(\frac{U_\gamma}{3/2-i\gamma}\right),}
\]
with \(U_\gamma\) independent uniform unit phases for the zeros \(1/2+i\gamma\). In particular both signs occur infinitely often along consecutive primorials under these hypotheses, and the side \(\nu_{Q(Y)}>1/2\) has logarithmic density strictly between \(1/2\) and 1. This describes the limiting root-progression share associated to each wheel, not a finite moving-window estimate on the roots.

## Euler-product reduction

Write \(K_Y,S_Y\) for the two products in the wheel result and
\[
 D(Y)=\sum_{p>Y}\chi_4(p)p^{-2}.
\]
The first-order product expansion there gives \(K_Y-1\sim1/(Y\log Y)\) by the prime number theorem and
\[
 S_Y-1=D(Y)+O(1/(Y^2\log Y)).
\]
The error follows by bounding the \(p^{-3}\) tail and the square of the \(p^{-2}\) tail, again using the prime number theorem. Since \(\nu_Y-1/2=(1-S_Y)/[2(K_Y-1)]\), the unconditional prime number theorem in progressions gives \(\nu_Y\to1/2\). For the scaled law it remains to read the weighted prime tail \(Y^{3/2}\log Y\,D(Y)\).

## The tail filter changes both the mean and the ordinates

Let \(y=\log Y\), and let
\[
 E(y)=y e^{-y/2}\,[\pi(e^y;4,1)-\pi(e^y;4,3)].
\]
Under GRH the mod-four instance of the [Rubinstein–Sarnak mean-square explicit formula](https://www.math.uwaterloo.ca/~mrubinst/publications/Chebyshev.pdf) gives
\[
 E(y)=-1-\sum_{\rho}\frac{e^{i\,\Im(\rho)y}}{\rho}
 \quad\text{in Besicovitch mean square,}
\]
where \(\rho=1/2+i\gamma\) ranges over the zeros with multiplicity, and finite sums converge in that seminorm. The sign convention is 1 mod 4 minus 3 mod 4, so the prime-square contribution is \(-1\).

Partial summation, with the tail excluding primes equal to \(Y\), gives the exact logarithmic-time filter
\[
 Z(y):=Y^{3/2}\log Y\,D(Y)
       =-E(y)+2\int_0^\infty e^{-3v/2}\frac{y}{y+v}E(y+v)\,dv .
\]
The factor \(y/(y+v)\) can be replaced by 1 in Besicovitch mean square. Indeed the formula for \(E\) implies \(\int_{1}^{L}|E(y)|^2dy\ll L\) for large \(L\), so the \(v\)-tails of the filtered \(L^2\) means are dominated by an exponential times \(O((1+v)^{1/2})\). On a bounded \(v\)-interval, split off bounded \(y\) and then bound the factor difference uniformly by \(v/y\). The same reasoning passes finite Fourier approximants through the filter. More explicitly, on a fixed \(v\)-range their limsup mean-square errors are bounded by the original Besicovitch error using translation invariance; control the tail for a given approximant and for \(E\) by their bounded mean-square norms and the exponential weight.

The multiplier at frequency \(\gamma\) is
\[
 -1+\frac{2}{3/2-i\gamma}=\frac{1/2+i\gamma}{3/2-i\gamma}.
\]
It is \(1/3\) at frequency zero. Thus
\[
 Z(y)=-\tfrac13-\sum_\rho
       \frac{e^{i\,\Im(\rho)y}}{3/2-i\,\Im(\rho)}
       \quad\text{in the same seminorm.}
\]
The product reduction shows \(\sqrt Y(\nu_Y-1/2)=-Z(y)/2+o_{B^2}(1)\); the deterministic coefficient tending to one can be moved past the mean-square estimate.

Under linear independence, each finite exponential vector is equidistributed on its torus. The coefficients are square summable by zero counting, so the limit is the displayed random series, convergent in \(L^2\). It is symmetric about \(1/6\), absolutely continuous (convolve the first nonzero arcsine law with the independent tail), and gives positive mass to every open interval. For the last assertion use \(\sum_{\gamma>0}|3/2-i\gamma|^{-1}=\infty\) by the zero-counting asymptotic: a long finite sum can be placed in any target interval with positive probability, and the independent remaining centered tail is small with positive probability by its variance. Hence both sides of zero have positive mass, and symmetry and full support give strictly more mass to the positive side. This is not the standard prime-count race: its mean is \(1/6\), and the zero filter has \(2-\rho\) rather than \(\rho\) in the denominator.
