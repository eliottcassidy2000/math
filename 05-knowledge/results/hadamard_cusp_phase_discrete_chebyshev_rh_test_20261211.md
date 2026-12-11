# An O(X^3/2)-sample crossed-phase criterion for RH

Let K be the Gaussian-smoothed crossed phase of the square cusp. The same argument applies to the marked Dirichlet character phases, setting aside principal characters or including the zeta case separately. The only sampling input is that the real-axis multiplier P(t) has modulus one:
\[
K(x)=(2\pi)^{-1}\int e^{-t^2}P(t)e^{itx}\,dt.
\]
Here is a fully discrete test in the log-scale variable. In every block [j^2,(j+1)^2], j>=2, use m=j^2 Chebyshev nodes, i.e. the affine images of the zeros of T_m. Then RH is equivalent to the sampled bounds
\[
\max_{x\text{ a chosen node in block }j}|K(x)|
 =O_\epsilon(e^{-(1/2-\epsilon)j^2})
 \quad\text{for every }\epsilon>0.
\]
For a primitive nonprincipal character the identical assertion tests the corresponding Dirichlet GRH, using its own marked crossed trace. This is an exact criterion, not a proof of the sampled bounds. It uses X^(3/2)/3+O(X) sample points through height X (up to incomplete final blocks), and does not assume a bounded frequency support.

## Why no high spike can hide between these points

The Gaussian gives the global bound
\[
\|K^{(m)}\|_\infty\le\frac{\Gamma((m+1)/2)}{2\pi}.
\]
Over a block of length L=2j+1 the product of the distances to the m Chebyshev nodes has supremum 2(L/4)^m, by the leading coefficient and sup norm of T_m. The real interpolation remainder (applied separately to real and imaginary parts if needed) is therefore bounded in absolute value by a constant times
\[
(L/4)^m\,\frac{\Gamma((m+1)/2)}{m!}.
\]
Stirling shows that with m=j^2 this is exp(−(log 8−1)j^2/2+o(j^2)). The exponent (log 8−1)/2 is approximately 0.53972, strictly larger than 1/2.

Sample errors are amplified by at most a polynomial factor m^2. An elementary bound suffices: on [-1,1], the cardinal polynomial at a Chebyshev root y is T_m(x)/[(x-y)T_m'(y)]. The quotient in the numerator is bounded by sup |T_m'|<=m^2 by the mean value theorem, and |T_m'(y)|>=m. Thus the sum of absolute cardinal weights is at most m^2. The derivative bound follows, for example, from T_m(cos theta)=cos(m theta) and |sin(m theta)|<=m|sin theta|.

Consequently the sampled bound at epsilon/2 yields the whole-block bound at epsilon; j^2 and x in its block differ by only O(sqrt x). The reverse direction is immediate. The crossed-phase pole criterion then equates the whole-block bound with RH (and with the stated character case). Any approximations to the samples with absolute errors O(e^{-j^2/2}) also give the same test. No exponentially fine mesh or numerical derivative at a sampled point is needed.

The scale is structural: the Gaussian weights suppress frequencies above order sqrt x at the desired probability of error, and a block of length sqrt x needs order x degrees of freedom at that frequency. This statement is a sufficient construction, not a lower bound on all sampling schemes.
