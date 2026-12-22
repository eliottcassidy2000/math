# Exact shift-averaged Huffman surcharge

Combining the [Kraft phase functional](https://github.com/eliottcassidy2000/math/blob/f2a657a0af68b0a678cca7c116df0e553849d6cf/research/erdos-1440-huffman-phase-limit-general-functional.md) and [the phase-root parametrization](https://github.com/eliottcassidy2000/math/blob/058d5c9388008f5081ae0bcdbbd32e84a12e34a1/research/heraclitus-gilbreath-gaussian-square-huffman-unique-extrema.md), one gets the exact average over shifts for arbitrary phase laws, even atomic ones.

Let Y have phase law mu on the circle, L=ln 2, M(v)=E[2^frac(Y+v)], and R(theta) be the limiting Huffman redundancy for Y+theta. Then
```
int R(theta) dtheta = int M(v) ln M(v) dv - 1/2.
```
The excess over the uniform phase constant log2(1/ln 2)-1/2 is therefore exactly (1/L) KL(L M(v) dv || uniform).

For smooth positive density f, write A(v)=E[2^frac(Y+v)-frac(Y+v)] and B(u)=u-2^u. The maximizer in R(theta)=max_u(B(u)+A(theta+u)) is parametrized by u(v)=log2 M(v) and theta(v)=v-u(v). Since M'=L M-f(1-v), theta'=f(1-v)/(L M)>0, making this a degree-one change of variable. Integrate R(theta(v)) against 1-u'(v): the term B(u)u' integrates to zero, while integrating -Au' by parts produces A'u. Thus the integral equals int [B(u)+A+A'u]=int [A-M+M ln M], using A'=L M-1. The means of A and M differ by -1/2. For arbitrary mu approximate with smooth positive densities. The Kraft objective converges uniformly over shifts and thresholds because the periodic kernel g(x)=2^x-x is continuous; M converges almost everywhere because for almost every shift mu puts no atom at the sole discontinuity. Bounded convergence applies.

Strictness follows because the Fourier multiplier of M at mode k has modulus (L^2+4 pi^2 k^2)^(-1/2), so M is constant exactly for uniform mu. Taylor's theorem (second derivative 1/x on [1,2]) bounds the mean excess between 1/4 and 1/2 times the sum, over k!=0, of |mu_hat(k)|^2/(L^2+4 pi^2 k^2). This is a global mean budget, not a pointwise claim for every shift. The cut-transport Jacobian is what turns phase resonance into an entropy penalty. No conclusion about prime-window frequencies is asserted.
