# A positive compact prime band gives a strict beta-GRH sign test

The [squared prime-tail sign criterion](beta_grh_squared_prime_tail_eventual_sign_20261210.md) can be made finite on a fixed multiplicative band, without losing its sign margin. A three-tap-order dilation filter removes the entire far polynomial tail; its kernel stays **nonnegative**, so the sign is still a comparison of two positive prime weights.

Let \(R=16\), write \(D_R f(X)=f(RX)\), and define
\[
 G(X)=\prod_{j=0}^2(1-R^{-j}D_R)\,F(X),\qquad
 F(X)=\sum_{p>X}\frac{\chi_4(p)\log p}{p^2}(1-X/p)^2.
\]
Equivalently
\[
 G(X)=\sum_{X<p<R^3X}\frac{\chi_4(p)\log p}{p^2}\,k(p/X),
 \qquad
 k(t)=\left[\prod_{j=0}^2(1-R^{-j}D_R)\,
                   (1-X/p)_+^2\right]_{p/X=t}.
\]
Then \(k>0\) in the interior of its band and \(k=0\) outside. GRH for \(\beta(s)\) is equivalent to \(G(X)\le0\) eventually; under GRH there is a strict margin \(G(X)<-0.002X^{-3/2}\) for all sufficiently large \(X\). The same equivalence holds for the **integer** cutoffs with each logarithm replaced by a rational approximation within \(X^{-2}\).

## Why the canceled tail is still a positive weight

For \(p\ge R^3X\) every term in the four-point dilation stencil is on the same quadratic branch; each monomial \(X^j\) is killed by one of the factors. For \(p\le X\) every term is zero. To see the sign inside, take the third divided difference of \(h(\lambda)=(1-\lambda/t)_+^2\) at the four ordered knots \(1,R,R^2,R^3\). The filter is a **negative** constant times this divided difference: both have the same four-point quadratic annihilation, and their first coefficients have opposite signs. The distributional third derivative of \(h\) is \(-2t^{-2}\delta_t\). The divided difference of a truncated quadratic is nonpositive because it integrates that derivative against the nonnegative quadratic B-spline on the four knots. The B-spline is strictly positive in the interior; equivalently this follows from the simplex formula for divided differences by smoothing the point mass and then taking a limit. Thus the signed filter on the tail produces a positive band weighting.

## Quantitative line-zero margin

Write \(a_j=R^{-3/2-j}\) for \(0\le j\le2\). The prime-square main term in the earlier proof is \(-\frac8{105}X^{-3/2}\); its multiplier here is \(\prod(1-a_j)>0\). On GRH each oscillatory exponential has multiplier of absolute value at most \(\prod(1+a_j)\). The bound in the squared-gate proof therefore gives
\[
 G(X)\le X^{-3/2}\left[
   -\frac8{105}\prod_{j=0}^2(1-a_j)
   +\frac1{3\sqrt{22}}\prod_{j=0}^2(1+a_j)+o(1)\right].
\]
For \(R=16\) the three \(a_j\)'s are \(1/64,1/1024,1/16384\). The difference between the positive square contribution and the upper oscillation bound is greater than \(0.0026\), proving the stated margin.

## Converse and finite arithmetic

In the Mellin transform on \(X\ge1\), the dilation filter multiplies the earlier pole-bearing term by \(\prod_{j=0}^2(1-R^{-s-j})\), up to entire terms from the finite lower interval. This multiplier has no zeros at \(\Re s>0\); in particular no zero \(\rho\) with \(\Re\rho>1/2\) is lost at \(s=2-\rho\). The same absence of real singularities below \(3/2\) and the same Landau argument force GRH from the eventual band sign. For integer cutoffs the logarithm approximation changes \(G(X)\) by \(O(X^{-3})\), since the compact kernel is bounded and \(\sum_{p>X}p^{-2}\le 1/(X-1)\). Extending a one-sided bound from integer to real \(X\) costs \(O(X^{-2}\log X)\), by differentiating the original fixed dilation combination of the squared gates. This error is absorbed by \(C X^{-5/3}\) before applying Landau. Thus the larger of two finite rational sums, using only primes in the fixed band \(X<p<4096X\), decides the stated eventual test. This does not prove that the comparison independently has the favorable sign.
