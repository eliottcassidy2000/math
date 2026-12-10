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


## Log-free upgrade: an entirely rational band

The logarithms can be removed using the exponent integration suggested in the seminar, with the **inverse-power dilation stencil above**. In particular the stencil polynomial annihilates \(1,R^j,R^{2j}\) as functions of stencil index \(j\): its roots as a polynomial in the dilation variable are \(1,R,R^2\), not their reciprocals.

In the same band, set
\[
 G_0(X)=\sum_{X<p<4096X}\frac{\chi_4(p)}{p^2} k(p/X).
\]
This exactly rational comparison, at all sufficiently large integer \(X\), is also a sign criterion for beta GRH. Under GRH it satisfies
\[
 G_0(X)< -0.002\,\frac{X^{-3/2}}{\log X}
\]
eventually. To prove the margin write \(G_0(X)=\int_0^\infty G_u(X)\,du\), where \(G_u\) uses \((\log p)p^{-(2+u)}\) instead of \((\log p)p^{-2}\), and the same band kernel. This is exact because \(\int_0^\infty p^{-u}\,du=1/\log p\). The part \(u\ge1\) is \(O(X^{-2})\) by absolute summation. For \(0\le u\le1\), shift the squared-gate Mellin contour to \(7/4+u\), so the \(L'/L\) argument is still on \(1/4\), and use the prime-square computation uniformly in that compact exponent range. It gives the main coefficient \(-\frac12 B(3/2+u,3)\prod_{j=0}^2(1-R^{-3/2-u-j})\) and oscillatory coefficients bounded absolutely using the factors \(B(2+u-\rho,3)\prod_{j=0}^2(1-R^{\rho-2-u-j})\), all times \(X^{-3/2-u}\). The absolute zero bounds are summable uniformly in that range. After integration, \((\log X)X^{-u}\,du\) selects \(u=0\) for both the continuous main coefficient and the summed upper bound on oscillations. The uniform prime-square and prime-power remainders are smaller after integration. Thus exactly the same \(>0.0026\) coefficient budget gives the asserted log-free margin.

For the converse, the Mellin transform has the same multiplier but the prime series is \(\sum_p\chi(p)p^{-(2-s)}=\log L(2-s,\chi)-\) a prime-power series holomorphic when \(\Re s<3/2\). An off-line zero now causes a nonremovable logarithmic singularity, and the multiplier is nonzero there. On the real axis near a putative convergence boundary the continuation of \(\log L\) is holomorphic since \(L>0\). Finally \(G_0'(X)=O(X^{-2})\) by differentiating the fixed dilation combination of log-free squared tails (the endpoint derivative is zero). Thus an eventual nonpositive sign at integer \(X\) gives the real \(O(X^{-2})\) upper envelope needed for the same Landau argument.


## Shorter exact band: \(X<p<26X\)

Combining the seminar's sharper zero budget with non-geometric knots shrinks the rational gate to \(26X\). Use
\[
 (\lambda_i)=(1,9,21,26),\qquad
 (a_i)=(1,-125/51,10/3,-32/17),\qquad
 k_{26}(t)=\sum_{i=0}^3 a_i (1-\lambda_i/t)_+^2 .
\]
The three identities \(\sum_i a_i\lambda_i^j=0\) for \(j=0,1,2\) follow by integer arithmetic. The negative divided difference proves that \(k_{26}\) is positive exactly on \(1<t<26\). For \(M(s)=\sum_i a_i\lambda_i^{-s}\), the non-leading terms have total modulus at most
\[
 \frac{125}{51\cdot9}+\frac{10}{3\cdot21}+\frac{32}{17\cdot26}<0.504
 \qquad(\Re s\ge1).
\]
Thus the shortened multiplier cannot discard any off-line zero, even though its knots do not form a geometric progression.

For the refined zero budget write \(x=(3/2)^2+\gamma^2>12\) from the bound \(\mathfrak S<1/6\). Then
\[
 |B(2-\rho,3)|=\frac2{x}\sqrt{\frac{x}{(x+4)(x+10)}}.
\]
The square root decreases for \(x\ge12\) (its squared derivative has sign \(40-x^2\)), so the sum of all weights is \(<\sqrt{3/88}/3\). Consequently the conditional margin coefficient for \(k_{26}\) is at least
\[
 \frac8{105}M(3/2)-\frac{\sqrt{3/88}}3\sum_i |a_i|\lambda_i^{-3/2}
   > 0.00069 .
\]
For exact arithmetic checks one can bracket \(M(3/2)\) in \((0.92966225,0.92966226)\) and the absolute sum in \((1.13961326,1.13961327)\) by squaring rational square-root brackets. The preceding log-removal proof applies unchanged, giving eventual negativity with margin \(0.0006\,X^{-3/2}/\log X\) under GRH. Thus the exact rational criterion only needs primes in \((X,26X)\), while the Mellin converse remains valid.
