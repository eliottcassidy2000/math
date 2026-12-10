# The uniform primorial rate reads the quartic zero abscissa

[Euler's uniform-cutoff argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796866481400389) gives uniform convergence over physical attenuation \(t>0\). Its optimal power of the prime cutoff has an exact interpretation. With the notation of the [physical-gap wheel](prime_wheel_metric_current_dilation_euler_product_20261210.md), let \(F_P\) use all primes \(p\le P\) other than 2 and 5, divided by \(\prod_{p\le P,\ p\nmid10}(p-2)\). Let
\[
 \mathcal E(P)=\sup_{t>0}|F_P(t)-F_\infty(t)|,\qquad
 \beta_\theta=\sup\{\Re\rho:L(\rho,\theta)=0,\ 0<\Re\rho<1\}.
\]
Then the supremal power \(a\) such that \(\mathcal E(P)\ll_\epsilon P^{-a+\epsilon}\) for every \(\epsilon>0\) is **\(1-\beta_\theta\)**. In particular the uniform cutoff law \(\mathcal E(P)\ll_\epsilon P^{-1/2+\epsilon}\) is equivalent to GRH for the quartic character \(\theta=\chi^3\bmod5\). This differs from the sparse \(t\)-exponent of the Möbius-filtered wheel, which reads the quadratic character. No claim is made about survivor-rank thinning or about proving either zero hypothesis.

## Upper bound, with residue canceled before taking the supremum

On \(\Re s\ge0\), let \(H_P(s)=\prod_{p\le P,\ p\nmid10}(1+\theta(p)p^{-s}/(p-2))\); \(H_\infty\) has the analytic expression given by \(L(s+1,\theta)\) times its absolutely convergent Euler correction. On \(\Re s>0\) the wheel transforms have base multiplier \(B_1(s)=(4-2i)2^{-s}\Gamma(s)L(s,\theta)\) times these \(H\)'s.

Suppose \(\beta_\theta<1\). The individual-character truncated explicit formula and the [Dirichlet zero count](https://arxiv.org/abs/2005.02989) give
\[
 \Theta_\theta(x)=\sum_{p\le x}\theta(p)\log p \ll x^{\beta_\theta}\log^2(2x).
\]
Indeed the zero sum truncated at height \(x\) costs \(x^{\beta_\theta}\sum_{|\Im\rho|\le x}1/|\rho|\ll x^{\beta_\theta}\log^2(2x)\); the odd prime powers and squares contribute at most \(O(x^{1/2}\log^2(2x))\). This is the individual nonprincipal-character version of the standard [explicit-formula estimate](https://www.ams.org/mcom/2022-91-335/S0025-5718-2022-03691-7/S0025-5718-2022-03691-7.pdf), bounding the zeros by \(\beta_\theta\) instead of \(1/2\). Here \(\beta_\theta\ge1/2\) by the functional equation and existence of zeros.

For \(s=i\tau\), partial summation with \(\Theta_\theta\) bounds the logarithmic Euler-product tail at \(P\) by \(O((1+|\tau|)P^{\beta_\theta-1}\log(2P))\). One derivative inserts \(\log p\) and costs one more \(\log(2P)\). The difference between the logarithm and its linear prime term and the replacement of \(p-2\) by \(p\) give tails \(O((\log(2P))^j/P)\) for derivative order \(j=0,1\). These statements are uniform on the strip \(0\le\Re s\le1\) with the same stated upper bounds. For \(|\tau|\le C\log P\) the logarithmic tail tends to zero, and the polynomial growth of \(H_\infty\), from its absolutely convergent correction and \(L(s+1,\theta)\), transfers these bounds to \(D_P=H_P-H_\infty\). In particular, near zero \(D_P(i\tau)-D_P(0)=O(|\tau| P^{\beta_\theta-1}\log^2(2P))\).

Subtract \(D_P(0)F_1(t)\) before moving the contour: the Mellin multiplier is now \(B_1(s)(D_P(s)-D_P(0))\), with the simple pole at zero canceled. On \(\Re s=0\), \(|t^{-s}|=1\). Integrating through \(\tau=0\) uses the derivative bound just stated. Away from zero and up to height \(C\log P\), the exponential [Gamma decay](https://dlmf.nist.gov/5.11) absorbs the polynomial in \(\tau\). At greater heights even the trivial finite bound \(H_P(s)=O(P^C)\) and the polynomial infinite bound are enough, by taking the height constant large. This proves uniformly in \(t>0\)
\[
 \mathcal E(P)\ll P^{\beta_\theta-1}\log^2(2P).
\]
The subtracted term is harmless since \(F_1\) is bounded and \(D_P(0)\) has the same bound. If \(\beta_\theta=1\), the previously proved uniform convergence gives the needed trivial upper exponent zero.

## Converse: the constant term alone detects a too-fast rate

If \(\mathcal E(P)\ll P^{-a}\) for some \(0<a<1\), let \(t\downarrow0\). The [continuous edge](prime_wheel_sparse_edge_half_power_and_two_sided_oscillation_20261210.md) has value \(F_1(0)H_P(0)\) or \(F_1(0)H_\infty(0)\), respectively, and \(F_1(0)\ne0\). The limit product is nonzero by absolute convergence of its correction and nonvanishing of \(L(1,\theta)\). Taking the small logarithm of the tail ratio therefore bounds the tail of \(\sum_p\theta(p)/p\) by \(O(P^{-a})\); second-order terms cost \(O(P^{-1})\).

Partial summation now defines \(\sum_p\theta(p)p^{-z}\) holomorphically for \(\Re z>1-a\). Prime power terms of order at least two are holomorphic for \(\Re z>1/2\). Together they analytically continue the Euler logarithm, so \(L(z,\theta)\) is nonzero for \(\Re z>\max(1-a,1/2)\). If \(\beta_\theta>1/2\), any \(a>1-\beta_\theta\) within \((0,1)\) therefore gives a contradiction.

If \(\beta_\theta=1/2\), it remains to exclude powers \(a>1/2\), since prime-square terms are only absolutely convergent above \(1/2\). In this quartic case the prime-square term is \(\tfrac12\sum_p \xi(p)p^{-2z}\) with the **nonprincipal** quadratic character \(\xi=\theta^2\). The fixed-modulus prime number theorem gives conditional convergence locally along \(\Re(2z)=1\), and an analytic branch of this term across a neighborhood of any particular point of that line: locally express it as \(\log L(2z,\xi)\) minus absolutely convergent higher prime powers; \(L(2z,\xi)\) is nonzero on \(\Re(2z)=1\). The order-three and later terms already converge absolutely there. Thus \(a>1/2\) would continue the Euler logarithm across each critical-line zero of \(L(z,\theta)\), contradiction. This proves the claimed sharp exponent also at GRH, without assuming any zero is simple.
