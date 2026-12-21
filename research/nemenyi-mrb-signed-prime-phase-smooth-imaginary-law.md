# The imaginary MRB prime-phase law has a smooth density

Take the same-frame random phase model of [the all-prime phase bank](https://github.com/eliottcassidy2000/math/blob/4de7a25883c64a76f678e6117d096eac98f5b77d/research/mrb-all-prime-phase-bank-nonlinear-gaussian-tail.md), with the prime 2 unmarked and $\theta_p=a\varepsilon_p$ on odd primes for fixed nonzero real $a$ and independent fair signs. In particular $a=4\pi$ matches its example. Let $Y=\operatorname{Im}D$. The archived decomposition is
\[
Y=-a\log 2\sum_{p>2}\frac{\varepsilon_p}{p-1}+\operatorname{Im}R(a\varepsilon).
\]
**The characteristic function of the full scalar law, not just its Gaussian tail limit, obeys**
\[
|\mathbb E e^{itY}|\le C_a\exp\!\left(-c_a |t|/\log(2+|t|)\right).
\]
Thus $Y$ has a bounded smooth density with bounded derivatives of every order. This does not assert joint smoothness in the complex plane, irrationality of the untwisted constant, or continuity of any infinite Galois action.

## Condition on a prime prefix but keep the nonlinear coupling

Fix all signs up to $P$. On the remaining signs expand the bounded residual into Walsh monomials $\varepsilon_S=\prod_{p\in S}\varepsilon_p$. Write
\[
Y=y_0+\sum_{p>P} b_p\varepsilon_p+H(\varepsilon),\qquad
H=\sum_{|S|\ge2}h_S\varepsilon_S.
\]
The single-prime derivative estimate of the all-prime bank gives, uniformly in the fixed prefix,
\[
 b_p=-a\log 2/(p-1)+O_a(\log p/p^2).
\]
Indeed a singleton Walsh coefficient of the residual is the conditional expectation of its half-difference in the named sign, bounded by $|a|$ times the derivative bound. Constants may depend on the fixed nonzero $a$, never on the prefix.

For $r=|S|\ge2$, the contribution from the $n$th radical to its coefficient is bounded by $e^{1/e}|a|^r\prod_{p\in S}v_p(n)/n^r$. To see this, expand the tail exponential as a product of $\cos(a v_p(n)/n)+i\varepsilon_p\sin(a v_p(n)/n)$; each named prime selects its sine and the other factors have modulus at most one. The subtracted linear term has no coefficient of this order. Summing over $n$ using valuation indicators gives
\[
 |h_S|\le e^{1/e}|a|^r\zeta(r)\prod_{p\in S}(p^r-1)^{-1}.
\]
Hence $\|H\|_{\mathrm{Walsh},1}\ll_a P^{-2}$: bound each factor by $(p^2-1)^{-1}$, sum products by the exponential series in $\sum_{p>P}(p^2-1)^{-1}=O(P^{-1})$, and start at order two. This bound is independent of the prefix. The residual is represented by this expansion, since finite sums are Walsh polynomials, the original residual converges uniformly, and the coefficient estimates for the constant, singleton, and mixed parts are summable. The separately displayed leading linear series is only conditionally convergent almost surely.

## Entire characteristic function without pretending the tail is independent

The Walsh $\ell^1$ norm is submultiplicative, because multiplication of monomials is symmetric difference. Thus $\|e^{itH}\|_{\mathrm{Walsh},1}\le\exp(C_a|t|/P^2)$. Choose $P=A_a|t|$ for large $|t|$ with $A_a$ fixed so that $|tb_p|\le\pi/4$ throughout the tail. For any finite $S$,
\[
 \mathbb E\!\left[\varepsilon_S e^{it\sum_{p>P}b_p\varepsilon_p}\mid\text{prefix}\right]
 =\left(\prod_{p>P}\cos(tb_p)\right)\prod_{p\in S}i\tan(tb_p).
\]
All the tangent factors have modulus at most one. The formula follows first for finite tails and then by square summability of $b_p$ and independence. Consequently the entire conditional characteristic function is bounded by the linear cosine product times $\exp(C_a|t|/P^2)$, **not** by that product plus a polynomial-size error.

On $P<p\le2P$, the uniform first-prime estimate gives $|b_p|\gg_a P^{-1}$ for sufficiently large $P$. The prime number theorem supplies $\gg P/\log P$ primes in this interval. Using $\cos x\le e^{-c x^2}$ on $[-\pi/4,\pi/4]$ alone yields the stated bound uniformly in the prefix, and averaging preserves it. Each power of $|t|$ times the characteristic function is integrable, proving the assertions by Fourier inversion.

The comparison with the [Gaussian homogenization route](https://hexagonmath.org/2612.05537v1) is precise here: keep the *named* linear factors, then pay for interaction in a multiplicative Walsh norm before averaging. A mere uniform nonlinear tail error is sufficient for weak Gaussian convergence but would not give this Fourier decay.
