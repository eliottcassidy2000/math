# The signed MRB prime-phase law has a smooth planar density

Take the same-frame random phase model of [the all-prime phase bank](https://github.com/eliottcassidy2000/math/blob/4de7a25883c64a76f678e6117d096eac98f5b77d/research/mrb-all-prime-phase-bank-nonlinear-gaussian-tail.md), with the prime 2 unmarked and $\theta_p=a\varepsilon_p$ on odd primes for fixed nonzero real $a$ and independent fair signs. In particular $a=4\pi$ matches its example. Let $Y=\operatorname{Im}D$. The archived decomposition is
\[
Y=-a\log 2\sum_{p>2}\frac{\varepsilon_p}{p-1}+\operatorname{Im}R(a\varepsilon).
\]
**The characteristic function of the full scalar law, not just its Gaussian tail limit, obeys**
\[
|\mathbb E e^{itY}|\le C_a\exp\!\left(-c_a |t|/\log(2+|t|)\right).
\]
Thus $Y$ has a bounded smooth density with bounded derivatives of every order. The joint result is proved below. This does not assert irrationality of the untwisted constant, or continuity of any infinite Galois action.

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

## The joint law is smooth too: the real channel has a different prime scale

One can retain a second axis, rather than only the scalar imaginary projection. The joint characteristic function of $(\operatorname{Re}D,\operatorname{Im}D)$ satisfies
\[
|\widehat\mu(t_R,t_I)| \le C_a\exp\!\left(-c_a\,L/\log(2+L)\right),
\qquad L=\max(|t_I|,\sqrt{|t_R|}).
\]
In particular the full law has a smooth two-dimensional density, with bounded derivatives of every order. The real channel first appears at order $p^{-2}$, while the imaginary channel starts at $p^{-1}$. This is not the same scaling as the one-dimensional Gaussian tail limit.

**The real singleton coefficient.** Keep the prefix up to $P\ge3$ fixed, let $p>P$, and let $b^R_p$ be the real singleton coefficient in the tail Walsh expansion. Put $\phi_{\rm head}(n)=a\sum_{3\le q\le P}\varepsilon_qv_q(n)/n$. The real coefficient from the $n$th complex exponential is $-g_n\sin(\phi_{\rm head}(n))\sin(av_p(n)/n)$ times the product of the other tail cosines (and the sign $(-1)^n$). Replace the two sines by their arguments, the other cosines by one, and $g_n$ by one. The pointwise error is $O_a(v_p(n)(\log n)^2/n^3)$: the root factor differs by $O(\log n/n)$, and all trigonometric corrections are bounded using the total sum of absolute phases $O_a(\log n/n)$. Summing on multiples of $p^k$, $k\ge1$, makes the error $O_a((\log p)^2/p^3)$, uniformly in the prefix. The leading coefficient is explicit because for distinct odd primes
\[
\sum_{n\ge1}(-1)^n v_p(n)v_q(n)/n^2
 =-\eta(2)/[(p^2-1)(q^2-1)],
 \qquad \eta(2)=\sum_{m\ge1}(-1)^{m-1}/m^2 .
\]
So
\[
 b^R_p=\frac{c_R}{p^2-1}+O_a((\log p)^2/p^3),\qquad
 c_R=a^2\eta(2)\sum_{3\le q\le P}\frac{\varepsilon_q}{q^2-1}.
\]
There is uniform lower separation from zero: the $q=3$ term has magnitude $1/8$, while the sum over all odd integers at least five of $1/(q^2-1)$ is $1/8$ by telescoping, and the prime sum misses at least the composite $q=9$ of weight $1/80$. Hence $|c_R|\ge a^2\eta(2)/80$ across every fixed prefix.

**Two separated prime bands.** Now take $P=A_a L$ with a sufficiently large fixed multiplier. The mixed Walsh norm for the joint direction is $O_a((|t_R|+|t_I|)/P^2)=O_a(1)$, by the same estimate as above (the bound applies to the full complex coefficients). Its real linear angles $t_I b_p+t_R b^R_p$ are uniformly at most $\pi/4$ in magnitude. For $p=Py$ with $1\le y\le2$, these angles equal
\[
 U/y+V/y^2+o_a(1),\qquad U=-a\log 2\,t_I/P,\quad V=c_R t_R/P^2,
\]
uniformly in signs and frequencies as $L\to\infty$. At least one of $|U|,|V|$ has a fixed positive lower bound by the definition of $L$ and the separation of $c_R$. Thus on one of $y\in[1,5/4]$ or $y\in[7/4,2]$ the main angle has modulus bounded below: if it were small at a point in both intervals, the two values of $Uy+V$ would bound both $U$ and $V$ by a fixed multiple of that small threshold. Each band contains $\gg P/\log P$ primes. The conditional cosine product therefore decays exponentially on that scale. The multiplicative Walsh factor is only bounded, so averaging gives the joint bound. Two-dimensional Fourier inversion proves the density assertion.
