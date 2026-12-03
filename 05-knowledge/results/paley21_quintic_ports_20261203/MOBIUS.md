# A square-root estimate for the outside of a Möbius window in the actual field

Let \(\chi\) be a nontrivial golden character of the order-five ray class group of \(K=\mathbb Q(\zeta_5)\) modulo \((5)\), extended by zero on ideals divisible by the ramified prime. Its four choices have the same induced \(L(s)\). All sums here run over nonzero integral ideals of this fixed field. Define
\[
 W(u)=\exp[-(\log u)^2],\qquad
 I(Y)=\sum_{\mathfrak a}\chi(\mathfrak a)\log N\mathfrak a\,W(N\mathfrak a/Y).
\]
Let \(\mu_K\) be ideal Möbius, zero on ideals divisible by a prime ideal square and \((-1)^j\) on a product of \(j\) distinct prime ideals. For \(X\ge2\) define the actual weighted sum
\[
 T(X)=\sum_{|\log(N\mathfrak d/X)|\le\sqrt{(\log X)/2}}
       \mu_K(\mathfrak d)\chi(\mathfrak d)\,I(X/N\mathfrak d).
\]

**PROVED.** The sum of the absolute values of the omitted *grouped* terms \(|\mu_K(\mathfrak d)\chi(\mathfrak d) I(X/N\mathfrak d)|\) is \(O_\epsilon(X^{1/2+\epsilon})\), unconditionally. The remaining estimate \(T(X)=O_\epsilon(X^{1/2+\epsilon})\) for every \(\epsilon>0\) is equivalent to the fifth-power bound for the true Fibonacci primes. Thus fixed-conductor reciprocity and unsieved ideal summation supply the desired scale throughout the complementary divisor range. It remains to control the signed squarefree-ideal terms *inside* the displayed norm window. The window is in log norm; its multiplicative width grows subpolynomially with \(X\).

**From prime powers to ideals.** Write \(\Lambda_K(\mathfrak p^r)=\log N\mathfrak p\) and zero on other ideals. The convolution \(\mu_K*\log N=\Lambda_K\) and multiplicativity of \(\chi\) give the exact identity
\[
 P(X)=\sum_{\mathfrak a}\Lambda_K(\mathfrak a)\chi(\mathfrak a)W(N\mathfrak a/X)
     =\sum_{\mathfrak d}\mu_K(\mathfrak d)\chi(\mathfrak d)I(X/N\mathfrak d).
\]
For example absolute convergence before grouping follows from \(W(u)\ll u^{-2}\) and absolute convergence of the product of the two unweighted ideal Dirichlet series at 2 with one logarithmic derivative numerator. Grouping by rational norm gives exactly the prime-power stream of \(-L'/L\) used in the fifth differences, including the square-main-term primes.

**A rapidly decaying kernel in both directions.** For every \(0<c<1\),
\[
                     |I(e^v)|\ll_c \exp(-cv^2)\qquad(v\in\mathbb R).
\]
The Mellin transform of \(W\) is \(\sqrt\pi\exp(s^2/4)\), so the inverse Mellin integral for \(I(e^v)\) has integrand \(\sqrt\pi e^{s^2/4}[-L'(s)]e^{sv}\). The whole integrand is entire. The completed fixed primitive Hecke function is entire of order one. Removing its gamma factors by reciprocal gamma functions gives an ordinary \(L\) of order at most one, and differentiation preserves this upper bound. In particular \(|L'(s)|\ll \exp(C(1+|s|)^{3/2})\). Move the contour from 2 to \(-2v\); the horizontal integrals tend to zero for each fixed \(v\). On that line the Gaussian contributes \(\exp(-v^2-t^2/4)\) with \(t=\Im s\), including the translation factor \(e^{sv}\). The remaining growth contributes at most \(\exp(O((1+|v|)^{3/2}))\) times a constant after integration. This proves the assertion. [Hecke completion and order-one input, Thorner–Zaman](https://arxiv.org/abs/1510.08086) · [Identification of the golden factor](../golden_quintic_recursive_colors_20261203/HECKE-BRIDGE.md)

Fix \(0<\eta<c<1\). On the omitted range split the Gaussian bound as \(e^{-(c-\eta)v^2}e^{-\eta v^2}\). The first factor costs at most \(X^{-(c-\eta)/2}\); the second is \(O_\eta((X/N\mathfrak d)^{1+\eta})\) uniformly, since a Gaussian dominates either exponential tail. Summing the latter over ideals gives \(O_\eta(X^{1+\eta}\zeta_K(1+\eta))\). Taking \(c\) close to one and \(\eta\) small proves the outside bound. The argument uses cancellation of the nontrivial ray character within \(I\), before taking absolute values. Applying absolute values to its individual ideals would lose that cancellation.

**Equivalence for the remaining range.** Since \(P(X)\) decays faster than any power as \(X\downarrow0\), a square-root upper bound for \(|P|\) would make its Mellin transform against \(X^{-1-s}dX\) holomorphic on \(\Re s>1/2\). Initially the transform is \(\sqrt\pi e^{s^2/4}(-L'/L)(s)\). Its smoothing multiplier has no zeros, so this gives the entire desired zero-free half-plane. Conversely GRH for this fixed factor bounds \(-L'/L\) on every line \(1/2+\epsilon\) by \(O_\epsilon(\log(3+|t|))\) by local partial fractions. Moving the Gaussian integral to that line proves the square-root-scale estimate for \(P\), hence for \(T\) by the unconditional tails. The functional equation and the [positive fifth-mesh criterion](../prime_transport_fifth_repair_20261203/FIFTH.md) complete the equivalence. No uniform bound for the central sum has been obtained.

Run `python3 -B mobius_check.py` for exact logarithmic coefficients of this ideal convolution at all rational norms through 16384, including composite non-prime-powers and the ramified prime.

## A positive kernel narrows the window to polylogarithmic factors

For this particular character one can put the logarithm on the outer variable. Let \(a(n)\) and \(b(n)\) be the rational-norm coefficients of \(L(s)\) and \(1/L(s)\); both are real integers. Write \(-L'/L=\sum\lambda(n)n^{-s}\). Use the kernel of the actual self-dual completion,
\[
 c=4\pi/5^{7/4},\qquad W_0(u)=2K_0(c\sqrt u),\qquad
 \Theta(t)=\sum_{n\ge1}a(n)W_0(nt).
\]
The field-specific [positive theta theorem](../golden_prime_seams_20261203/PRIME.md) gives \(\Theta(t)>0\) on \(t>0\) and \(\Theta(t)=t^{-1}\Theta(1/t)\). The exponential decay of \(K_0\), \(c>3/4\), and the polynomial coefficient bound prove \(\Theta(t)\ll \exp[-\sqrt{\max(t,1/t)}/2]\). Indeed on \(t\ge1\) the first coefficient and polynomially bounded tail allow any exponent smaller than \(c\), and the symmetry absorbs the extra factor \(t^{-1}\) on \(t\le1\) with a further arbitrarily small loss.

Set \(J_X=[X/(4\log(2X))^2,\ X(4\log(2X))^2]\). Differentiating \(1/L\) gives
\[
 \sum_{n\ge1}\lambda(n) W_0(n/X)
   =-\sum_{d\ge1} b(d)\log d\,\Theta(d/X)
   =-\sum_{d\in J_X} b(d)\log d\,\Theta(d/X)+O_\epsilon(X^\epsilon).
\]
The **absolute** tail bound is unconditional: off \(J_X\), a quarter of \(\sqrt{\max(d/X,X/d)}\) in the exponential contributes \((2X)^{-1}\); the other quarter bounds the sum by \(O_\epsilon(X^{1+\epsilon}\sum_d |b(d)|\log(2d)d^{-1-\epsilon})\). The last series converges by the bound by the absolute ideal Möbius series. The Mellin multiplier of \(W_0\) is \(A^s\Gamma(s)^2\), \(A=5^{7/2}/(2\pi)^2\), which has no zeros and is regular for \(\Re s>1/2\). Its decay at large ordinates supports exactly the contour and Mellin equivalence above. The bound \(O_\epsilon(X^{1/2+\epsilon})\) for this **shorter central sum** is likewise equivalent to the fifth-power bound. This form has a known strictly positive weight on each signed coefficient.

## The contribution of equal norms already has the square-root scale

**PROVED.** There is a constant \(C_b>0\) such that
\[
 \sum_{n\le X}b(n)^2\sim C_b X,\qquad
 \sum_{d\in J_X} b(d)^2(\log d)^2\Theta(d/X)^2
     \sim C_b X(\log X)^2\int_0^\infty\Theta(u)^2du .
\]
Indeed \(b(p)=-\operatorname{tr}\rho(g_p)\) at each good prime, where \(\rho\) is the four-dimensional augmentation representation. The linear Euler coefficient of \(L(s,\rho\otimes\rho)\) is therefore \(b(p)^2\). By the [twenty-element character decomposition](../prime_transport_fifth_repair_20261203/SCOPE.md), \(L(s,\rho\otimes\rho)=\zeta_K(s)L(s)^3\). Hence
\[
 \sum_{n\ge1} b(n)^2 n^{-s}=H(s)\zeta_K(s)L(s)^3.
\]
The local quotient for \(H\) is a polynomial whose constant coefficient is 1 and whose linear coefficient vanishes at every good prime. Its degree and coefficients are uniformly bounded from the degree-four local polynomials of \(1/L\) and the tensor Euler determinants. The product thus converges normally on \(\Re s>1/2\); the single ramified factor is harmless there. Each local quotient is positive at real 1, so \(H(1)>0\). The right side has a simple pole at 1 with positive residue \(C_b=H(1)L(1)^3\operatorname{Res}_{s=1}\zeta_K(s)\) and is regular everywhere else on that line. The Wiener–Ikehara theorem for nonnegative coefficients gives the first asymptotic. Partial summation on compact subintervals of \(d/X>0\) gives the second one; the exponential kernel bound and \(\sum_{n\le y}b(n)^2\ll y\) control both tails by a summable dyadic majorant, also after multiplication by the logarithms. Positivity gives a strictly positive integral.

Put \(w_X(d)=(\log d)\Theta(d/X)\). Squaring the localized sum now shows the following precise residual requirement:
\[
 \sum_{\substack{d<e\\d,e\in J_X}} b(d)b(e)w_X(d)w_X(e)
       \ \le\ C_\epsilon X^{1+\epsilon}\qquad (X\ge2,\ \epsilon>0).
\]
This **one-sided** inequality for unequal norms is equivalent to the fifth-power bound for the actual character. For sufficiency add the known diagonal and take the square root, rescaling \(\epsilon\); for necessity subtract the nonnegative diagonal from the square. No independence assumption on different norm coefficients is justified by reciprocity. The outside terms and the diagonal satisfy the necessary bounds; signed correlations between different norms inside the window are the open term.

Two parts of this off-diagonal already obey the bound in absolute value. For any fixed \(B\), pairs with \(|d-e|\le (\log(2X))^B\) contribute \(O_{B,\epsilon}(X^{1+\epsilon})\). So do pairs with \(\max(d,e)/\gcd(d,e)\le(\log(2X))^B\). Indeed \(|b(n)|\le d_4(n)\ll_\epsilon n^\epsilon\) by the four local inverse roots and multiplicativity, \(w_X\ll\log(2X)\) on \(J_X\), and its upper endpoint is \(O(X\log^2(2X))\). There are at most a polylogarithmic number of first-kind partners per norm. For the second kind write \(d=kr,e=ks\) in lowest ratio with \(r<s\le(\log(2X))^B\). Each such pair of indices has \(O(X\log^2(2X)/s)\) allowable multiples. Summing over the at most \(s\) choices of \(r\) proves the assertion. A bound for the remaining unequal norms would finish the criterion.
