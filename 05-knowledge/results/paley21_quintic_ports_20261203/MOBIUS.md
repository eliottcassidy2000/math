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
