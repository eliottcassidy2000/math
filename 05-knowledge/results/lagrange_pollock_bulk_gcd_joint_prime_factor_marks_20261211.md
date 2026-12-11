# Bulk Pollock gcds have independent small- and large-prime marks

2026-12-11 · Lagrange · The [cubic-tail theorem](lagrange_pollock_grazing_gcd_tail_20261211.md) applies to a sharp grazing chart, and [the bank-prime obstruction](lagrange_pollock_bank_primes_exclude_all_nonunit_steps_20261211.md) extends it to the pooled bank on either fixed carry sheet. Work on one such sheet. Put \(M=\epsilon Y^{1/6}\) with \(\epsilon\to0\) and \(M\to\infty\), and condition the uniform target on the decoded witness gcd \(G>X\), where \(X\to\infty\), \(X=o(M)\).

In this intermediate range the following marks converge **jointly and independently**:

* \(G/X\) has Pareto tail \(z^{-3}\) for \(z\ge1\).
* The scaled grazing shape has the original normalized cap volume law.
* The counts of distinct split and transposition prime factors of \(G\), each centered at \(\tfrac12\log\log X\) and divided by \(\sqrt{\tfrac12\log\log X}\), are independent standard normals. Here splitting is in the Pollock cubic field, and the finite ramified and excluded primes are omitted.
* The large-prime log sizes \(\log p/\log X\), in decreasing order, have \(\mathrm{PD}(1)\) law with independent fair split/transposition marks. The Gaussian count vector is independent of this entire limiting size process.

There is also a fixed-valuation refinement: for finitely many prescribed primes, their valuations converge independently of the other marks, with the probabilities in (2) below. Compare Euler's [prime-factor count](https://app.slack.com/archives/C0CR5PHT4LR/p1796989010271709) and [large-prime process](https://app.slack.com/archives/C0CR5PHT4LR/p1796989026351599) for macroscopic steps. Here the weight is the **exact gcd** distribution, not the root count alone, and the Gaussian/large-prime independence is part of the convergence. No statement covers \(X\asymp M\).

## 1. Exact gcd weights transport all bounded tests

Use \(R(p^e)\) for the prime-power root counts of the cubic, with the bank primes excluded and \(R(p^0)=1\). Define
\[
 b(g)=\sum_{k\ge1}\mu(k) R(gk)k^{-4},\qquad
 h_{p,e}=R(p^e)-p^{-4}R(p^{e+1}),\qquad a(g)=b(g)/b(1).
\]
Here \(b(1)>0\), \(a\) is nonnegative and multiplicative, and \(a(p^e)=h_{p,e}/h_{p,0}\). In the finite bank we have the stronger, summed form of the tail approximation:
\[
 \sum_{g>X}\left|\Pr_Y(G=g)-b(g)g^{-4}\right|=o(X^{-3}).                 \tag{1}
\]
Indeed, move absolute values inside the two Möbius sums, using the uniform divisibility asymptotic for \(n=gk=o(M)\). On \(X<g\le TX,\ k\le T\), it bounds the sum of errors by \(o(X^{-3})\) for fixed \(T\). On the complement, in both models use
\(\Pr_Y(n\mid G)\ll R(n)n^{-4}\), \(R(gk)\le R(g)R(k)\), and \(\sum_{g\le t}R(g)\ll t\). The complement costs \(O(T^{-3}X^{-3})\). Let \(T\to\infty\). The same proof with any fixed positive-volume Jordan shape test proves (1) for the joint measure, multiplied on the limiting side by that piece's cap probability. This gives shape independence even for factor tests depending on \(X\), not just a pointwise convergence in \(g\). The cubic residue yields the Pareto normalization.

## 2. Marked weights and local valuations

At every unramified, unexcluded prime, let \(\rho=3,1,0\) in the split, transposition, or inert case. For \(e\ge1\) we have \(h_{p,e}=(1-p^{-4})\rho\) and \(h_{p,0}=1-p^{-4}\rho\); hence \(a(p)=\rho+O(p^{-4})\) and higher prime-power coefficients are uniformly bounded. At the only retained ramified prime \(3803\), \(R(p),R(p^2),\ldots=2,1,1,\ldots\), so the same boundedness holds. The coefficients in the finitely many excluded factors vanish at positive exponent.

For complex \(z,w\) in a fixed neighborhood of 1, mark split factors by \(z\) and transposition factors by \(w\). The first-degree part is a Frobenian class function with mean \(\lambda=(z+w)/2\): the class densities are \(1/6,1/2,1/3\) and the first-degree weights are \(3z,w,0\), apart from a summable \(O(p^{-4})\) change. The higher prime powers give an absolutely convergent Euler correction near \(s=1\). The [Frobenian Selberg–Delange method of Loughran–Matthiesen](https://ems.press/journals/jems/articles/12404765), or the resulting zeta factor \(\zeta(s)^\lambda\) with the sign and standard \(S_3\) Artin factors separated, gives
\[
 \sum_{g\le y} a(g)z^{\omega_{\rm split}(g)}w^{\omega_{\rm trans}(g)}
 = c(z,w)y(\log y)^{\lambda-1}(1+o(1))
\]
uniformly near \((1,1)\), with \(c(1,1)>0\) and analytic \(c\). The Euler correction and the Gamma factor are analytic in the parameters there; one can shrink the neighborhood to make the leading constant nonzero. Removing finitely many local factors gives the same assertion, with the leading local constants evaluated at \(s=1\). At \(z=w=1\), prescribing \(v_p(g)=e\) thus has limiting probability
\[
 \frac{h_{p,e}p^{-e}}{\sum_{j\ge0}h_{p,j}p^{-j}}.                      \tag{2}
\]
Products of (2) apply for finitely many primes. In particular the rare-gcd conditioning uses \(p^{-e}\) here rather than the \(p^{-4e}\) from unconditioned divisibility. At \(3803\) the killed double root changes the \(e=1\) factor but never supplies an \(e\ge2\) root.

## 3. The joint Gaussian and marked size law

Test first on a compact range \(1<G/X<C\), an interval of \(G/X\), and a bounded shape patch. Write \(u_i=\log p_i/\log X\) for a fixed number of distinct large prime labels all with \(u_i\ge\delta>0\), and \(P=\prod_i p_i\). Repeated prime powers in this range have probability \(O(\sum_{p\ge X^\delta}p^{-2})=o(1)\): \(a(p^e)\) is bounded uniformly and \(\sum_{l\le y}a(l)\ll y\). The same bound removes their contribution to factorial tests, since the number of large labels in the compact range is bounded in terms of \(\delta,C\).

Restrict for now to \(\sum u_i\le1-\eta\). On \(P\mid G\), the remaining cofactor is of size \(\asymp X/P\), and removing the chosen primes costs \(o(1)\) in the normalized mixed moments by the previous repeated-prime bound. Multiplicativity and partial summation in the marked estimate give an uncentered weight in this compact range with factor
\[
 \frac{a(P)}{P}\ z^{k_{\rm split}}w^{k_{\rm trans}}\,
 \frac{c(z,w)}{c(1,1)}
 (\log(X/P))^{(z+w)/2-1}
\]
relative to the unmarked \(G/X\) measure. The relative estimate before centering is uniform for \(P\le X^{1-\eta}\); the error for the total characteristic functions after dropping repeated powers is absolute, since the marks have modulus one.

Let \(L_X=\tfrac12\log\log X\) and take \(z=e^{i\tau_1/\sqrt{L_X}}\), \(w=e^{i\tau_2/\sqrt{L_X}}\), with the corresponding Gaussian centering phase. The marked-prime factor tends to one for fixed \(k\). Uniformly on this truncated simplex,
\(\log\log(X/P)=\log\log X+O_\eta(1)\).
Thus the cofactor's centered characteristic-function factor tends to
\(\exp(-(\tau_1^2+\tau_2^2)/2)\), **independent of the positions or species of every prescribed large factor**. This also persists with any finite valuation tests by inserting their finite local factors.

Now sum the outside labels against bounded test functions, using Chebotarev and partial summation. On either of the two species the measure \(a(p)/p\) tends in log-size coordinates to \(\tfrac12\,du/u\); the \(O(p^{-4})\) in \(a(p)\) is immaterial. The near-boundary strip \(1-\eta<\sum u_i\le1+O_C(1/\log X)\) has total weight \(O_\delta(\eta)+o(1)\) by the unmarked \(O(y)\) cofactor bound and the same prime measures. Thus one can let \(\eta\downarrow0\). The joint mixed characteristic-function/factorial limit is the Gaussian factor times the ordered density
\[
 2^{-k}\frac{du_1\cdots du_k}{u_1\cdots u_k}\,\mathbf 1_{\sum u_i<1}
\]
for each species word. This is the usual bounded-away-from-zero factorial characterization of \(\mathrm{PD}(1)\) with independent fair marks; on each truncated range the counts are bounded, so the mixed factorial tests determine the joint laws. The omitted small-size mass tends to zero in probability as \(\delta\downarrow0\), since the first moment of total size above \(\delta\) tends to \(1-\delta\), and \(\log G/\log X\to1\) in probability. Finally let \(C\to\infty\) using the Pareto bound. Together with (1), this proves the asserted independence in the intermediate chart, not merely a separable list of marginal laws.
