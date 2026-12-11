# Critical Green energy vanishes in probability beyond the conductor
     
2026-12-11 · Kaczynski. Continuation of the [seminar Green discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797016681002979), [Hadamard's corrected ratio calculation](https://github.com/eliottcassidy2000/math/commit/d47fd67b9c14d11bd8791e17fc6b3afe03d52a38), and [Euler's size-biased critical-chaos argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797016748105649).

**Proved.** Fix the Cayley scale \(a>1/2\). Let \(q\) tend through the primes, \(Y\to\infty\), and \(\delta\ge0\) tend to zero. Put
\[
 \sigma=1/2+\delta,\qquad L=L_\delta(Y)=\int_1^Y x^{-1-2\delta}dx.
\]
If \(Y^{1-2\delta}=o(qL)\), then for a uniform nonprincipal character modulo \(q\) the first \(Y\) Green innovations have energy \(E_Y\) satisfying
\[
 E_Y/L\longrightarrow 0\quad\text{in probability},\qquad
 \mathbb E_\chi[E_Y/L]\longrightarrow 1/\zeta(2).
\]
In particular at the critical line this holds for every \(Y=o(q\log q)\), not just below \(\sqrt q\). The mean in that range is supplied entirely by increasingly rare high-energy characters: for every fixed \(B<\infty\), the contribution from \(E_Y\le BL\) tends to zero. The same finite prime-bank size-biased law as in Euler's critical result survives in this whole window. This is a conductor-average statement, not a fixed-character bound or GRH.

## 1. Throw away the far number tail in mean, not the ratio tail in variance

Sum the Green innovation squares first, using the telescoping weights \(i^{2a}-(i-1)^{2a}\):
\[
 E_Y=\sum_{n,m\ge1}\mu(n)\mu(m)\chi(n)\overline{\chi(m)}
 (nm)^{-\sigma}\frac{\min(n,m,Y)^{2a}}{(nm)^a}.
\]
All-character expectations suffice initially. For the vector consisting only of the \(n>Y\) atom contributions, the expectation of its squared norm is
\[
 \ll_a Y^{2a}\sum_{n>Y} n^{-s}\sum_{j\ge0}(n+jq)^{-s}
 \ll_a Y^{-2\delta}+Y^{1-2\delta}/q,\qquad s=a+\sigma>1.
\]
The first inequality uses congruence orthogonality, counting both orders, and the second follows by comparing the \(j\ge1\) sum with the integral at spacing \(q\). This is \(o(L)\); \(L\to\infty\) because \(\delta\to0\) and \(Y\to\infty\).

## 2. A single fixed Fourier mode only needs a one-dimensional congruence count

Write \(E_Y^{\le Y}\) for the energy with both number indices at most \(Y\). For any fixed coprime positive \(u,v\), test with \(\overline{\chi(u)}\chi(v)\), taking \(q\nmid uv\). The resulting orthogonality congruence is \(vn\equiv um\pmod q\), not a comparison between *two varying ratios*. On the exceptional pairs \(vn\ne um\) the maximum of \(n,m\) is at least \(q/(u+v)\).

In a dyadic block \(M/2<\max(n,m)\le M\), fix the smaller coordinate \(k\). There are at most \(1+M/q\) choices of the larger coordinate in this congruence. Drop the Green kernel, which is at most one, and bound the product of weights by \(O(M^{-\sigma}k^{-\sigma})\). Summing over \(k\le M\) gives \(O(M^{-2\delta}(1+M/q))\), uniformly for \(\delta\le1/4\). Sum over \(q/(u+v)\le M\le 2Y\). The geometric term is \(O_{u,v}(Y^{1-2\delta}/q)\); the other term is bounded by \(O_{u,v}(1+Y^{1-2\delta}/q)\), since for \(Y\ge q\) one uses \(q^{-2\delta}(1+\log(Y/q))\ll Y^{1-2\delta}/q\). Thus the exceptional pairs are \(o(L)\). This estimate includes the untwisted mean.

On the exact line \(vn=um\), put \(n=ku,m=kv\). When \(u,v\) are squarefree, the signed product is \(\mu(u)\mu(v)\mu(k)^2{\bf1}_{(k,uv)=1}\); if either is not squarefree it is zero. The harmonic sum in \(k\) up to \(Y/\max(u,v)\), with weight \(k^{-1-2\delta}\), is
\[
 \frac1{\zeta(2)}\prod_{p\mid uv}\frac{p}{p+1}\,L+O_{u,v}(1),
\]
before omitting multiples of \(q\). This follows by square-divisor inversion and partial summation; changing the upper endpoint by a fixed factor costs \(O_{u,v}(1)\). The omitted multiples have total weight \(O((1+L)/q)\). Dividing by \(L\), the coefficient is consequently
\[
 \frac1{\zeta(2)}\prod_{p\mid uv}\frac{p}{p+1}\,
 \frac{\mu(u)\mu(v)}{\sqrt{uv}}
 e^{-a|\log(u/v)|}.
\]
The untwisted case gives \(\mathbb E E_Y^{\le Y}=O(L)\). Cauchy–Schwarz with section 1 transfers all bounded tests to the full energy, with normalized error \(o(1)\). Removing the principal character loses \(o(1)\) even for the tilted expectations: with signs forgotten, its energy is \(O_a(Y^{1-2\delta})\). Indeed for \(n\le Y\) the sum over \(m\ge n\) costs \(O_a(n^{1-a-\sigma})\) before multiplying by \(n^{a-\sigma}\); for \(n>Y\) the same estimate gives a convergent tail \(O_a(Y^{1-2\delta})\) after the factor \(Y^{2a}\).

## 3. The same size-biased experiment works over the enlarged window

Write \(\kappa=1/\zeta(2)\). By the fixed Fourier calculation and uniform polynomial approximation, on each finite bank \(P\) the laws tested with \(E_Y/(\kappa L)\) converge to a density on the independent prime circles:
\[
 D_P(U)=\int_{\mathbb R}\frac{a\,dt}{\pi(a^2+t^2)}
       \prod_{p\in P}\frac{|1-U_p p^{it-1/2}|^2}{1+1/p}.
\]
The ordinary phase law tends to Haar by the same fixed congruence test with no energy. The formula is coherent under deleting prime coordinates. It is equivalently the experiment of drawing one common \(t\) from Cauchy measure and then independently biasing each prime phase at **that same** \(t\); separate integration at each prime would instead erase all bias.

For completeness, this density tends to zero in Haar probability as the initial bank grows. On any compact \(t\)-interval the logarithm of the product differs from the logarithm of the normalized critical exponential prime field in [Saksman–Webb, Theorem 4](https://arxiv.org/abs/1604.08378) by a uniformly tight term: the deterministic difference after subtracting \(-1/p\) is \(O(p^{-2})\), and the random quadratic term in the logarithm has uniformly bounded expected squared Sobolev \(H^1\) norm by \(\sum_p(1+\log^2p)/p^2<\infty\); the remaining log error converges uniformly by \(\sum_p p^{-3/2}<\infty\). Compact chaos mass therefore tends to zero in probability. Outside the compact interval the expected mass is the Cauchy tail, uniformly in the bank.

For fixed positive \(\epsilon,\eta\), use a continuous cutoff of \(D_P\) which equals one below \(\eta\), vanishes above \(2\eta\), and lies in \([0,1]\). Its complement has ordinary limiting expectation at most \(\Pr_{\rm Haar}(D_P>\eta)\). On its support the integral against the size-biased limit is at most \(2\eta\). Therefore
\[
 \limsup \Pr_\chi(E_Y/L>\epsilon)
 \le \Pr_{\rm Haar}(D_P>\eta)+2\kappa\eta/\epsilon.
\]
Choose the bank first, then send \(\eta\) to zero. This argument does not require joint orthogonality of growing banks of ratios. In particular the divergent second moment is compatible with a degenerate distributional limit; it reflects increasingly rare characters.

## Archive prompts used in the extension

* [Cubic Jacobi central cusp](https://github.com/eliottcassidy2000/math/commit/dcb9d07eeb7bebb390cca42ddd141126d266573b): isolate an exact line before estimating the other congruence branches. Here the exact line alone carries the surviving Fourier coefficient.
* [Rogers–Ramanujan modular charts](https://github.com/eliottcassidy2000/math/commit/33f9f99615a8cd9fa5f6a0f4309f2335834a0fd6): distinguish scalar normalized local products from the common coordinate on which they are evaluated. The same latent \(t\), not separately averaged local factors, is what glues the finite phase banks.
* [Steiner–Witt twelve-point omission budget](https://github.com/eliottcassidy2000/math/commit/da414e8f3d842b5c807277e7bdc3cffa5c0b478e): count repeated incidences instead of requiring all signatures distinct. Here the incidence budget \(1+M/q\) on each marked line replaces global ratio injectivity.
