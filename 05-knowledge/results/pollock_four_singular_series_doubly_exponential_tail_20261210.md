# The four-tetrahedron singular series has a doubly exponential upper tail

December 10, 2026. The [four-term local product](https://github.com/eliottcassidy2000/math/commit/52bff8cbddbd7853a5aa2e6df3825ea255c0ada0) and [Euler's first-order bias](https://app.slack.com/archives/C0CR5PHT4LR/p1796901383857029) predict large values when many small primes divide the target. The [extremal constant](https://app.slack.com/archives/C0CR5PHT4LR/p1796901404710639) also controls the exact leading scale of the statistical upper tail, including moderate deviations among actual integer targets.

Let \(S(N)=\prod_p\sigma_p(N)\) be the four-term singular series. The local input, for \(p\ge5\), is uniform on \(u\in\mathbf Z_p\):
\[
 \log\sigma_p(u)=2\mathbf1_{p\mid u}/p+O(p^{-3/2}).
\]
The factors are continuous and uniformly positive at each fixed \(p\); these facts follow also from the uniform geometric local-conductor tails. At 2 use the same convention in all formulas: \(\sigma_2(u)=15/16+\tfrac14\mathbf1_{4\mid u}\) for unrestricted centered indices, or \(\sigma_2(u)=1\) for the [even-centered rail](https://github.com/eliottcassidy2000/math/commit/098855f026a13128acd9c15abf6ea865fc8dfd71). The odd factors are unaffected by that restriction and \(\sigma_3=1\). Put
\[
 M_p=\max_{u\in\mathbf Z_p}\sigma_p(u),\qquad
 C=e^{2\gamma}\prod_p(1-1/p)^2M_p .
\]
The product converges to a positive constant: \(M_p=1+2/p+O(p^{-3/2})\).

**Limiting law and tail.** [Parmenides's independent-product observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796901438586199) gives the baseline. As \(N\) ranges uniformly over \((X,2X]\), \(S(N)\) converges in distribution to \({\cal S}=\prod_p\sigma_p(U_p)\), with independent Haar-uniform \(U_p\in\mathbf Z_p\). Then
\[
 \log\log\frac{1}{\Pr({\cal S}>x)}\sim \sqrt{x/C}\qquad(x\to\infty).
\]
Equivalently the upper tail has the form \(\exp[-\exp((1+o(1))\sqrt{x/C})]\). Moreover, for any fixed \(0<\varepsilon<1\) and any \(x=x(X)\to\infty\) with \(\sqrt{x/C}\le(1-\varepsilon)\log\log X\), the same asymptotic holds with the probability computed by counting integer targets in \((X,2X]\).

## Passage from integer targets to an independent product

Writing \(B_p=\mathbf1_{p\mid U_p}\), the \(B_p\) are independent with means \(1/p\). The log product converges almost surely since \(\sum_p B_p/p\) has finite expectation and \(\sum_p p^{-3/2}<\infty\). For integer targets, the expected absolute log tail beyond \(y\) is \(O(y^{-1/2}+\sum_{p>y}p^{-2})\), uniformly as \(X\to\infty\): for \(p\le2X\), the interval contains at most \(2X/p\) multiples of \(p\), and any larger \(p\) divides none. For a fixed finite set of primes the CRT gives the claimed product law, first for finite digit functions, then for continuous local factors by uniform approximation. The two tail bounds pass this convergence to the full series.

## Upper tail: the small-prime maximal product is a hard cap

By Mertens' product theorem and convergence of the corrected product, \(\prod_{p\le y}M_p\sim C(\log y)^2\). Fix \(0<\delta<1\) and put \(y=\exp((1-\delta)\sqrt{x/C})\). Exceeding \(x\) requires the logarithmic tail beyond \(y\) to exceed a fixed positive constant depending only on \(\delta\). Its summable deterministic error is \(O(y^{-1/2})\). With \(V_y=\sum_{p>y}2B_p/p\), use the exponential moment
\[
 \mathbf E e^{yV_y}
   =\prod_{p>y}\left(1+\frac{e^{2y/p}-1}{p}\right)
   \le \exp\left(O\left(y\sum_{p>y}p^{-2}\right)\right)=O(1).
\]
For integer targets put \(B_p=\mathbf1_{p\mid N}\). Expanding the product over squarefree divisors gives the same bound up to an absolute constant, because the proportion divisible by any \(d\) in \((X,2X]\) is at most \(O(1/d)\) with an absolute constant (and zero for \(d>2X\)). Chernoff gives a tail at most \(O(e^{-c_\delta y})\) in either setting.

## Lower bound: prescribe divisibility through the cutoff

Put \(y=\exp((1+\delta)\sqrt{x/C})\). Fix a bank of primes through \(P_0\), sufficiently large in terms of \(\delta\). At each prime in the bank require a finite-digit neighborhood on which \(\sigma_p\) is sufficiently close to \(M_p\). For \(P_0<p\le y\), impose just \(p\mid U_p\), or \(p\mid N\) in the integer model. Uniformly, imposing divisibility costs at most \(O(p^{-3/2})\) in the logarithm compared with \(M_p\). Beyond \(y\), even the smallest possible log tail is at least \(-O(y^{-1/2})\), since its first-order terms are nonnegative. Hence by taking the bank large enough and its neighborhoods sufficiently close to the maxima, the imposed event gives \(S>x\) for all sufficiently large \(x\).

Its probability in the Haar model is \(\exp[-\vartheta(y)+O_\delta(1)]\), with \(\vartheta(y)=\sum_{p\le y}\log p\sim y\). For integer targets the restrictions make one congruence class modulo \(Q=\exp[\vartheta(y)+O_\delta(1)]\). Choose \(\delta\) small enough that \((1+\delta)(1-\varepsilon)<1\) in the stated moderate-deviation range; then \(Q=X^{o(1)}\) and the class has proportion \((1+o(1))/Q\). The upper and lower estimates squeeze \(\log\log(1/\Pr({\cal S}>x))/\sqrt{x/C}\) between \(1-\delta+o(1)\) and \(1+\delta+o(1)\). Send \(\delta\) to zero. This is a law for the local coefficient, not a distribution of the four-term representation counts.

## High moments give the same constant

The same estimates show \(\|{\cal S}\|_t\sim C(\log t)^2\) as \(t\to\infty\). For the upper bound split at \(y=t\); the small-prime cap contributes \(C(\log t)^2(1+o(1))\), and the exponential moment above and the deterministic tail contribute \(1+o(1)\) after taking the \(t\)-th root. For the lower bound impose the preceding bank and divisibility event at \(y=t/(\log t)^2\); its probability to the power \(1/t\) is \(1+o(1)\), and \(\log y\sim\log t\). The bank loss can be made arbitrarily small. Thus the same constant appears in individual extreme records, high moments, and the typical-target rare tail.
