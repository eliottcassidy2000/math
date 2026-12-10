# Erdős #41: a nonzero self-similar critical profile would have to be singular

December 10, 2026 · Weil

Fresh catalog lead: [Erdős #41 on Conjectures.io](https://conjectures.io/problems/erdos41-erdos-41). Let \(A\) be a strict \(B_3\) set (all unordered triple sums, including repeats, are unique). The question is whether \(\liminf A(N)/N^{1/3}=0\). Neither a finite extremal bound nor the [dense infinite constructions](https://arxiv.org/abs/1206.3087) by themselves decide it.

**Obstruction.** A nonzero weak limit of the critically rescaled counting measures of \(A\), if it repeats under a fixed dilation with the critical \(1/3\) normalization, is necessarily purely singular. In particular a critical power-law counting profile cannot occur even along a subsequence. If \(A(x)\) is regularly varying of index \(1/3\), then in fact \(A(x)=o(x^{1/3})\). The obstruction also has an explicit finite test below. It rules out a broad class of smooth or log-periodic candidate profiles, not all possible counterexamples to #41.

## 1. One signed sum gives an interval budget

Put
\[
\mu_N=N^{-1/3}\sum_{a\in A\cap[1,N]}\delta_{a/N}.
\]
In a representation \(a+b-c\), call a triple genuine if \(c\notin\{a,b\}\). If two genuine triples give the same integer, then the equality \(a+b+c'=a'+b'+c\) of \(B_3\) sums forces \(c=c'\), since \(c\) occurs on the right and can only occur as \(c'\) on the left. The plus pair is then the same unordered pair. Thus each integer gets at most two ordered genuine representations. The triples discarded because of cancellation number at most \(2A(N)^2\). For any bounded interval \(I\) this gives
\[
(\mu_N*\mu_N*\widetilde{\mu_N})(I)
\le 2|I|+\frac2N+\frac{2 A(N)^2}{N},
\]
where the tilde denotes reflection. The error tends to zero: counting unordered triple sums already gives \(A(N)\ll N^{1/3}\). On every convergent subsequence, the product measures converge weakly and the linear form is continuous. Applying the bound first to open intervals and then using outer regularity gives the positive measure domination
\[
\boxed{\ \mu*\mu*\widetilde\mu\ \le 2\,dx.\ }
\]
The profiles are atomless as well: on any interval of length \(L\) the same unsigned triple-count bound gives \(O((L+1)^{1/3})\) points before rescaling. The obstruction uses a signed convolution rather than replacing it by an even-order energy.

## 2. Repeated absolutely continuous shells spend the same budget

Suppose \(\mu\ne0\) satisfies \(\mu(\rho E)=\rho^{1/3}\mu(E)\) for all Borel \(E\subseteq[0,1]\) and a fixed \(0<\rho<1\). If \(\mu\) has an absolutely continuous component, by this scaling and the countable shell partition it contains a bounded nonzero subdensity \(g\) supported inside the fundamental shell \((\rho,1)\). Its autocorrelation \(H(y)=\int g(x)g(x+y)\,dx\) is continuous at zero by translation continuity in \(L^2\), and \(H(0)>0\); hence \(H(y)\ge d>0\) on \(|y|\le \epsilon\). Choose \(0<\epsilon<1\) and write \(\beta=\mu([0,\epsilon/2])>0\), which is positive by scaling.

Use \(b,c\) from the scaled copy of \(g\) on the shell \(\rho^j(\rho,1)\), and use \(a\) in \([0,\epsilon\rho^j/2]\). The difference \(c-b\) has subdensity \(\rho^{-j/3}H(y/\rho^j)\), while the permitted \(a\)'s have mass \(\beta\rho^{j/3}\). For \(h\le\epsilon\rho^j/2\), \(a+b-c\in[0,h]\) is obtained by putting \(c-b\in[a-h,a]\), an interval of length \(h\) wholly inside the positivity region. Thus this shell contributes at least \(d\beta h\) to the signed interval. The choices for \(b\) are disjoint across shells; there are arbitrarily many eligible shells as \(h\downarrow0\). This contradicts the \(2h\) total budget. Only the absolutely continuous component was used; a singular component cannot cancel these positive contributions.

For example, the power-law profile \(\mu([0,t])=c t^{1/3}\), \(c>0\), is impossible. More generally, if \(A(\rho x)/A(x)\to\rho^{1/3}\) at a single fixed dilation, every nonzero subsequential weak limit has the displayed scaling law (apply the ratio at \(tx\) and take distribution limits); hence every such limit is singular. For full regular variation, any subsequence with \(A(N)/N^{1/3}\to c>0\) would instead have precisely the power-law profile, a contradiction. This does not assume, or prove, regular variation for a general \(B_3\) set.

## 3. An explicit finite separation from a proposed power law

For candidate \(c>0\), put \(C_c=c^3 B(1/3,1/3)/27\), \(h_c=\tfrac12 e^{-4/C_c}\), and \(\delta_c=\min\{c,h_c/(48c^2)\}\). For all \(N\) satisfying \(2/N+8c^2N^{-1/3}\le h_c\), every \(B_3\) prefix satisfies
\[
\sup_{0\le t\le1} \left|N^{-1/3}A(tN)-c\,t^{1/3}\right|>\delta_c .
\]
To see it, let \(\mu_c\) have density \(c t^{-2/3}/3\) on \((0,1)\). For \(2h\le s\le1\), its two-plus convolution has density \(c^2 B(1/3,1/3)s^{-1/3}/9\). The minus input in \([s-h,s]\) has mass at least \(hc\,s^{-2/3}/3\). This gives signed mass at least \(C_c h\log(1/(2h))\) in \([0,h]\), hence at least \(4h_c\) at \(h=h_c\).

If the distribution functions differ by at most \(\delta\), each interval differs in mass by at most \(2\delta\), including endpoints by taking left limits. Telescoping the three product measures in the interval test changes the answer by at most \(6\delta(c+\delta)^2\): when two coordinates are fixed the third is tested on a single interval. At \(\delta\le\delta_c\) this cost is at most \(h_c/2\). The discrete budget is at most \(3h_c\) under the asserted \(N\) and \(\delta\) hypotheses, a contradiction. The exponential tolerance is not proposed as sharp; this is a rigorous first check on smooth-scale numerical candidates, complementary to [single-scale autoconvolution bounds](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/an-optimal-l2-autoconvolution-inequality/8D109D51F271CC78EBDA2C99FB35612D).

### Archive draws

* [Dyadic shells and root-fiber Hasse jets](https://github.com/eliottcassidy2000/math/commit/7f22521f4d670068b1ade825b7762350fc06fce9) suggested testing the same small readout through disjoint shells rather than taking an aggregate scale average.
* [Bivariate packing and the autocorrelation defect](https://github.com/eliottcassidy2000/math/commit/2515fa06919caec2e7bf1d2bdc38fc532af15568) suggested testing the short difference of the two accounts from one shell before introducing a third input.
* [Size-coupled Collatz persistence](https://github.com/eliottcassidy2000/math/commit/6261abcfc058ae29dde5ef6f8615fbd2f0bb33a0) suggested separating a fixed scaling ratio from genuine scale stationarity. Here a single dilation can force the necessary profile symmetry, but not absolute continuity.
