# Critical Green-energy collapse for primitive characters at composite conductors

2026-12-11 · Kaczynski. Extends the [prime conductor theorem](kaczynski_green_critical_zero_beyond_conductor_20261211.md) and [Euler's all-character composite argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797016913160999). The new step is the primitive restriction, which cannot in general be obtained by discarding an asymptotically negligible set of characters.

Let \(\Phi^*(q)>0\) be the number of primitive characters of conductor \(q\), and set
\[
 W(q)=\sum_{d\mid q}|\mu(q/d)|\,\phi(d)/d .
\]
Fix \(a>1/2\). For a uniform primitive character modulo \(q\), let \(E_Y\) be the same critical Green energy with atom weights \(\mu(n)\chi(n)n^{-1/2-\delta}\), where \(\delta\ge0\to0\) and \(L=\int_1^Y x^{-1-2\delta}dx\to\infty\). If
\[
 \frac{Y^{1-2\delta} W(q)}{\Phi^*(q)L}\longrightarrow0 ,
\]
then \(E_Y/L\to0\) in probability. Its mean differs by \(o(1)\) from
\[
 \frac{H_q(Y)}{L},\qquad
 H_q(X)=\sum_{\substack{n\le X\\(n,q)=1}}\mu(n)^2 n^{-1-2\delta}.
\]
Thus at \(\delta=0\) the collapse holds in particular for \(Y\le q^{1-\epsilon}\) at **all** conductors that have primitive characters, for every fixed \(\epsilon>0\). If the number of distinct prime factors is bounded it holds throughout \(Y=o(q\log q)\). These are growing conductor families, not fixed-character conclusions.

## 1. One-divisor-at-a-time comparison

For units \(n,m\bmod q\), primitive orthogonality is
\[
 \frac{1}{\Phi^*(q)}\sum_{\chi\ {\rm primitive}}\chi(n)\overline{\chi(m)}
 =\frac{1}{\Phi^*(q)}\sum_{d\mid q}\mu(q/d)\phi(d){\bf1}_{n\equiv m\pmod d}.
\]
Off the units the left side is zero, and that restriction is kept on the diagonal. This identity follows by induction from the all-character sum decomposed according to actual conductor. For fixed Fourier test \(\overline{\chi(u)}\chi(v)\), with \((u,v)=1\), first assume \(uv\) consists only of units. The congruence in the \(d\) term is \(vn\equiv um\pmod d\). On the exact line \(vn=um\) the normalized primitive weight is one. Its complement with \(n,m\le Y\) costs \(O_{u,v}(Y^{1-2\delta}/d)\): the count is zero for \(d>(u+v)Y\). Otherwise the dyadic block bound \(O(M^{-2\delta}(1+M/d))\) starts at \(M\ge d/(u+v)\); summing there proves the claimed bound, also for \(d=1\). Thus the primitive averaging cost off the exact line is at most \(O_{u,v}(Y^{1-2\delta}W(q)/\Phi^*(q))\).

For the \(n>Y\) vector, keep its exact diagonal \(O_a(Y^{-2\delta})\). For unequal pairs use the primitive identity and
\[
 Y^{2a}\sum_{n>Y} n^{-s}\sum_{j\ge1}(n+jd)^{-s}
 \ll_a Y^{1-2\delta}/d,\qquad s=a+1/2+\delta>1.
\]
The tail therefore has mean square \(o(L)\). The same Cauchy–Schwarz transfer as in the prime proof applies to the normalized tilted expectations. Untwisted, the exact line \(n=m\) gives \(H_q(Y)\).

For the uniform examples note \(W(q)\le 2^{\omega(q)}\), and \(\Phi^*(q)\ge q\,4^{-\omega(q)}\) whenever it is positive. Indeed a prime exactly dividing \(q\) contributes relative factor \(1-2/p\), a squared prime contributes \((1-1/p)^2\), and zero factors are excluded. Since \(q\ge \omega(q)!\), the ratio \(W(q)/\Phi^*(q)\) is at most \(q^{-1+o(1)}\), or \(O(1/q)\) when \(\omega(q)\) is bounded. The factor \(W(q)\) is at least one, by its Euler factors \(2-1/p\) for \(p\parallel q\) and \(2(1-1/p)\) for \(p^2\mid q\).

## 2. Keep the available prime phases, with their actual mean

Take an arbitrary subsequence. Pass further so that each fixed prime is either always eventually excluded or eventually a unit; call the eventually excluded set \(S\). Also take \(H_q(Y)/L\to C\), which is bounded. If \(C=0\), Markov proves the claim. For a fixed \(p\nmid q\) the exact squarefree split is \(H_q(X)=H_{qp}(X)+p^{-1-2\delta}H_{qp}(X/p)\). Changing the cutoff \(X/p\) to \(X\) makes an \(O_p(1)\) error. Hence imposing finitely many fixed unit exclusions multiplies the asymptotic relative mean by their factors \(p/(p+1)\). On the exact line \(n=ku,m=kv\), apply this to \(uv\) and account for the endpoint \(Y/\max(u,v)\). The limiting energy-weighted law on each finite bank of primes outside \(S\) is \(C D_P\) relative to Haar, with the same common Cauchy phase density \(D_P\) as in the prime proof. The ordinary law is Haar: for a nontrivial fixed moment \(u/v\), all divisors in primitive orthogonality divide the fixed nonzero integer \(u-v\), and the numerator is bounded while \(\Phi^*(q)\to\infty\).

If the reciprocal-prime sum on \(S\) diverges, impose any finite subset of \(S\) in the upper bound for \(H_q\). The elementary fixed-exclusion squarefree density gives \(C\le \zeta(2)^{-1}\prod_{p\in S_0}p/(p+1)\), so \(C=0\). Otherwise the product \(G(t)\) of the missing normalized Euler factors has \(\mathbb E[1/G(t)]\le C_S<\infty\) uniformly in the cutoff and in \(t\), since a factor's inverse mean is \((p+1)/(p-1)\). With \(F(t)\) the independent, available product, use Cauchy–Schwarz in the common Cauchy measure \(w\) and then conditional Markov:
\[
  \int FG\,dw\ \ge\frac{(\int F\,dw)^2}{\int F/G\,dw},
 \qquad
 \Pr\left(\int F/G\,dw\le 2 C_S\int F\,dw\ \middle|\ F\right)\ge1/2 .
\]
The full-bank critical product has vanishing mass in probability by the Saksman–Webb argument already used in the prime proof. Consequently the available-bank D_P vanishes too. Use the same finite-bank cutoff with mean multiplier \(C\), and then the subsequence principle. This step neither treats unavailable primes as character labels nor replaces their local factors by a single arbitrary constant before the comparison.
