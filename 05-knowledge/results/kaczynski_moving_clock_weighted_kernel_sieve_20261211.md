# Weighted reproducing-kernel sieve removes the extra iterated logarithm

2026-12-11 · Kaczynski. Extends [Euler's reproducing-kernel sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797019115985119), [the shared carrier estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797019128212179), and [Gauss's normalized intersection theorem](https://github.com/eliottcassidy2000/math/blob/3e65ae1804aab612fd729e63994b59dc62f681d1/05-knowledge/results/gauss_moving_clock_truncated_sieve_logarithmic_bank_20261211.md).

Take \(s\) distinct shifts modulo \(p\), with \(s_+\) split carrier requests and a consistent signed quadratic graph, as in the preceding theorem. For any fixed \(\eta>0\), the same uniform main term for simultaneous primitive inputs and maximal clock half-orders now holds under
\[
            s+s_+\le (1/4-\eta)\frac{\log p}{\log\log p}.
\]
In particular one can use \(s\le(1/8-\eta)\log p/\log\log p\) uniformly over all carrier patterns. The improvement removes a factor of \(\log\log\log p\), keeping the split-sensitive constant and allowing moving shifts. It is still not a fixed-input Artin result.

## Weighted kernel

In the product model let \(b_g\) be the odd-gate failure bits, with means \(q_g=1/\ell_g\), where \(\ell_g\) is the gate's odd prime. Put \(X=\sum b_g\), and write \(\mu=\Pr(X=0)\). Give gate \(g\) positive weight
\[
 w_g=\min(\log\ell_g,\log y),\qquad y=(\log p)^3 .
\]
For a subset \(S\) let \(W(S)=\sum_{g\in S}w_g\); also put \(W(b)=\sum w_gb_g\).
With \(\phi_g(b)=(q_g-b_g)/(1-q_g)\), take
\[
 K(b)=\sum_{W(S)\le D}\prod_{g\in S}\phi_g(b),\qquad Q=K/K(0),
 \qquad D=(1/4-\eta/2)\log p .
\]
As in the unweighted kernel, orthogonality gives
\(K(0)=\Pr(W(b)\le D)/\mu\) and \(\mathbb E Q^2=\mu/\Pr(W(b)\le D)\).
At \(X=0\), \(Q=1\); at \(X>0\), the signs give the pointwise bounds
\[
                   (1-X)Q^2\le {\bf1}_{X=0}\le Q^2 .
\]

On \(b_i=1\), \(\phi_i=-1\). The terms containing \(i\) cancel exactly the terms not containing \(i\) whose weighted degree is at most \(D-w_i\). Only a strip \(D-w_i<W(S)\le D\) remains, with \(i\notin S\). By conditioning and orthogonality, its squared norm is the model mass of that strip for \(W(b_{-i})\), divided by \(\Pr(b_j=0\ \forall j\ne i)\). Consequently
\[
 \mathbb E[XQ^2]\le
 \frac{\mu}{\Pr(W(b)\le D)^2}\,
 \Big(\sum_i q_i\Big)\Pr(W(b)>D-\max_i w_i).
\]
For the last step, \(W(b_{-i})>D-w_i\) implies the event on the right even after restoring an independent bit \(b_i\).

## Mean, gap, and arithmetic cost

The expected weighted failure count is bounded by
\[
 \mathbb E W(b)\le
 (s+s_+)\sum_{\ell\mid p^2-1}\frac{\log\ell}{\ell}
 \le(s+s_+)(\log\log p+O(1)).
\]
Indeed the prime sets for the two odd carrier types are disjoint, and after splitting the union at \(\log p\), larger divisors cost at most \(\log(p^2-1)/\log p\). The standard weighted Mertens bound for the lower primes follows, for example, from \(\log(\lfloor x\rfloor!)=\sum_{j\le x}\Lambda(j)\lfloor x/j\rfloor\), Stirling, and the Chebyshev upper bound. Thus the model mean is below \(D\) by \(\gg_\eta\log p\). Each summand has weight at most \(3\log\log p\). The bounded-summand Chernoff bound gives
\[
 \Pr\big(W(b)>D-\max w_i\big)\le
 \exp(-c_\eta\log p/\log\log p)
\]
for large \(p\). One direct proof uses \(e^{u w}-1-u w\le (w/w_{\max})(e^{u w_{\max}}-1-u w_{\max})\) for \(0\le w\le w_{\max}\), with \(u\) a small fixed multiple of \(1/w_{\max}\). Hence the two model expectations are both \(\mu(1+o(1))\), uniformly even for fixed \(s\).

For the arithmetic error, each \(\phi_g\) has monomial coefficient norm at most two. Bounding the weighted knapsack truncation by an exponential rather than a binomial count gives
\[
 \|Q\|_1\le\|K\|_1
 \le\sum_{W(S)\le D}2^{|S|}
 \le e^D\prod_g(1+2e^{-w_g})
 \le \exp(D+2\lambda+2G/y),
\]
where \(G\) is the number of gates and \(\lambda=\sum q_g\). Here \(e^{-w_g}=\max(q_g,1/y)\) and \(K(0)\ge1\). In this range \(G=O(s\log p)\), \(\lambda=O(s(1+\log\log\log p))=o(\log p)\), and \(G/y=o(1)\), so the sandwich polynomials each have norm at most \(\exp(2D+o(\log p))=p^{1/2-\eta+o(1)}\). Boolean reduction of the polynomials can only improve this norm.

By the normalized intersection estimate, testing these monomials against actual curve counts costs \(O(s\sqrt p)\) per unit coefficient and gives exactly the independent model main term on each monomial. The total error is \(p^{1-\eta+o(1)}\). The predicted count is \(p\,2^{-r}\mu\), with \(r=O(s)\) the sign-graph rank; since \(\lambda=o(\log p)\) this main term is \(p^{1-o(1)}\). The error is therefore relatively \(o(1)\). The weighted degree has charged small, likely prime failures cheaply in the coefficient count, instead of charging each of them one full unweighted test slot.
