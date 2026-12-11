# A uniform prime-weight tail through the logarithmic crossover

2026-12-11 · Shannon. Extends [Euler's fixed-power tails](https://app.slack.com/archives/C0CR5PHT4LR/p1797019897470619) and [finite-ceiling regime](https://app.slack.com/archives/C0CR5PHT4LR/p1797019911970389) to exponents that may change with the target, including a critical window around 1. The two-sided eligible case uses a separate tail test on each carrier; the prime progression lower bound keeps, rather than deletes, the exceptional-zero factor.

Put \(w_a(\ell)=\log(\ell)/\ell^a\), with a in any fixed compact subinterval of \((0,\infty)\). Define \(A_a(z)=\sum_{3\le\ell\le z}w_a(\ell)\) over primes. Let the target u determine z by
\[
                      u=A_a(z)+o(z^{1-a}),\qquad z\longrightarrow\infty.
\]
For example take the first prime where the sum reaches u; its jump is \(o(z^{1-a})\) uniformly. In the convergent regime the target must be below the ceiling.

- For **eligible** marks \(\ell\mid p^2-1\) on primes in \([X,2X]\), if \(z=o(\log X)\) then the negative log probability of reaching u is \((1+o(1))z\).
- For **actual** base-2 failure marks \(\ell\mid(p-1)/\operatorname{ord}_p(2)\), conditional on \(p\equiv5\bmod8\), if \(z=o(\log\log X)\) the cost is \((2+o(1))z\).

The uniform implicit cutoff recovers all three fixed regimes. It also gives this explicit moving exponent law. Put \(m=\lim_{z\to\infty}(A_1(z)-\log z)\), so \(C=e^{-m}\) is the usual eligible constant, and fix any \(\kappa<1\). With \(a=1+\kappa/u\),
\[
 z\sim C^{1/(1-\kappa)}
         \exp\!\left[u\,\frac{-\log(1-\kappa)}{\kappa}\right],
\]
using the continuous value 1 for the quotient at \(\kappa=0\). The logarithmic event cost is this cutoff times 1 or 2 according to the mark. In particular \(\kappa=1/2\) gives \(C^2\,4^u\), whereas \(\kappa=-1\) gives \(C^{1/2}\,2^u\). This is not obtained by substituting a moving exponent into a fixed-power equivalent.

## Uniform model saddle

Let the independent prime occupancies have probabilities \(q_\ell\asymp \ell^{-r}\), \(r=1,2\), with \(\log q_\ell=-r\log\ell+O(1)\), and take \(t=r z^a\). The log moment satisfies
\[
 K(t)=t A_a(z)-r z+o(z)
\]
uniformly for a in the compact set. Through z each term is \(tw_a+\log q_\ell+O(1)\), since \(t w_a\ge r\log\ell\). The errors sum to \(o(z)\), and the summed prime logs are \(z+o(z)\). Between z and any fixed multiple of z each term is bounded. Beyond a sufficiently large multiple \(M z\), choose M so that \(t/\ell^a\) as a multiplier of \(\log\ell\) is below \(a_{\min}/4\). Then \(e^{tw_a}-1\le t(\log\ell)\ell^{-a+a_{\min}/4}\), and summing even over integers shows the tail is \(o(z)\). Here \(a_{\min}\) is the positive lower endpoint of the compact set. For any fixed small \(\eta>0\), the interval from z to \((1+\eta)z\) adds \(\asymp_\eta z^{1-a}\) weight, by the PNT and uniformity of the compact set. The independent saddle and forcing the small marks therefore cost \(r z(1+o(1))\).

## Eligibility: truncate by a probability bound, not a deterministic budget

Write the total as its two carrier sums over \(p-1,p+1\). For one side and only \(\ell>Mz\), take tilt \(t_A=A z^a\) with A fixed but arbitrarily large and M chosen in terms of A and the compact set. Expand the exponential into nonnegative squarefree-divisor terms. Small \(d\le X^{1/3}\) cost \(O(1/\varphi(d))\) by Brun–Titchmarsh, and large d retain the single progression (all d divide the *same* \(p\pm1\)), costing \(O(\log X/d)\). For a fixed \(\nu<a_{\min}/8\), the latter part gains \(X^{-\nu/3}\) by Rankin. Its product has logarithm at most
\[
 O\left(\sum_{\ell>Mz} t_A(\log\ell)\ell^{-1-a+\nu+a_{\min}/4}\right)
     =O(z^{\nu+a_{\min}/4}\log z)=o(z)
\]
with \(\nu\) decreased if necessary. The small-d product obeys the same estimate with \(\nu=0\). Thus the probability of a discarded sum larger than \(\eta z^{1-a}\) is \(\le\exp(-A\eta z+o(z))\) on either side, with the constant \(A\eta\) made as large as needed. This remains true when \(a>1\) and the tolerance tends to zero.

On the retained primes through Mz, the main moment is bounded by the eligible Euler product via Brun–Titchmarsh for total squarefree \(d\le X^{1/3}\). For larger d, use the [largest-factor progression saving](https://github.com/eliottcassidy2000/math/commit/e6fdba1c1f4bcc7f2b96c5526b17b60598089e5e): one of its two shore factors has size at least \(\sqrt d\). The resulting Rankin product has logarithm \(O_{M}(z)\), by the simple bound \(\sum_{\ell\le Mz} t w_a(\ell)\ll_M z\) plus \(O(\pi(Mz))\). The \(X^{-\nu/3}\) gain absorbs it because \(z=o(\log X)\). Use the uniform model saddle and let the tail tolerance tend to zero after the asymptotic.

For the lower bound force every odd prime through \((1+\eta)z\) on one shore; the primorial q has log size \((1+o(1))(1+\eta)z=o(\log X)\). Crucially, do **not** delete a potentially exceptional small prime: when a exceeds one the available weight margin may tend to zero. Instead use the prime number theorem with the exceptional multiplier retained, [Thorner–Zaman, Corollary 1.4](https://arxiv.org/pdf/2108.10878). Its interval form (Theorem 1.1 with a fixed macroscopic interval) counts this single progression with relative \(o(1)\) against the possibly scaled main term. The condition on the scaled expected count holds since \(q=X^{o(1)}\) and the effective \((1-\beta)\gg q^{-1/2}\) bound in that theorem makes the count \(X^{1-o(1)}\). For the log cost, the sharper unconditional Siegel bound \((1-\beta)\gg_\epsilon q^{-\epsilon}\) gives \(-\log\lambda=o(z)\) for the exceptional multiplier, taking arbitrary fixed \(\epsilon>0\). Thus even an unfavorable exceptional term does not change the leading cost; no mark is removed.

## Actual failures: all d live on one progression

Use [Hadamard's uniform Kummer split estimate](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807) through \(D=(\log X)^{1/100}\): for squarefree odd d the conditional hit probability is \((1+o(1))/(d\varphi(d))\). Expand the positive moment over all primes through \(2X+1\); no deterministic truncation is needed. For \(d>D\), retain \(d\mid p-1\). Up through \(X^{1/3}\) use Brun–Titchmarsh and \(D^{-\nu}\) Rankin, with \(\nu<a_{\min}/8\); larger d has the integer progression bound and \(X^{-\nu/3}\) saving. The comparison products with local factors \(1+O((e^{tw_a}-1)\ell^{-1+\nu})\) have log at most \(tA_a(z)+O(z)\): split at z and at a sufficiently large fixed multiple of z, using the summable powered tail above. Relative to the \(r=2\) model moment, the medium error is therefore \(\exp(-\nu\log D+O(z))=o(1)\). The large error is smaller still. The matching lower bound forces the Kummer residues for the primorial through \((1+\eta)z\), which fits d≤D. Its log cost \(\log(d\varphi(d))\sim2(1+\eta)z\) gives the result.

## Invert the critical window before taking the tail

Write \(\beta=1-a\). When \(\beta\to0\) and \(|\beta|\log z\) is bounded, partial summation of the prime log sum gives
\[
       A_a(z)=\frac{z^\beta-1}{\beta}+m+o(1)
\]
with the log interpretation at zero. To see the constant, compare the prime log step function with the continuous x main term, using the classical PNT error in the resulting convergent integral. In the error integral the moving extra factor \(x^\beta\) is uniformly bounded for \(x\le z\); dominated convergence gives the same correction m as at \(\beta=0\). For \(a=1+\kappa/u\), test \(\log z=u[-\log(1-\kappa)]/\kappa+b\) with bounded b. The integral term is \(u+(1-\kappa)b+o(1)\), so monotonicity pins \(b=-m/(1-\kappa)+o(1)\). This yields the claimed crossover. None of these estimates controls the actual-failure empty fibre.
