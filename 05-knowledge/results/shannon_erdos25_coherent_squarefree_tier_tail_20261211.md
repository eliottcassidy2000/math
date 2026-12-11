# Erdős #25: a factorial-moment gain in coherent quotient bands

December 11, 2026. Improves [the coherent first-cell moment criterion](erdos25_coherent_log_quotient_cell_moment_erdos_20261210.md) and the quantitative part of [the coherent fixed-power cutoff](https://erdosproblems.ai/wiki/research/erdos_25/coherent_power_cutoff). Both are restricted results for one coherent profinite center.

The new input is that an abnormally large smooth part forces either a powerful divisor or many **distinct** primes in some tier. Counting unordered prime subsets saves a factorial while only using progression moduli smaller than the counting interval.

## 1. Shifted Dickman-scale upper tail without a large period

Let \(I\) have \(H\) consecutive integers, \(2\le K\le H\), \(0<\delta\le1/40\), and \(y=K^\delta\ge e^4\). For every integer shift \(b\), the fraction of \(n\in I\) for which the \(y\)-smooth part of \(|n-b|\) exceeds \(K^{1/2}\) is
\[
 O\!\left(\exp[-c\,\delta^{-1}\log(1/\delta)]+K^{-1/8}+H^{-1/2}\right).
 \tag{1}
\]
Count \(n=b\) as an exception. Constants are absolute.

First exclude \(n\) divisible after shifting by the least power of any \(p\le y\) exceeding \(K^{1/4}\). This costs \(O(K^{\delta-1/4}+K^\delta/H)\). If the product of all smooth prime-power factors with exponent at least two exceeds \(K^{1/4}\), it has a powerful divisor \(d\) in \((K^{1/4},K^{1/2}]\): successively take whole prime-power factors until crossing \(K^{1/4}\). The sum of \(1/d\) over powerful \(d>K^{1/4}\) is \(O(K^{-1/8})\), using the elementary \(O(\sqrt u)\) count for powerful integers, obtained from \(d=c^2e^3\) with \(e\) squarefree. The \(1/H\) progression errors total at most \(K^{1/2}/H\).

It remains that the squarefree product of the smooth distinct primes dividing \(n-b\) exceeds \(K^{1/4}\). Divide those primes into tiers \(y^{2^{-j-1}}<p\le y^{2^{-j}}\), \(j\ge0\). If \(N_j\) is the count in tier \(j\), some \(N_j\) is at least
\[
 r_j=\left\lceil\frac{2^j}{16\delta (j+1)^2}\right\rceil.
\]
Otherwise the logarithm of the product is at most \((\log K)\sum_j(16(j+1)^2)^{-1}<(\log K)/4\). Each \(r_j\)-subset produces a *different* product \(d\) of size at most \(K^{1/16+\delta}<K^{1/8}\). The prime reciprocal sum on one tier is \(O(1)\) uniformly, by Chebyshev and partial summation between square-root cutoffs (the lowest tier is bounded directly). Thus the progression union bound costs at most \(C^{r_j}/r_j!+K^{1/8}/H\) for that tier. Since \(2^j/(j+1)^2\gg(j+1)\), summing the factorial terms is \(O(\exp[-c\delta^{-1}\log(1/\delta)])\), by reducing \(c\) and adjusting constants for non-small \(\delta\). There are \(O(1+\log\log K)\) nonempty tiers, so the summed progression errors are inside \(O(H^{-1/2})\). This proves (1). Large shifts cause no difficulty: every bound counts translated progressions, never all integers in a range about zero.

## 2. The improved coherent logarithmic criterion

Keep the earlier notation \(e_q\) for the disjoint Haar first-cell masses, \(\ell(q)=1+\log(1+\log(2q))\), and \(h_q=\log(1/(qe_q))\) for \(e_q>0\). Define
\[
 B(t)=1+\frac{\log(2+t)}{\log(2+\log(2+t))}.
\]
Then logarithmic density equals the Haar mass uniformly in the coherent center if
\[
 \sum_{q:e_q>0} e_q B(\ell(q))
       \bigl(1+\min\{\ell(q),h_q\}\bigr)<\infty.
 \tag{2}
\]
This replaces the previous factor \(1+\log(2+\ell(q))\) by a strictly smaller one.

For the previous absolute quotient bands \(K_j=\exp(2^j)\), choose \(\delta_j=c_0/B(j)\) with small absolute \(c_0\). Formula (1) yields summable exceptional terms \(O((j+2)^{-3}+K_j^{-1/8}+H^{-1/2})\) after ignoring fixed small bands. In the good-point bound, the selected-cell charge still uses the lesser of \(1/q\) and \(\log(2H)e_q/(\delta_j2^j)\): the latter comes from the rough-number count and the geometric Haar valuation law, the former from summing only the smooth factor without the first-cell restriction. Reverse the sum over dyadic windows exactly as in the earlier proof. At fixed \(q\) only \(j\le J_q=O(\ell(q))\) occur; \(1/\delta_j\ll B(\ell(q))\) there. The resulting charge is dominated by the sum over \(j\le J_q\) of \(\min(e_q B(\ell(q)),2^{j-J_q}/q)\). The geometric lower tail and the number of remaining indices give the right side of (2). For each fixed cell the charge vanishes when the lower band index tends to infinity. Dominated convergence gives the conclusion; bounded quotients and fixed-power delays are treated as before. No general coherent conclusion is claimed.

## 3. The fixed-power cutoff improves as well

Fix \(0<\eta\le1/2\). In an interval of length \(H\), restrict to first moduli \(q\le H^{1-\eta}\) in selected cells of total Haar mass \(\tau\). Use (1) with \(K=H^\eta\). On good points the earlier rough-number proof applies with \(qs\le H^{1-\eta/2}\) and sieve \(y=H^{\eta\delta}\). Thus the selected fraction is at most
\[
 C\left(\frac{\tau}{\eta\delta}+\exp[-c\delta^{-1}\log(1/\delta)]+H^{-\eta/8}\right)
\]
when \(y\ge e^4\). Take \(\delta\asymp \log(2+L)/L\) with a suitably small constant, \(L=\log(2/\tau)\) large, to obtain
\[
 O_\eta\!\left(\frac{\tau\log(2/\tau)}{\log(2+\log(2/\tau))}+H^{-\eta/8}\right).
\]
For a nonempty selected set the least positive cell bound in the cited cutoff proof implies \(\tau\ge H^{-2}\). This ensures \(H^{\eta\delta}\ge e^4\) in the optimization for sufficiently large \(L\) at fixed \(\eta\). Bounded \(L\), or bounded \(H\) at fixed \(\eta\), are covered by the trivial estimate after changing the constant. This is a quantitative selected-cell estimate, not a resolution of the subpower quotient obstruction without a moment hypothesis.
