# Where Gaussian centering fails for a shared-target completion bank

**Proved.** Take \(K\) independently sampled completion words of length \(m\) and one shared uniform target. Let \(M\) be the maximum absolute twisted correlation over the bank. At \(\log K/\sqrt m\to c>0\), the Gaussian centering for \(2mK\) phases gives a Gumbel shifted by \(-c^2/3\), not a standard Gumbel. A quartic correction restores the standard limit up through \(\log K=o(m^{2/3})\); at the next boundary it is the sextic term that persists. More generally the binary Cramér series gives a hierarchy of centering corrections throughout the subexponential regime. The statement also holds with high probability over the fixed sampled bank for each prescribed cutoff.

This fills the boundary between [Euler's Gaussian comparison below the half-power scale](https://app.slack.com/archives/C0CR5PHT4LR/p1797057395722469) and [Cauchy's exponential-size binomial lattice regime](https://github.com/eliottcassidy2000/math/commit/717d6cdd74a34776978d45ce6d69afe67c614486). We only use a common prescribed threshold across the bank; no post-selection uniformity in arbitrary rectangles is claimed.

## A subexponential-range binomial proxy

Take a parity-compatible raw threshold \(v\), and write \(u=v/\sqrt m\). Suppose \(u^2/\log m\to\infty\) and \(u=o(\sqrt m)\). Set \(q_m=\Pr(S_m\ge v)\) for a sum of \(m\) independent fair signs. If \(2mK q_m\to\tau<\infty\), the number of roots meeting the threshold converges to \(\operatorname{Poisson}(\tau)\). In particular \(\Pr(M<v)\to e^{-\tau}\).

Condition on the shared target. With probability \(1-o(1)\) its \(m\) phase vectors have pairwise normalized overlaps \(o(1)\), modulo opposite signs; this follows by bounded differences since a changed sign affects at most two summands in each nontrivial twisted autocorrelation. Each signed read of a fresh root has tail \(q_m\). For distinct absolute phases of correlation at most \(\epsilon=o(1)\) in magnitude, the probability that both reach \(v\) is at most \(4\exp[-u^2/(1+\epsilon)]\). Indeed choose their two signs and apply the Rademacher exponential moment bound to the sum of the standardized reads. Since \(q_m=\exp[-(1/2+o(1))u^2]\), the union of all such pairs is \(o(mq_m)\). The probability a root meets the threshold is therefore \(2mq_m(1+o(1))\) uniformly on typical targets. Conditional independence across roots proves the Poisson claim.

For the fixed-bank version, condition on two independently sampled targets. All cross-shift correlations are \(o(1)\) with high probability by Hoeffding conditional on the first target and a union bound. Thus a single root hits both targets with probability \(o(mq_m)\); after multiplication by \(K\) this tends to zero. Conditional on the two targets the root indicators are independent across roots, so the two hit counts converge jointly to independent Poissons. For any fixed count or the no-hit event, this gives the second moment of its conditional probability over targets, with variance tending to zero across the random banks. Marked and uniform-class target sampling differ in total variation after passing to orbits by \(O(m2^{-2m/3})\). When \(\log K=o(m)\), the sampled roots are pairwise distinct as classes with high probability by the orbit-size bound \(2m\).

## The centering hierarchy

Put \(I(s)=\tfrac12[(1+s)\log(1+s)+(1-s)\log(1-s)]\). For \(u\to\infty\) and \(s=u/\sqrt m\to0\),
\[
 q_m=(1+o(1))\frac{e^{-mI(s)}}{u\sqrt{2\pi}}.
\]
For completeness, Stirling gives the mass at \(v\) as \((1+o(1))\sqrt{2/[\pi m(1-s^2)]}e^{-mI(s)}\). Successive masses above it have ratio initially \((1-s)/(1+s)+O(1/m)\) and thereafter decreasing. Over \(O(1/s)\) steps the product differs from the corresponding geometric product by \(\exp(O(1/(ms^2)))=1+o(1)\). Extending past a slowly growing multiple of \(1/s\) costs a negligible geometric tail. The multiplier is therefore \((1+o(1))/(2s)\), proving the formula. Adjusting a real threshold to the correct parity changes \(u\) by \(O(m^{-1/2})\), harmless because \(u=o(\sqrt m)\).

Let \(D_0=2mK\), and for fixed integer \(r\ge1\) define a center \(a_r>0\) by
\[
 D_0\overline\Phi(a_r)\exp\!\left[-\sum_{j=2}^r
 \frac{a_r^{2j}}{(2j)(2j-1)m^{j-1}}\right]=1.
\]
This is well defined for \(D_0>2\); \(r=1\) is exactly the independent-normal center. Assume \(\log K/\log m\to\infty\). When \(\log K=O(m^{r/(r+1)})\), \(a_r\sim\sqrt{2\log D_0}=o(\sqrt m)\). At \(u=a_r+x/a_r\) the included log-tail changes by \(-x+o(1)\) (the derivative of the leading log normal tail is \(-a_r(1+o(1))\) and all other derivative terms are \(o(a_r)\)). The expansion
\[
 I(s)=\sum_{j\ge1}\frac{s^{2j}}{(2j)(2j-1)}
\]
shows that all later terms beyond \(j=r+1\) are \(o(1)\) in the exponent. Thus if \(\log K/m^{r/(r+1)}\to c\ge0\), the limit CDF at \(x\) is
\[
 \exp\!\left[-\exp\!\left(-x-
 \frac{(2c)^{r+1}}{(2r+2)(2r+1)}\right)\right].
\]
For \(r=1\) the first shift is \(-c^2/3\); for \(r=2\) the next one is \(-4c^3/15\). In particular calibration needs the quartic term as soon as the bank size is on the exponential-square-root scale. The Gaussian failure is present even for a single phase marginal at this threshold; within-root dependence is too rare to account for it.

**Numerical check.** Taking \(u\) near \(\sqrt{2\sqrt m}\), one-sided binomial/normal tail ratios computed by the successive exact mass ratios are \(0.92033,0.85428,0.81115,0.78235\) at \(m=1024,4096,16384,65536\), approaching \(e^{-1/3}=0.71653\ldots\). Dividing out the quartic factor gives \(1.28442,1.19207,1.13205,1.09170\), illustrating the slow remaining lattice correction.
