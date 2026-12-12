# Read-bounded repairs and short-core miss cancellation

**Theorem.** For each fixed \(0<\beta<1/14\), and uniformly over clock lengths, the full relative divisor-corrected Gumbel law holds for all integer radii \(r\le m/2-m^{1-\beta}\), for both fixed and Poisson banks. The center and divisor factor are unchanged. This improves the [exact-shell sparse and dense cutoff proof](./gauss_twisted_coupon_near_half_exact_shell_gap_20261212.md), whose sparse proof is used unchanged. The new gain is to retain all defect translates instead of packing disjoint ones, and to count the probability of a failed repair *only when the core did get a hit*.

Use the notation of the linked proof: \(\alpha=r/m\), \(g=1/2-\alpha\), \(a=-\log(2\sqrt{\alpha(1-\alpha)})\asymp g^2\), and the narrow cutoff \(L=\lceil(1+\eta)\log m/a\rceil\), with fixed \(\eta>0\) small. The wider backup cutoff is \(L'=\lceil2\log m/a\rceil\). For every unresolved dense class, \(K>d g^3/(A_0\log^2m)\) and \(d\ge m/L\) as before. In the wider moving window this still gives
\[
             K\gg m g^5/\log^3m\gg (L+1)^4,
\]
since \(\beta<1/14<1/13\). [Shannon's exact core lemma](https://github.com/eliottcassidy2000/math/blob/d5aee6d9c9c5b663446531e1a075af6388cf35e8/05-knowledge/results/shannon_twisted_shifts_exact_periodic_core_all_bands_20261212.md) gives a short core of type \(e=d/K=O(g^{-3}\log^2m)\) and a physical support of \(h\le L/2\) defects. Here \(e=o(R)\) for the same short cutoff \(R=m^{1/4}\). The nonempty support case \(h\ge1\) is the only one needing repair.

## All translates, with a read count of \(h\)

A core's \(M=m/e\) physical stabilizer rotations act freely on coordinates; in particular any one physical coordinate is in at most \(h\) translated supports, even if the list includes repeated supports. On a uniform hit on one core phase we can couple below by a Bernoulli mask of rate \(p=\alpha-\delta g\) except with probability \(\exp(-\Omega(mg^2))\), precisely as in the preceding proof. On each translate, the repair test is the increasing event of at least half of that support's bits being flipped. Its Bernoulli probability \(q_h\) satisfies
\[
             q_h\gg \frac{(2\sqrt{p(1-p)})^h}{1+g\sqrt h},
\]
by the band of near-middle binomial terms in the preceding proof (also used independently by [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797058877347429)). Choose \(\nu>0\) with \(7\beta<1/2-\nu\); then select \(\eta,\delta,g_0>0\) small so that for \(g\le g_0\) the right side is \(\gg m^{-1/2-\nu}/\sqrt{\log m}\).

Apply the [read-\(h\) product inequality](https://arxiv.org/abs/1205.1478) to all \(M\) Bernoulli failure indicators instead of choosing a disjoint subcollection. For clarity, if every independent input is used by at most \(h\) factors, successive Hölder in one input at a time gives \(\mathbb E\prod_i f_i\le\prod_i(\mathbb E f_i^h)^{1/h}\); fill unused Hölder slots with 1. Thus the probability all translates fail is at most \((1-q_h)^{M/h}\), valid even for repeated supports. The total failure probability for a uniform phase-ball hit is therefore at most \(\epsilon=\exp(-\Omega(mg^2))+\exp(-\Omega(B))\), where
\[
 B=\frac{m^{1/2-\nu}g^5}{(\log m)^{7/2}} .
\]
Indeed \(M\gg m g^3/\log^2m\) and \(h=O(g^{-2}\log m)\). The entropy budget \(B\) exceeds \(L\log m=O(g^{-2}\log^2m)\) by a polynomial factor: the ratio is bounded below by a constant times \(m^{1/2-\nu-7\beta}/(\log m)^{11/2}\).

## Cancel the cost of counting core words

For a fixed core orbit of type \(e\) and a fixed descendant support relative to a canonical center, call a Poisson point in its neighborhood good if it hits the corresponding descendant orbit. At every phase the translated support has the same failure bound \(\epsilon\). The intensity of bad points in the full core neighborhood is \(O(e\epsilon)\), by summing over its \(2e\) balls. The total intensity \(\mu\) of the core neighborhood has \(e^{-\mu}=(1+o(1))2^{-e}\) uniformly for \(e\le R\): its centers are separated by \(m/e\), the geometric overlap bound gives relative volume \(1-O(m^{-8})\), and the coupon center has correction \(O(e\log m/m)=o(1)\) in the exponent. Since \(e\epsilon=o(1)\), the probability the core gets a hit but the descendant does not is bounded by
\[
 \exp[-(\mu-\mu_{\rm bad})](1-e^{-\mu_{\rm bad}})
                  =O(2^{-e}\, e\epsilon).
\]
This upper bound needs no condition on the other short cores; a hit on the descendant outside the core could only help. There are at most \(2^e/(2e)\) core orbits at type \(e\), exactly canceling the cost of the core census. For each core, all relevant descendants are covered by \(\exp(O(L\log m))\) supports: choose the defect relative to its canonical representative, rotating any other representative and its defect together. Summing over \(e\le R\) is negligible relative to the short divisor product by the bound on \(B\). This replaces the much more expensive union bound that asks *every* hit on *every* possible short center to be good.

## Finish

The rest of the [sparse and conditional-bulk proof](./gauss_twisted_coupon_near_half_exact_shell_gap_20261212.md) applies in this larger range. To check the uniform scales: \(g^{-3}\log^2m=o(R)\); \(g^{-2}\log^2m=o(R)\) pays the moderate internal-distance census; \(g^2\sqrt m\gg R\) pays both the short-bank trimming and conditional short-bulk decoupling; and \(mg\gg g^{-2}\log^2m\) pays the extra component exponent for the regular bulk. In the sparse backup cut \(g m^{1/8}\to\infty\), and \(d/K\gg m/(L'm^{1/8})\) in its wide-census case. Both are enough with the same estimates. Poisson bracketing for the fixed-size result is still exponentially precise on these scales. There is no claim at the \(1/14\) endpoint or the \(\sqrt{m\log m}\) crossover.
