# Simultaneous one-sided concentration in Erdős #50

Let \(\mu\) be the log-totient Bernoulli law, the distribution of \(X=\sum_p B_p\log(p/(p-1))\) with independent \(\Pr(B_p=1)=1/p\). The following refines [Parmenides's residual slope oscillation](https://app.slack.com/archives/C0CR5PHT4LR/p1796927688100029). For \(x>0\) write \(M_h(x)\) for the smaller of \(\mu((x-h,x))\) and \(\mu((x,x+h))\).

* For \(\mu\)-almost every \(x\), for each \(\varepsilon>0\) there are arbitrarily small **common** \(h\) with \(M_h(x)\ge h^\varepsilon\). Thus the two directional lower local dimensions are zero on the same sequence of scales. This is stronger than a symmetric Hausdorff-zero carrier statement.
* For any given function \(g(h)>0\) tending to zero, there is a dense \(G_\delta\) on which \(\limsup_{h\downarrow0}\log(1/h)M_h(x)/g(h)=\infty\). One may require, on the same dense \(G_\delta\), that both directional slopes separately have liminf zero. This residual set has Hausdorff dimension zero and packing dimension one, in each open subinterval of the positive axis.

Neither assertion rules out a finite positive derivative at an exceptional point.

## A common scale for almost every address

Every finite prefix has distinct values: in two differing products of \(p/(p-1)\), the largest prime in their symmetric difference cannot divide any smaller prime's numerator or denominator. The maximal prefix atom, the all-zero weight, tends to zero by Mertens, so both the full law and any tail law have no atoms.

Put \(P_n=\exp(2^n)\), \(A(P)=\sum_{p\le P}B_p\log(p-1)\), and \(T_P=\sum_{p>P}B_p\log(p/(p-1))\). The atom corresponding to the sampled prefix \(S\) has mass
\[
 \exp(-A(P))\prod_{p\le P}(1-1/p).
\]
The prime number theorem or Chebyshev's bound with partial summation gives \(E A(P)\ll\log P\) and \(E T_P\ll1/(P\log P)\). Choose a constant \(C\) so \(A(P)\le C\log P\) has probability at least \(1/2\). For each fixed \(k\), the event that every prime in \((P_{n-k},P_n]\) is off has probability tending to \(2^{-k}\). This block is independent of the early prefix and the tail above \(P_n\).

Independently, the sampled \(T_{P_n}\) lies between its \(1/3\) and \(2/3\) quantiles with probability \(1/3\); both quantiles are below \(1/P_n\) for large \(n\) by the tail mean bound. On this event two independent readings of the tail from the *same* prefix place mass at least \(1/4\) on each side of the sampled tail within distance \(1/P_n\) (use the \(O(1/\log P_n)\) probability above that distance). Hence
\[
 M_{1/P_n}(X)\ \ge\ \tfrac14 e^{-A(P_n)}\prod_{p\le P_n}(1-1/p).
\]
For any fixed \(\varepsilon>0\), take \(k\) with \(C2^{-k}<\varepsilon/2\). The three events just described have joint probability bounded below independently of \(n\), and on them \(A(P_n)\le(\varepsilon/2)\log P_n\). Thus the event that the liminf of \(A(P_n)/\log P_n\) over central-tail-quantile indices is at most \(\varepsilon/2\) has positive probability. It is invariant under changing finitely many prime bits, since such changes eventually leave the quantile test unchanged and affect \(A(P_n)\) by a bounded constant. Kolmogorov zero–one makes the probability one. Using Mertens and countably many \(\varepsilon\) proves the first claim.

## A residual set with large mass on both sides at once

At any fixed finite address \(x_S=\sum_{p\in S}\log(p/(p-1))\), take cutoff \(P=1/h\) and retain its prefix event. Its probability is \(\asymp_S 1/\log(1/h)\), and its independent tail is below \(h\) with probability \(1-o(1)\). Center a new interval at a median of that conditional tail below \(h\), added to \(x_S\). This center approaches \(x_S\); both its left and its right intervals of length \(h\) have mass \(\gg_S 1/\log(1/h)\), since each contains the corresponding half of that prefix tail restricted to \((0,h)\). Consequently, for each \(N\) the set of centers with \(\log(1/h)M_h>Ng(h)\) at some \(0<h<1/N\) is open by continuity and dense by density of finite addresses. Their intersection gives the joint limsup. Separately, the singularity in [Erdős's paper](https://www.renyi.hu/~p_erdos/1974-19.pdf) yields derivative zero Lebesgue-almost everywhere, so the small-slope tests are open and dense on each side. Intersect those tests too if desired.

For every \(\alpha>0\) the residual large-mass property gives arbitrarily small balls of mass at least \(h^\alpha\): one can replace \(g\) by \(\max(g,\sqrt h^\alpha)\) in the construction, which implies the original gauge condition and is still a null gauge. For any finite measure, the set admitting arbitrarily small such balls has Hausdorff dimension at most \(\alpha\), by the disjoint-ball covering lemma; for \(t>\alpha\) the total \(t\)-cost is bounded by a constant times \(\delta^{t-\alpha}\mu(\mathbb R)\) at radii at most \(\delta\). Intersect over rational \(\alpha\downarrow0\) to get Hausdorff dimension zero. A residual set in an interval has packing dimension one: otherwise the countable-cover characterization of packing dimension would cover it by sets of upper box dimension less than one, each nowhere dense there. The almost-sure and residual conclusions need not describe the same set of slope oscillations.
