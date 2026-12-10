# A vanishing, equivalent odds tilt would destroy a rational positive finite totient slope

2026-12-10. [Parmenides's fixed odds tilt](https://app.slack.com/archives/C0CR5PHT4LR/p1796899086182919) turns a putative rational finite positive derivative into divergent slope in a different law. The [running-product recurrence](erdos50_rational_target_product_height_bands_20261210.md) gives this for a much weaker deformation: a single fixed tilt tending to one at the primes, unchanged on any prescribed finite prefix. The tilted measure can even be arbitrarily close in total variation and mutually absolutely continuous with the original one.

Let \(x=e^{-t}\in(0,1)\) be rational but not a finite Euler product. Assume the log-totient law \(\mu\) has positive finite derivative at \(t\). Fix \(c>0\) and a sufficiently large fixed prime cutoff \(P_0\). Define \(\widetilde\mu\) using selection odds \(z_p/(p-1)\) with
\[
 z_p=1\quad(p\le P_0),\qquad
 z_p=\exp\!\big(c/\log\log p\big)\quad(p>P_0).
\]
Then, writing \(L=\log(1/h)\),
\[
 \frac{\widetilde\mu([t-h,t+h])}{h}
 \ \ge\ (\log L)^{c(1/\log2-1)-o(1)}
 \qquad(h\downarrow0).
\]
In particular the centered slope in the perturbed law diverges at all radii, not merely on a record subsequence. This remains conditional on the finite positive slope in the original law, and does not contradict it.

## The likelihood on a local prefix

Take a fixed \(30/43<\alpha<1\) and primes up to \(Y=h^{-\alpha}\). By the [atomic tangent theorem](https://github.com/eliottcassidy2000/math/commit/658f559f34a9140d199ad2ad4a994df0489dd101), the original prefix has mass \(\asymp h\) in \([t-h/2,t+h/2]\). Within this event we can assume that its selected count \(k\) is at most \(L^2\), losing \(o(h)\) in probability: the unconditioned count has exponential moment at unit parameter \(\exp(O(\log L))\). Its likelihood ratio under the new prefix law is exactly
\[
  \frac{\prod_{p:\,B_p=1}z_p}{\prod_{p\le Y}(1+(z_p-1)/p)}.
\]
The log of the denominator is \(c\log\log L+O_{c,P_0,\alpha}(1)\) by Mertens and partial summation: the reciprocal prime measure has unit main density in \(s=\log\log p\), and the error from replacing \(z_p-1\) by \(c/s\) sums absolutely since \(\int^\infty ds/s^2<\infty\).

For the numerator, put \(Q_j=\prod_{i\le j}p_i\) in increasing prime order and \(s_j=\log Q_j\). Rational spacing ensures \(p_{j+1}\le C k Q_j\) while \(s_j\le L-O(1)\), and the last \(s_k\) exceeds \(L-O(1)\). Track the consecutive steps from the first crossing of \(s_j=(\log L)^2\) up to the first crossing of \(s_j=L/2\). The overshoots are at most a factor \(2+o(1)\), and throughout these steps
\[
 \log\log p_{j+1}\le \log s_j+o(1),\qquad
 \log s_{j+1}-\log s_j\le\log2+o(1)
\]
uniformly, since \(\log k=O(\log L)\). All primes in these steps exceed the fixed \(P_0\) for small \(h\): already \(Q_j\ge \exp((\log L)^2)\) cannot be built from the fixed finite set, and the primes are increasing. A decreasing-function integral estimate now gives
\[
 \sum_{\text{these steps}}\frac1{\log\log p_{j+1}}
 \ \ge\
 \frac1{\log2+o(1)}
 \int_{2\log\log L+O(1)}^{\log L-O(1)}\frac{dr}{r+o(1)}
 \ = \left(\frac1{\log2}-o(1)\right)\log\log L.
\]
Indeed each step with height coordinate \(r=\log s_j\) covers at most \(\log2+o(1)\) of the integral to its right. This gives the lower likelihood ratio uniformly on the retained local prefix event.

To transfer its mass to the full tilted law, require no selected prime in \((Y,1/h]\) (new probability tending to \(\alpha>0\)) and require the independent tail beyond \(1/h\) to be at most \(h/2\) (probability \(1-o(1)\), since it has mean \(O(h/L)\)). Every such sample lands inside \([t-h,t+h]\), proving the bound.

## Equivalence of laws and arbitrary small total variation

Write \(r_p=1/p\) for the original probability. The normalized one-prime likelihood factor has second moment
\[
 1+\frac{r_p(1-r_p)(z_p-1)^2}{(1+(z_p-1)r_p)^2}.
\]
The sum of the excess terms is finite by \(\sum_p1/[p(\log\log p)^2]<\infty\). Thus the finite likelihoods are an \(L^2\)-bounded martingale and converge in \(L^1\) to a density on the full configuration. The analogous inverse likelihoods under the new law have the same square-summability property, giving mutual absolute continuity. Moreover the second-moment product tends to one as \(P_0\to\infty\), so the total variation distance of the entire product laws (and hence of their log-totient pushforwards) tends to zero. The deformation is small as a measure change but magnifies exactly those local configurations forced by rational spacing. This observation is not a transfer of differentiability between equivalent measures.
