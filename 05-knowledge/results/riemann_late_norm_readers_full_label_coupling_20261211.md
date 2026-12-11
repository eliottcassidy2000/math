# The entire labeled late-reader set can be replaced by independent sampling

In the [finite-field fixed-count window](https://github.com/eliottcassidy2000/math/commit/160b1d8dc5e4092f188a5a11ca7aabfb2f38e3d2), not only the count but the **whole labeled set** of surviving readers has an independent model in total variation. Let \(G={n\brack h}_q\), let \(p=1-q^{-h}\), and independently activate each dual \(h\)-space with probability \(p^M=\lambda_n/G\). If \(\lambda_n=Gp^M\to\lambda\in(0,\infty)\), the resulting random set and the actual surviving set have total variation distance \(o(1)\) on the power set of the finite Grassmannian. This holds for \(h=o(n)\), fixed \(q\), \(q^h>2\), under the original exponential Fourier-uniformity hypothesis.

Thus any statistic of the actual labels can be carried along, not only a fixed Gram test. For example this subsumes the [late polar-Gram mark](https://app.slack.com/archives/C0CR5PHT4LR/p1797023722072169?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) and also applies to tests that change with \(n\) or choose an adaptive quotient based on the observed labels.

## The missing Palm information

Fix a direct-sum set \(D\) of \(k\) reader spaces, where \(k\) is bounded. The uniform success estimate gives
\[
 \Pr(D\subseteq\mathcal S_n)=(1+o(1))p^{kM}.
\]
More strongly, uniformly in those \(D\), conditional on their success the number of **additional** successes tends in total variation to \(\mathrm{Poisson}(\lambda)\). This is the original pruned-moment proof with the span of \(D\) already installed. In detail, for a further ordered tuple of \(\ell\) reader spaces extending \(D\) directly, its conditional probability of success is \((1+o(1))p^{\ell M}\), by division of the two direct-tuple estimates. The conditional minimal-relation argument applies with \(k+\ell\) plant spaces and makes the *whole* collection direct with probability \(1-o(1)\). Greedily keep additional successes extending the current span, initialized with \(D\); the corresponding factorial moments are \(\lambda^\ell\). The estimate with \(k\) plants makes pruning change the additional count with probability \(o(1)\). Every bound is uniform in the labels, so the same limit holds along any adversarial sequence of plants.

Consequently
\[
 \Pr(\mathcal S_n=D)=(1+o(1))p^{kM}e^{-\lambda}
\]
uniformly over bounded-size direct sets. The independent activation probability of this exact set is \(p^{kM}(1-p^M)^{G-k}\), asymptotic to the same expression. The sum of absolute differences over these configurations is \(o(1)\) by uniform relative error. The independent activation model is tight and direct with probability \(1-o(1)\), as bounded collections drawn uniformly from the Grassmannian are direct when \(h=o(n)\). The actual model has the same two properties by the earlier proof. Truncate the cardinality at a large constant and remove the exceptional configurations to obtain total variation.

## Clocks with labels

On any fixed bounded window after a critical count, one may first independently activate labels at the starting count, then attach independent geometric residual lifetimes. The coupling holds jointly with the full collection of labels: first use the set coupling; conditional on any bounded direct active set and the entire observed stream, the bounded future output restrictions have uniform error by Fourier balance and the removed fraction bound. At fixed \(h\) this proves a labeled version of the [lattice clock](https://github.com/eliottcassidy2000/math/commit/c2f4aebfc031e3729e0f615e95c05ea76450d5cf). At growing \(h=o(n)\) it remains valid through \(O(q^h)\) further revealed rows, since the Fourier and depletion errors are exponentially small even on the full direct span. In either case this is an entire configuration coupling, not an assertion that independently chosen actual arithmetic marks satisfy the hypotheses.
