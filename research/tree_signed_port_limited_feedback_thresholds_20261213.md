# Limited-feedback marking thresholds for hidden tree segments

In the [signed-leaf tree model](https://github.com/eliottcassidy2000/math/blob/be9a50cbe1a7a69c04a295f770bd9da2b1905eb4/research/tree_signed_port_adaptive_minimax_budget_law_20261213.md), a segment has a hidden order of r named vertices. Marking a batch reports the positions and separates the unmarked names into gaps, but does not order those gaps internally. To finish exactly every residual gap must have size at most one. The uniform hidden permutation supplies minimax upper bounds; uniformly sampling the names at every step attains the resulting bounds on every hidden order.

## One batch

With k marks and m=r-k unmarked names, the exact success probability is binom(k+1,m)/binom(r,m). This is the ratio of placements leaving at most one name per intervening gap to all placements. Equivalently it is the product over j=0,…,m−1 of (1−(m−1)/(r−j)). For m proportional to sqrt(r), it tends to exp(−m²/r) in the sense that m/sqrt(r)→c gives exp(−c²).

## Two batches

If the first batch makes k marks, there are G runs of unmarked sites. Their mean is (k+1)(r−k)/r, by counting starts of runs; their variance is O(r) uniformly in k, for example by the bounded differences estimate on permutations since swapping two membership bits changes the run count by at most four. With the last batch marking all but one in each run, the repair cost is r−G. Take k near r/2 for the optimum 3r/4+O(sqrt(r)) marks at any fixed success level in (0,1).

For the inverse, if a last batch leaves m_i names in a run of size h_i, its conditional success factor is bounded by exp(−m_i(m_i−1)/h_i) from the one-batch product. Excess retained names t=Σ(m_i−1)_+ therefore cost at least t²/r in the exponent by Cauchy–Schwarz. This gives the converse on the same sqrt(r) scale.

## Three batches

After the first batch with density 1−q, a gap with h names can produce at most g(h)=floor((h+1)²/4)/h expected nonempty gaps in the second batch, by applying the two-batch run formula locally. For q bounded away from 0 and 1 the expected density of h-gaps tends to (1−q)²q^h. The expected optimal pre-final gap count per original vertex thus converges to
[
F(q)=(1-q)^2sum_{h≥1}q^h g(h)
=q/4+(1-q)q/2+(1-q)^2\operatorname{atanh}(q)/4.
]
The same limiting formula holds along q→0 (the gap count is at most the number of unmarked names) and q→1, where g(h)=h/4+O(1), and the number of first gaps is sublinear. The weighted first-gap total and the actual second-gap count concentrate within O_p(sqrt(r)) of their respective means. Indeed g(h)=h/4+O(1) makes the weighted total bounded-difference under swapping two initial marks, and the actual runs in the independent gaps have conditional variance O(Σh)=O(r). Uniformly near the interior optimizer, the first-gap expectation equals rF(k-adjusted q)+O(1): compare the exact falling-factorial probabilities with their geometric counterparts; the individual error is O((1+h²) a^h/r) for some a<1, and end gaps contribute O(1). The last-batch inverse from the two-batch case still applies.

The sharp leading cost at fixed nonzero success is 1−max F(q)=0.69986863… times r (with an O(sqrt(r)) window). The first batch marks approximately 0.33406r. For comparison: limiting costs are 1 for one batch, 3/4 for two and 2/3 for unrestricted feedback, where the latter is the local-maxima law in the linked paper.

These are exact reconstruction probabilities with exact joint score laws, not tests using finitely many random orientations.
