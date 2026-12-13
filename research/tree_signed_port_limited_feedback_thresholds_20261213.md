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


## Any fixed number of batches

Set V_1(0)=0 and V_1(h)=1 for h>0. For b>=2 let V_b(h) be the largest expected number left unmarked by an exact b-batch procedure on h names. For a first batch of k names, the k+1 resulting gap lengths form a uniform weak composition of h-k, so V_b(h)=max_k (k+1) E[V_(b-1)(G)], with G one component of that composition. The uniform hidden permutation gives the upper bound; randomized selections attain it on every hidden order.

Inductively V_b(h)/h tends to L_b, where L_1=0 and L_b is the maximum of (1-q)^2 sum_(h>=1) q^h V_(b-1)(h) over [0,1], with value L_(b-1) at q=1. For q in (0,1) this follows by geometric gap frequencies and truncation. At q tending to 1 use V_(b-1)(h)=L_(b-1)h+o(h) and the sublinear number of gaps; q tending to 0 has sublinear unmarked population.



For fixed positive first-batch density, the same threshold holds for fixed positive success probability: truncate the first gaps at a fixed size. For the bounded gaps, the sum of optimal remaining-round values is a supermartingale across subsequent batches with conditional variances O(r), because gap replies are conditionally independent. The omitted long gaps account for an arbitrarily small fraction of names with high probability as the cutoff grows. Before the final batch, the potential is the number of nonempty gaps; the one-batch adjacency penalty forbids a linear excess over that count.

A separate constructive coupling gives convergence to L_infinity=1/3. Assign independent uniform priorities and process m equal consecutive priority bins low to high, marking every name in the current bin not already isolated. An interior name survives exactly if its bin exceeds both immediate neighbors' bins. A neighbor in the current or a later bin is still present when deciding the batch, so the name cannot be isolated. Conversely, if both neighbors were in earlier bins, both must have been marked: neither could already be isolated while this unprocessed name was adjacent. This gives exact limiting omission density sum_(j=0 to m-1) (j/m)^2 / m = 1/3 - 1/(2m) + 1/(6m^2). After the last batch all unmarked names are isolated. This is a constructive bound, not an optimal finite-round claim.


## Optimal universal priority bins

Within the subclass using a single predetermined partition of the uniform priority interval, let B_m be the best asymptotic omission density using m bins and B_0=0. If the last bin begins at t, the earlier contribution scales by t^3, and the last bin contributes (1-t)t^2. Thus B_m=max_t [B_(m-1)t^3+(1-t)t^2]=4/[27(1-B_(m-1))^2]. The maximizing cut is t=2/[3(1-B_(m-1))], with all earlier cuts scaled by t. The increasing sequence is bounded by 1/3 (continuous priorities); its only possible limit is 1/3. The error e_m=1/3-B_m obeys e_(m+1)=e_m-(9/4)e_m^2+O(e_m^3), so reciprocal differences give e_m~4/(9m), versus 1/(2m) with equal bins. This is sharp within the universal-bin subclass, not a lower bound on adaptive batches.
