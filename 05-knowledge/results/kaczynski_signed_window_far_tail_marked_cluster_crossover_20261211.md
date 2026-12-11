# Marked far-tail crossover for signed-window deficits

Extend [the sparse signed-window process](kaczynski_signed_window_sparse_transition_geometric_poisson_20261211.md) and [Euler's far-tail probability](https://app.slack.com/archives/C0CR5PHT4LR/p1796966506920809). Let A,B be independent random subsets of nonnegative integers, with 0 pinned at both ends and rare inclusion p in A, dense inclusion 1−p in B. Put I=min(A∖{0}), and condition on at least one missing sum K≥m. With p→0, mp²→μ∈[0,∞], the process of scaled positions p(K−m), marked by p²I, is a mixture of exactly two laws:

* With weight w=e^(−μ)/(2−e^(−μ)), there is a stopped cluster. It consists of a geometric(1/2) positive number of points with successive independent Exp(2) spacings, including the spacing from 0 to its first point. Its mark p²I tends to μ. On the finer clock the kill time p(I−m) is the final point plus one more independent Exp(2) spacing.
* With weight 1−w, there is a single point Exp(1). Its independent mark has density e^(−z)/(1−e^(−μ)) on 0<z<μ, interpreting μ=∞ as Exp(1). The component has weight zero when μ=0.

Consequently the maximum overshoot alone is Exp(1) in **both** components. The multiplicity and the marked arrival law, not the largest legal-window precursor alone, distinguish the two scales. This also transfers to finite conductor F+1 whenever p(F/2−m)→∞, using [Euler's finite overlap estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796966519635589).

## Cluster before arrival

Write q=1−p, r=pq, and D=(1−r)^(m−1). For K<I, a missing sum is exactly a B hole. Before m, require all positive A positions less than m vacant, at cost q^(m−1). From m onward each tick is quiet with probability q²; otherwise its type is A arrival (probability p) or B hole while A is still vacant (probability qp). The spacing to the next nonquiet event and its type are independent, since their joint probabilities factor into powers of q² times the type rates. Thus the probability of a nonempty pre-arrival cluster is

    q^(m−1) · qp/(p+qp) = q^m/(2−p).

Relative to D this tends to e^(−μ)/2. Conditional on the first event being a hole, it is followed by fresh typed events until an arrival, so the cluster has a positive geometric number of points. The scaled event spacings are independent Exp(2) in the limit, including the final spacing up to the kill event. The kill mark p²I=mp²+p·p(I−m) tends to μ in the component whenever it has positive limiting weight.

## Isolated post-arrival mark

Let E_k mean k is missing. Retain k=m,...,m+L with L=min(ceil(4 log(1/p)/p), floor(F/2)−m) for finite F, and the first bound alone in the independent model. In both cases pL→∞ and p²L→0; the discarded expected count is o(D) by the exact one-point formula (or its finite upper bound). This also makes the truncated condition and the full tail condition equivalent with relative error o(1), since the pre/post mass below is bounded away from zero relative to D.

Given E_k, A_k=0, B_k=0, and the k−1 interior pairs (A_i,B_(k−i)) are independent conditioned not to be (1,1). Therefore the A_i are IID with tilted success π=p²/(1−r). The first success i<k is exactly the post-arrival mark I. For such a k with I=i, any later E_(k+d), d≤L, needs the two fresh endpoint bits (cost r) and the additional B hole at k+d−i. If d≠i this additional hole has conditional probability p: its old A-partner at i−d is pinned absent when positive, or it is a fresh B coordinate. If d=i, it reuses B_k=0. Hence the conditional expected number of later misses is at most r[1+pL]=o(1). Charging to the earlier post-arrival miss proves that multiple post-arrival points have probability o(D). If a pre-arrival point coexists in the truncated interval, the first interior success i must be in an interval of length L between m and k. Its conditional chance given E_k is O(πL)=o(1). Sum expected later or conflicting marks using Σ P(E_k)≤D; this controls both exceptional events at relative scale o(D).

For a bounded continuous function of the position and arrival mark, the surviving post-arrival law is consequently read from

    Σ_(k≥m) r(1−r)^(k−1) Σ_(1≤i<k) π(1−π)^(i−1) test(p(k−m),p²i).

Dividing by D turns the first factor into the law of a geometric offset with probability r, converging to Exp(1) on the p-clock. Before the condition i<k, the second factor is an independent positive geometric time, tending to Exp(1) on the p²-clock. For typically bounded p(k−m), the cutoff p²k tends to μ. This proves the post mass D(1−e^(−μ)+o(1)) and the independent truncated mark. Combine with the pre count and normalize. For finite F the required bits and the two endpoint streams agree exactly with the two-ended model over these truncated windows; first-arrival marks beyond the observed pre window are immaterial after truncating their tight overshoots. Euler's shifted-chain bound supplies the same o(D) tail control there.

## Three archive draws

* [Dickman high-cutoff escape clocks](dickman_high_cutoff_exceedances_poisson_and_record_window_gamma_20261210.md): the exit and arrival clocks can have different scales and need separate marks.
* [Movable-short Collatz cluster marks](collatz_movable_short_marked_clusters_20261211.md): preserve the conditional cluster's size and interior times, not just its maximum.
* [Canonical marked totient records](erdos50_canonical_marked_poisson_records_20261210.md): while reading a rare late event, tilt the earlier arrival mark explicitly before asserting independence.
