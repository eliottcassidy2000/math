# Least-skew weights for deterministic Ferrers panels

[Weil's weighted-panel threshold](https://github.com/eliottcassidy2000/math/blob/f31537f314b26c39e9e22256106f7cd8ed320521/research/gilbreath-ferrers-weighted-panels-logarithmic-threshold.md) optimizes the number of labels. Here fix that number m and minimize the largest panel weight off the golden point. Put r=ρ(1−ρ)² and t=r/(1−r).

For sorted positive weights p_1≤…≤p_m summing to 1, the entire randomized frontier is reproduced exactly iff

    p_j ≤ t + sum_(i<j) p_i     for every j.

In fact the first row's digits are the subset sums of the panel weights. After dividing out the common normalization, each digit has a remaining tail in [0,t]. The first-row intervals cover the whole enclosing interval iff the largest consecutive digit gap is at most t. This is necessary, and sufficient by recursively peeling digits. If p_j exceeds the previous sum by more than t, the interval between that sum and p_j contains no digit, even after adding later weights, so the gap test fails. Conversely, adding each p_j gives two translates of the preceding digit set. Their internal gaps cannot increase on union, and any gap between their enclosing spans is at most p_j minus the previous sum. Induct from the digit set {0}.

With a cap B on the heaviest panel, the exact feasibility test becomes

    sum_(j=0)^(m−1) min(B,2^j t) ≥ 1.

For necessity the inequalities above bound p_j inductively by 2^(j−1)t. For sufficiency the list min(B,2^j t) already satisfies the digit-gap inequalities: before hitting the cap it doubles from t, and from the first capped entry onward the prior sum only increases. Scale the entire list down to sum to one; this preserves the inequalities with slack and preserves the cap. Thus the least feasible B is given by a monotone piecewise-linear equation. No finite policy search is needed.

Near (but not at) the golden density one has 1/8<r<1/7, and the optimal three-label weights in sorted order are (t,2t,1−3t). In this range the exact smallest heaviest share is 1−3t; its limit is 1−3x²/(1−x²), with x=(3−√5)/2, approximately 0.48754. At the golden point the strict-class constraint disappears, and [two named panels](https://github.com/eliottcassidy2000/math/blob/eb1081e2fef0137d3189630cc39407a1d4ecfde3/research/euler-ferrers-indexed-panels-remove-budget-holes.md) suffice. This is synthetic expected-cost time sharing, not an inference about primes.
