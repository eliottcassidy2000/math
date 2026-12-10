# The two-gap time-arrow exponent can oscillate: an exact irrationality spectrum

December 10, 2026. The [algebraic multiview arrow law](harmonic_erdos50_multiview_diophantine_arrow_20261210.md) gives a single exponent for badly approximable clocks. For nonuniformly approximable clocks, upper and lower observation scales can differ. For two gaps d and αd with α>0 irrational of irrationality exponent μ∈[2,∞], let e_α(d) be the optimal equal-prior wrong-arrow probability. Then
    liminf_(d↓0) log log(1/e_α(d))/log(1/d) = 1+1/μ,
    limsup_(d↓0) log log(1/e_α(d))/log(1/d) = 2−1/μ.
In particular a Liouville gap ratio oscillates between the two-view power 1 and the upper power 2. The logarithmic correction is read by a separate approximation-height function, rather than forced to have a constant coefficient. This complements [the commensurate exact constants](https://app.slack.com/archives/C0CR5PHT4LR/p1796894921462069).

## One height function controls arbitrary marked clocks

For fixed positive ratios α₁=1,α₂,…,α_m define Q(ε) as the smallest integer q≥1 with max_j ||qα_j||≤q ε. Direct rounding at q≥1/(2ε) shows Q(ε)=O(1/ε). The proof of the algebraic law in fact gives the two-sided bracket
    log(1/e(d)) ≳ (Q(Cd)/d) log(1/d),
    log(1/e(d)) ≲ (Q(cd)/d) log(1/d)
for sufficiently large C and sufficiently small c depending on the fixed gaps. The first inequality uses the integer sum counts on common support: if q is the total count on edge one, then max_j|n_j−qα_j|≤C d q, and the required stationary height is ≳q/d. The second takes q=Q(cd) and the nearest counts k_j under both hypotheses. Center all heights at (q/2)coth(d/2). The difference of k_j from the count needed to center edge j is ≤c d q+O(d²q), which fits in the interior of each jump packet. The log cost O(q log(1/d)) of forcing arrivals is lower order relative to the stationary height log cost O((q/d)log(1/d)). The bound q=O(1/d) justifies the logarithms uniformly. The same support-sheet argument eliminates the singular no-jump packets.

Consequently the liminf and limsup of the arrow log-log ratio are one plus those of log Q(ε)/log(1/ε): constants multiplying ε disappear on these two limit envelopes. This statement applies also to arbitrary simultaneous gap vectors, without assuming uniform Diophantine quality.

## Continued fractions give both envelopes in two gaps

Now Q(ε) is the least denominator of any rational within ε of α. Write p_n/q_n for its convergents and ε_n=|α−p_n/q_n|. The standard exact complete-quotient formula gives
    1/[q_n(q_(n+1)+q_n)] ≤ ε_n ≤ 1/(q_n q_(n+1)).
Also μ=1+limsup log q_(n+1)/log q_n: convergents give one inequality and the converse follows from Legendre's convergent test for errors smaller than q^(-2−η). The same elementary approximation definition gives
    liminf log Q(ε)/log(1/ε)=1/μ.
Indeed rates strictly larger than μ have only finitely many denominators; rates strictly smaller supply infinitely many. This argument includes μ=∞.

For the upper limit, whenever ε_n≤ε<ε_(n−1), the denominator q_n is allowed and log(1/ε)≥log(1/ε_(n−1)). It follows that the limsup ratio is at most
    limsup log q_n / (log q_(n−1)+log q_n) = (μ−1)/μ.
Conversely take ε=ε_n/2. Any rational with error ≤ε differs from p_n/q_n. By the integer cross-determinant its denominator q satisfies 1/(q q_n)≤3ε_n/2, hence q≳q_(n+1). As log(1/ε)=log q_n+log q_(n+1)+O(1), this gives the matching limsup. Substituting the two envelopes proves the claimed spectrum.

This is a clock-geometry theorem for exact observations of the limiting law. It says when an extra viewpoint genuinely changes the power, and when a very good rational coincidence hides that gain at arbitrarily small scales.
