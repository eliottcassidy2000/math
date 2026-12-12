# The recursive farthest set is metrically scaled, and template blocks lock alignment

2026-12-12. Combines [Hadamard's twisted-cube diameter](https://github.com/eliottcassidy2000/math/commit/40fcdccd0addfec2f5dfacec2f4a395e30921347), [the farthest-set and strip formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797056714671349), and [the canonical score retraction](https://github.com/eliottcassidy2000/math/commit/700a9c7bbcf54ca7887bbd992f68017e0092160d). The metric here is the completion metric in the locally transitive graph, not an assertion about ambient moves outside that class.

## Exact template substitution

For a length-k sign word u use the antiperiodic extension u_(j+k)=−u_j. Write C_(u,v)(r)=Σ_(j=0)^(k−1) u_j v_(j+r); twisted Hamming distance of the classes is (k−max_r |C_(u,v)(r)|)/2. Fix any length-m sign template b and replace u_j by u_j b. The substitution B_b maps twisted classes of length k to those of length mk: shifting the input by one twists the output by one entire block. It scales **every** distance by m.

In fact at shift mr+t, 0≤t<m, the correlation after substitution is

    α_t C_(u,v)(r) + β_t C_(u,v)(r+1),
    α_t=Σ_(0≤i<m−t) b_i b_(i+t),
    β_t=Σ_(m−t≤i<m) b_i b_(i+t−m).

The two terms come from respectively staying in a block and crossing its boundary. Antiperiodic indexing already carries the wrap sign. The sum of absolute coefficients is at most m, while at t=0 it is exactly m and the second coefficient vanishes. Thus the maximum absolute correlation is exactly m times the original one. In particular the farthest set from the constant at even length 2k, obtained by template (+,−) from length k, has its **inherited distances** doubled, not just its vertex set identified. Iterating gives the exact metric scaling through any number of halvings. These are inherited distances, not claims about the graph induced by the embedded subset.

For any m≥3 the template (−,+,…,+) forces all optimal alignments to be block aligned whenever the original maximum correlation M is positive. At any nonzero t there is exactly one mismatch in each segment of the template product, so |α_t|+|β_t|≤m−2. Consequently a non-block-aligned shift loses at least 2M in absolute correlation, or at least M in Hamming distance, against the best aligned shift. This is a concrete fixed-marker synchronization rule, not an assumption that an ambient relabeling must preserve blocks.

## Radial limit with the exact continuity correction

Let v be uniform among the twisted classes of length k and let d be its distance from the constant class. For real m>0 put

    F(m)=2 Σ_(n≥1) (−1)^(n−1) exp(−π² n²/(2m²)).

If M is a nonnegative integer of parity k, uniformly for (M+2)/√k in any fixed compact subinterval of (0,∞),

    Pr(k−2d ≤ M)= F((M+2)/√k) + O(1/k).

In particular (k−2d)/√k has this limiting distribution. It is also the law of sup_(0≤t≤1)|B(1)−2B(t)| for standard Brownian motion B.

Here is a direct finite-spectrum proof. For independent uniform signs, the prefix deviation S−2P_t is a step-two walk from S to −S; the number of words within [−M,M] is tr(J A^k), where A is the adjacency path on the M+1 sites of the correct parity and J is reflection. It has eigenvalues 2cos(π n/(M+2)), and J signs (−1)^(n−1), by the discrete sine basis. Divide by 2^k; pairing n with M+2−n gives equal terms because M and k have the same parity, and any central zero gives nothing. For x=π n/(M+2)≤π/3, replace cos(x)^k by exp(−kx²/2) with error at most Ckx⁴ exp(−kx²/2), using the Taylor remainder of log cos and its sign. Summing gives O(1/k) in the indicated range; the remaining terms are exponentially small. For uniform classes rather than words only orbits with nontrivial stabilizer can change the measure. Such a word has a shorter antiperiodic block of length at most k/3 (the repetition multiplier is odd), so there are O(k 2^(k/3)) exceptional words. The difference of the two laws is exponentially small, even after the factor 2k for comparing orbit masses.

For the Brownian interpretation, given B(1)=y, the deviation is a variance-four Brownian bridge from y to −y. The free transition density for that bridge is exactly half the density of B(1). Hence the probability of staying in [−m,m] is twice the reflected heat trace for the killed generator 2∂² on that interval, giving the same F. By the Gaussian Poisson identity,

    1−F(m)= √(2/π) m Σ_(n∈Z) exp(−2m²(n+1/2)²),

so the large-radius tail is asymptotic to 2√(2/π) m exp(−m²/2). The result concerns the radial law on the completion classes, not the distance profile inside a projection fiber.
