# The critical collapse law distinguishes blue and black metagraph lines

Let T be a uniformly chosen physical marked line, and let R be the largest span needed for both endpoint reachability topologies to become indiscrete (possibly infinite). This extends the [first-shell inverse](README.md) and Euler's typical scale to its critical-window distribution. Write
`p_s=2^(2−s(s+1)/2)`.
If n and s tend to infinity with n p_s→λ for 0<λ<∞, then
`P(R≤s | uniform black) → exp(−λ)`,
`P(R≤s | uniform blue)  → exp(−λ/2)`.
In either law the probability outside {s,s+1} tends to zero. The half-rate is a genuine color distinction even though both first-order scales are sqrt(2 log₂ n). These are uniform marked lines, not uniform merged node pairs.

## An interior cut is monochromatic

For an interior cut j far at least s from the ends, there are exactly M_s=sum_(l=2)^s l=s(s+1)/2−1 crossing pins of span up to s. The cut still survives at one endpoint iff these bits are all the same. Thus its probability is p_s=2^(1−M_s). Count cut events without naming which endpoint survives, so complement pairing has no effect.

Events for cuts at distance at least s depend on disjoint pin sets, hence are independent. At distance d with 1≤d<s, the two sets intersect. If both events occur all bits in the union must have the same value. At least s−1 pins in the second cut's set are new: for each length l=2,…,s, the two length-l index intervals of crossing pins are displaced and the second contains at least one new index. Therefore each overlapping joint event has probability at most p_s·2^(−(s−1)). At most O(s) boundary cuts were excluded, and each has at least s−1 pins, so their total event probability is o(1).

Use the dependency-neighborhood Poisson bound of [Arratia, Goldstein and Gordon, Theorem 1](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf). The two terms are O(n s p_s²) and O(n s p_s 2^(−s)); the outside-neighborhood term is zero by disjointness of the pin sets. Both tend to zero in the critical regime, and the mean tends to λ. The count converges in total variation to Poisson(λ), giving the zero-event limit. The blue fraction of uniform lines is 2^(Omega−m)=o(1), so conditioning instead on black changes this limit by o(1).

## Blue replaces cuts by mirrored cut pairs

A blue tiling chooses one independent bit per reflection orbit. A cut and its reflected cut have exactly the same survival event. Retain only one side of the board and discard O(s) cuts near its two ends to ensure every pin used by a retained cut lies wholly in the left half. Thus there are n/2+O(s) representative cuts; their reflection orbits are distinct within the left chart, and the same local dependence estimates apply. For the discarded cuts, even if all their pin counts halve upon identifying reflection orbits, there are at least (s−1)/2 independent bits at each. A union bound O(s·2^(−(s−1)/2)) tends to zero. The representative count is therefore asymptotically Poisson(λ/2).

## Why there are only two adjacent scales

At s+1 the interior expected number is smaller by the factor 2^(−(s+1)); boundary probabilities still vanish, so collapse is complete with probability tending to one. At s−1 the mean grows by 2^s. The same dependency calculation yields variance O(mean), since each overlap contribution is at most the cut probability times 2^(−(s−2)), and there are O(s) neighbors. Chebyshev therefore shows some cut survives at s−1 with probability tending to one. This argument applies to the ordinary chart and the folded blue chart. For example along n≈λ·2^(s(s+1)/2−2) the two adjacent scale probabilities have the explicit color-specific limits displayed above.
