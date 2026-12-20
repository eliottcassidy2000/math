# The fixed-mass readout has a larger exact upper box dimension

The [Hausdorff dimension](https://github.com/eliottcassidy2000/math/blob/7bf6660bfbaafa63859ca20bfe8276e427ea9afc/research/cauchy-gilbreath-crt-exact-full-fiber-moment-dimensions.md) of a full cube-spaced fixed-mass order-k read is 6/(3k+1), while its [Assouad dimension](https://github.com/eliottcassidy2000/math/blob/167ab5a435babcb6b08805185f033a57febb0bc9/research/gauss-gilbreath-crt-full-fiber-assouad-extremes.md) is one. Its **upper box dimension is exactly 8/[3(k+1)]**. For raw crossover score k=2, so the three dimensions are 6/7, 8/9, and 1. This proof does not compute the lower box dimension.

Let s be a node's remaining mass. Keep the earlier estimates: at most O(s^(−2/3)) children, residuals of size at most O(s^(4/3)), node diameter O(s^β) with β=k+1/3, and a uniform gap at least c s^g between distinct children, where g=k+1=β+2/3. The estimates also apply to raw score by the quadratic approximation. Finite terminal children, if any, are included as singletons.

## Upper cover

For any η>0, the sum of s^(2+η) over the full tree of positive-residual nodes is finite after taking the starting mass small enough. Indeed the sum of the child weights is at most O(s^(−2/3) s^[(4/3)(2+η)])=O(s^(2+4η/3)), a uniformly contracting factor relative to the parent weight.

At resolution ρ, recursively descend only into children whose residual diameter bound exceeds ρ. At a visited parent the remaining small children fit either one interval per child (up to an absolute factor from the diameter bound) or a regular mesh of the parent band. For each visited s, with s^β≳ρ, their cost is

    O(min(s^(−2/3), s^β/ρ))
      ≤ O(ρ^(-(8/3+η)/g) s^(2+η)),

provided 2+η<β. To see the inequality, divide by s^(2+η), split at s=ρ^(1/g), and note that s^(β−2−η)/ρ increases below that split, while s^(−8/3−η) decreases above it. Since k≥2, β≥7/3, so η can be chosen arbitrarily small. Summing over the visited nodes and letting η↓0 proves the upper-box bound.

## Matching subsequence of resolutions

Use the [prime annulus subtree and its uniform-child probability](https://github.com/eliottcassidy2000/math/blob/7bf6660bfbaafa63859ca20bfe8276e427ea9afc/research/cauchy-gilbreath-crt-exact-full-fiber-moment-dimensions.md). At depth n the logarithmic residual lengths lie between c₀(4/3)^n and C₀(4/3)^n. Partition this interval into bins of width one, so some bin has probability at least c(4/3)^(-n). All nodes in the bin have residual comparable to one scale s_n. For every ε>0 their individual probabilities are at most O(s_n^(2−ε)): this is the annulus measure estimate with any branching exponent γ<2/3 and 3γ arbitrarily close to 2. Thus the bin contains at least s_n^(−2+2ε) nodes for sufficiently large n, since the bin-count cost is only logarithmic in 1/s_n.

Each such node has at least s_n^(−2/3+ε) annular children at the next level. Pick one point per child. They are mutually separated by ≳s_n^g, also across different parents: the first divergent ancestor has residual at least a constant times s_n, so its gap is no smaller. The cover at ρ_n a small multiple of s_n^g therefore needs at least s_n^(−8/3+3ε) intervals. Let ε↓0 to obtain the matching upper-box limsup. The bin step does not assume that every generation is synchronized.

The new exponent comes from observing a whole population of similarly sized prefixes exactly at the sibling-gap resolution. A Hausdorff cover is free not to sample every branch at that resolution. The result does not concern consecutive prime placement or the zero-score optimizer slice.
