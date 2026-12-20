# The overlap zero drift persists in finite prime blocks

For the actual overlap loss L(n,k), separate-residue mean μ(k), and floor-integral profile F of [the macroscopic calculation](https://github.com/eliottcassidy2000/math/blob/375b2702ff04e75cdcd442d091ba7db49e4d9a6d/research/shannon-erdos935-overlap-sublinear-and-macroscopic-profile.md), there is an absolute c>0 such that for fixed C and all X≤n<2X, 1≤k≤CX,

    L(n,k)−μ(k) = k F((n−1)/k) + O_C(X exp(−c E(X))),
    E(X) = (log X)^(3/5)/(log log X)^(1/5).

Use the classical [Vinogradov–Korobov quantitative PNT](https://www.sciencedirect.com/science/article/abs/pii/S0022247X23004638), θ(t)=t+O(t exp(−b E(t))). Pick y=X exp(−δ E(X)) with small δ>0. For k≤y the centered coefficients are bounded and F is bounded, so the error is O(y). Otherwise centered prime terms p≤y also cost O(y). For p>y no p² divides the block, and moving the exact mean to the p-only mean costs at most k∑_(p>y)log(p)/p²=O(k/y) by counting p²-multiples in the mean. The resulting centered loss for p≤k/2 is T_p−k/p, and for p>k/2 it is twice this, where T_p counts the block multiples of p. Boundary endpoints may be charged O(log X).

In each band expand T_p into multiplier intervals ((n−1)/j,(n+k−1)/j], clipped to that band and to [y,k]. Every nonempty pair of endpoints lies above y and below (2+C)X/j. Thus summing the PNT errors costs O_C(X exp(−b' E(X)) (1+log(X/y))). Partial summation for k/p costs O_C(k exp(−b' E(X)) (1+log(k/y))). The real integral below y costs O(y), since the centered fractional-part difference is bounded. A sufficiently small δ absorbs both errors and proves the formula.

## What this locates in actual blocks

Take k≥X exp(−c E(X)/10) and write a=(n−1)/k=h+t, h integral, 0≤t<1. Multiplying the normalized arithmetic error by a⁴ still gives o(1). For h→∞ the [Bernoulli profile](https://github.com/eliottcassidy2000/math/blob/114e79a229b6162f84bfe2f2d92b4c15395f58cf/research/nemenyi-erdos935-macroscopic-overlap-all-cusps-and-zero-drift.md) therefore locates the two finite-block sign boundaries at phases

    (9−sqrt(39))/12 + K/h,  (3+sqrt(39))/12 + K/h,

with K=0.1209189… the exact ratio of Bernoulli coefficients given there. Outside O(h^(-2))-wide windows around these phases, the actual centered loss is positive between the boundaries and negative outside. Near either exact root of F the slope is comparable to h^(-2), so ambiguity from the prime-sum remainder alone is confined to phase distance O(h² X exp(−c E(X))/k). Neither statement claims a unique finite crossing within a window. This is an unconditional overlap statistic, not a resolution of Erdős #935.
