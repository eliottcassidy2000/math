# Sharp Wasserstein stability for sparse shifted-rank curves

The [hidden-split lower bound](https://github.com/eliottcassidy2000/math/blob/06c72fc94617d6b4be7e7cab6360f12238144082/research/project11-sparse-shifted-rank-hidden-split-linear-lower-bound.md) concerns exact named atom recovery. A different, stable output is the law in Wasserstein distance. Let μ and ν each have at most K atoms in (0,1], with the same mean, and put F_μ(h)=E_μ min(h,X). Then
[
  W_1(\mu,\nu)\le (4K-4)\|F_\mu-F_\nu\|_\infty.
]
The constant is sharp for every K≥2, even when the common mean is given in advance and all atoms must be interior. This bound requires neither mass nor spacing separation.

Indeed for G=F_μ−F_ν, G' is the difference of the tail functions almost everywhere, so W₁ is the total variation of G. Before the first atom of either law G=0 because both are probabilities; after the last G=0 by equal means. There are at most 2K−1 affine segments between these two endpoints. If there are m≥2 segments, the first and last each contribute at most ε=‖G‖∞, and every other contributes at most 2ε. Thus total variation is at most (2m−2)ε≤(4K−4)ε. With fewer segments G is identically zero.

For sharpness, take 2K equally spaced interior breakpoints symmetric around the given common mean. Put a continuous piecewise-affine G equal to zero at the first and last breakpoint, with its 2K−2 interior breakpoint values alternating +ε, −ε, beginning positive. Extend by zero outside. The jumps of its slopes alternate sign, with K positive and K negative jumps. Let ν carry the positive jumps as masses, μ the negatives taken in absolute value, dividing both by their common mass. They have equal means because G vanishes outside the interval, and reflection swaps the signs of the jump measure, so the common mean is the prescribed midpoint. The resulting transform difference is G up to a constant positive factor, and every variation inequality is saturated. For K=1 the supplied mean determines the law.

**Finite-read consequence.** If two such candidate curves match a given set of recorded values within noise η on a mesh of maximum gap Δ, including the supplied endpoints, then their distance is at most (4K−4)(2η+Δ/2). Their difference is 1-Lipschitz since each derivative lies in [0,1]; take the nearest mesh point. This concerns measurements of F itself (raw rank F(h)/h can first be multiplied by h). The result gives metric stability, not exact atom recovery from rounded data and not recovery of named cells that contribute equal distances.
