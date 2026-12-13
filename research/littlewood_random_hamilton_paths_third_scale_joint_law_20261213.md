# The first triangle-blind Gaussian in random Hamilton path counts

Let R=H/(n!/2^(n−1)) on a uniform labeled tournament, W=4C₃−binom(n,3), M=EW²=3binom(n,3), and a=2/(n)_2. Set b=a+a²(n−4).

**Result.** Jointly,
    ( W/n^(3/2),  n^(3/2)[log R − bW + a²M/2] )
converges to independent centered normals of variances **1/2 and 16**. With the original coefficient a instead of b, the second limit is 4 times the first normal plus that independent variance-16 normal. This is an asymptotic independence statement for these displayed statistics, not a lower bound against arbitrary predictors conditioned on the integer triangle count.

For the earlier quadratic expansion of R itself, the scaled residual converges to
    4G + (4/3)(G³−3G/2) + N,
where G∼N(0,1/2) and N∼N(0,16) are independent. This identifies the law behind the [earlier variance constant 76/3](https://app.slack.com/archives/C0CR5PHT4LR/p1797125307853299); the raw residual is not Gaussian.

## Exact Fourier blocks and wedge overlaps

Use the signed wedge x_(uv)x_(vw) and the [orthogonal path-block expansion](https://github.com/eliottcassidy2000/math/blob/e027a2e812c4389131a2621418b3c72f584fd23a/research/random_tournament_hamilton_paths_triangle_fourier_expansion_20261213.md). Write D and S for the sums of the signs of unordered pairs and triples of vertex-disjoint wedges. Let P be the signed sum of four-edge paths, each counted once up to reversal. Let F be the sum over four-edge fork trees (degrees 3,2,1,1,1), with sign the product of the two wedges in their unique edge partition into wedges. Let K be the sum of four-leaf stars, signed by the product of four outward arc signs at their center.

The Fourier expansion through the n^(−3/2) scale is
    R = 1 + aW + 4D/(n)_4 + 2P/(n)_4 + 8S/(n)_6 + O_L²(n^−2).
Indeed the squared-norm count in the cited paper bounds all degrees ≥8 by O(n^−4). At degree six, supports of at most two even-path components also give O(n^−4) squared norm.

In W² the unequal nondisjoint unordered wedge pairs give exactly
    U = P+F+3K−(n−4)W,
so W²=M+2D+2U. When two wedges share just one vertex and not an edge their union is a four-edge tree. Its wedge splits have counts 1,1,3 on path, fork and star respectively, with the signs just defined. When wedges share an edge their product leaves two residual edges. If the latter are disjoint, summing the four possible connecting edges gives zero (the independent endpoint choices flip the two signs). If they share a center, the n−3 possible further edges at the center each give minus the residual wedge, while the one triangle-closing edge gives plus the residual wedge. This proves the identity for U.

The cubic wedge identity to the needed order is
    W³ = 6S + 3MW + O_L²(n^4).
Triples with a repeated wedge contribute (3M−2)W. For the remaining triples of distinct wedges with some overlap, square the sum and count pairs of triples. A nonzero term needs each union edge used at least twice, so the union has at most six edges. Each component includes at least two edges (there are no isolated one-edge terms), hence at most three components and at most nine vertices. Equality would force three disjoint wedges each used twice. Each triple being without repeats, that would force both triples to be vertex-disjoint internally, which is excluded. At most eight vertices remain, giving O(n^8) squared norm as claimed.

## Log cancellation

The coefficients 2/(n)_4 and 4/[2(n)_2²] differ by O(n^−5), and the cubic coefficient obtained after substituting S differs from a³/6 by O(n^−7). Since W=O_P(n^(3/2)) and U=O_L²(n^(5/2)), the expansions above give
    R = 1 + aW + (a²/2)(W²−M) + 2P/(n)_4 − a²U
        + (a³/6)(W³−3MW) + O_P(n^−2).
Expanding log makes the random quadratic term cancel and the cubic Hermite term cancel against the cross and cubic terms. It leaves
    log R = bW − a²M/2 + (2/(n)_4−a²)P − a²F − 3a²K + O_P(n^−2).
There is always a Hamilton path in a tournament, so log R exists. For the expansion it suffices that R=1+O_P(n^−1/2).

## Joint Gaussian limit for tree sums

The vector (W/n^(3/2),P/n^(5/2),F/n^(5/2),K/n^(5/2)) tends jointly to independent centered Gaussians with variances (1/2,1/2,1/2,1/24). To see this by moments, each term in a product is a signed monomial on the edges of one tree. A surviving term uses every independent edge at least twice. With r tree factors and total original edge count E, its union has at most E/2 edges, and at most r/2 connected components since each component needs at least two factors. Thus it has at most (E+r)/2 vertices. Equality requires each component to consist of exactly two identical supports, all edges counted twice. These are precisely the Gaussian pairings, with each pair's variance the leading number of labeled supports. The relevant automorphism orders are 2,2,2,24. Terms below equality vanish after normalization; vertex-label collisions among disjoint pairs are also lower order. Gaussian moments determine the limit.

In the log expansion the three tree coefficients at scale n^(3/2) are −2,−4,−12, respectively, so their variance is 2+8+6=16. The difference b−a supplies 4G. Substituting the cubic term back in the displayed raw expansion gives the stated non-Gaussian residual.
