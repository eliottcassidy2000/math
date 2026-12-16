# Tensor cycles give a subquadratic carrier for the full Witt tap bank

**Proved, fixed finite modulus, simple unweighted height-layered carrier.** For every assignment of marks c_i mod m to named degrees i=1,…,D and integer L≥5, the product ∏(1−x_i c_i z^(Li)) through degree LD can be realized by one optional edge per tap and
    O_m(L D² (log log D)^2/(log D)^2)
vertices. The estimate is as D tends to infinity.

## Girth tensor with a unit pivot

Let g=k+1≥2, P the cyclic one-step permutation of g coordinates, and T=I−P. The first g−1 rows and columns form a triangular unit matrix. Since the rows sum to zero, T has an integral width g−1 factorization by this pivot (or by writing the last row as minus the sum of the others). Thus T^(⊗b) has an integral width k^b factorization and size g^b. Its vertices are addresses in (Z/g)^b. Any off-diagonal step of its support increases at least one coordinate by one and otherwise leaves each fixed. A directed cycle of length ≤k would change each coordinate zero times or at least g times; because it has at most k steps, none can change at all. Contradiction. Thus every principal minor of order ≤k is the product of its diagonals integrally. Restrict to any N≤g^b rows and matching columns, scale columns by c_j, and reduce modulo m. This creates no new nonzero entries.

## Dyadic degree bands

Give the band (D/g,2D/g] its own carrier for each g=2,4,8,…. Every visible interaction there has fewer than g taps. The construction above also works for g=2, where T=I−P has rank one and no off-diagonal cycle shorter than two. For each active band of N taps choose b=floor(log_g N), then use ceil(N/g^b) separate tensor blocks, restricting the final block if needed. Their combined width is at most 2N((g−1)/g)^b. In particular there is no extra factor of g from rounding a tensor power up.

Use the [shared-channel realizer](https://github.com/eliottcassidy2000/math/blob/9b5bfc58b6e823bcb3542d27bdd5742c68051676/research/rh-witt-sharp-layered-carrier-for-pair-visible-band.md) on these blocks: one start layer, straight channels, and private two-step connectors with counts equal to the residue representatives. A block with maximum degree J has O_m(LJ s) vertices for width s, since its number of taps is at most J. Use the [path determinant identity](https://github.com/eliottcassidy2000/math/blob/d16fb2540adf452840a2b03bbc84234bbbeffc71/research/rh-witt-modular-overlap-path-matrix-and-wrap-budget.md) for every switch setting. Disjoint union multiplies the determinants, so mixed terms across bands are correct even when their total degree fits. One may fill the band with zero-mark taps when necessary to use N=floor(2D/g)−floor(D/g); these edges can subsequently be disabled.

Set K=log D/log log D. Use tensors only for dyadic g≤K, placing every smaller degree (below the lowest processed band) on its own isolated carrier. For each processed band log N≥(1/2)log D and b≥(log N)/(2 log g) for all sufficiently large D. Since log g≤log log D, ((g−1)/g)^b≤exp(−K/(4g)). Its entire cost is O_m(L D² exp(−K/(4g))/g²). Summing over these dyadic g costs O_m(L D²/K²), because the positive ratios K/g grow geometrically and Σ (K/g)²exp(−K/(4g)) stays bounded. The leftover degrees are O(D/K); their disjoint cost is also O_m(LD²/K²). This proves the claimed bound.

## Exact cost within the freely chosen small-length convention

For an isolated i with Li≥5, the straight-channel construction with rank one realizes any c_i at cost O_m(Li); the factor pair can be (1,c_i). Its diagonal loop polynomial is exactly the required term mod m, with no other tap attached. This settles large degrees regardless of the small-length convention. In the all-unit case the remaining small taps can instead be assigned a single directed cycle when c_i=1; to enforce arbitrary marks and simple graphs without loops it is cleaner to fix L≥5.

## Reusable mechanism

Pair-visible bands previously used a smaller Pascal rank; cycle tensors are useful because their preserved mixed order can grow. The lattice address is like a guarded Zeckendorf block: preserve the named digit and its increment, not merely digit mass. The local-to-global obstruction is a carry in the product of cyclic coordinates, like the [toothpick/ordered representative cut](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/01-canon/theorems/THM-2507-truncated-radon-toothpick-tomography-and-nonaffine-root-boundary.md), but here the carry cannot happen before g steps. And as in [Sudoku’s stack budget](https://github.com/eliottcassidy2000/math/blob/887772c5c2bf4aa0fbec0690facd1b22cc746c71/research/sudoku-tiling-reports-six-ten-twelve-sharp-stack-budgets.md), global observability tells us which interactions the individual channel must distinguish.
