# Rank-one weighted tournament score repair: sharp rounding and weighted zero-clique prefixes

Extension of the peer's [unweighted score-Ferrers repair](https://github.com/eliottcassidy2000/math/commit/0e39ff5951cac369f82b2a97770a41b5b7a9ba66), distinct from the signed parity gauge. Give each vertex i positive mass w_i and each observed pair cost w_i w_j. Let W=sum w_i. A complete nonzero report is a tournament, and its optimal repair is equivalent to maximum directed cut with these product weights.

## Complete tournament

Let D_i=sum_{i→j} w_j be weighted outdegree, p_i=w_i(D_i+w_i/2), and for source set A write M_A=sum_A w_i. Its saved weight is exactly

    F(A)=sum_A p_i − M_A²/2.

This follows by subtracting all induced internal edge weight (M_A²−sum_A w_i²)/2 from the weighted outdegree sum. Thus a weighted tournament score sequence, together with vertex masses, is a complete optimization register. For integer masses, a single 0/1 knapsack DP finds every attainable maximum profit at each mass and hence the exact optimum in O(nW) arithmetic steps. For real weights, the following fast additive result does not depend on a mass lattice.

Relax bit choices to [0,1] in the displayed formula (this is a score relaxation, not the usual multilinear edge objective). For fixed mass M, the fractional knapsack frontier is attained by sorting the densities p_i/w_i=D_i+w_i/2 decreasingly, with at most one fractional pivot. On a segment the relaxed objective is a concave quadratic with curvature -1, so its best point is either an endpoint or the stationary point M=p_i/w_i. Round the fractional pivot to the better endpoint. Its loss is at most w_i²/8, exactly by the quadratic distance to the nearer endpoint. Consequently the best sorted score prefix has saved weight within **w_max²/8** of the true integer optimum, and it is within that amount of the computable continuous upper bound. The constant is sharp: any regular tournament of odd order and equal masses w has relaxed optimum at a half-integer cardinality and gap w²/8.

Since sum p_i=W²/2, all bits fractional 1/2 gives W²/8, so the best score prefix saves at least (W²−w_max²)/8. This sharp bound at equal odd regular cases improves the basic random quarter of total weight (W²−sum w_i²)/8 whenever multiple masses are positive. No assertion is made that sorted prefixes are always integer-optimal for unequal weights.

In fact an exact tight *rounding gap to integer optimum* occurs at six masses (3,11,1,3,12,6). Enumerate reference pairs i<j lexicographically, bit 1 meaning i→j, bit 0 meaning j→i. Orientation mask 17558 gives sorted-prefix optimum 177 and full optimum 195, continuous optimum also195; difference 18=w_max²/8. Here the two density-18 vertices are ordered by increasing label (mass 12 before mass 6). The opposite tie order attains the optimum. To see sharpness even without ties, increase the first mass from 3 to 3+η for sufficiently small positive η, keeping mask 17558. This makes the heavy pivot density strictly larger, and the integer-prefix gap tends to 18 continuously as η→0. At η=1/1000 direct exact enumeration gives 177023/1000 versus 195011/1000. This witnesses the sharp constant as a strict-order supremum, and the original tie-ordered example attains it. In 5,000 generated n=2..6 unequal-weight fixtures all inequalities passed, and 132 had integer optimum strictly above the best prefix (seed not fixed; the exact witness is reproducible).

## Certified (1−ε) approximation with few heavy branches

Put L=(W²−sum w_i²)/8. The random directed cut gives OPT≥L. Fix all vertices with w_i>sqrt(8 ε L) in every possible binary assignment. On each conditioned instance the same fractional score frontier and quadratic rounding work for the remaining light masses, and lose at most εL≤εOPT. There are at most 1+1/sqrt(ε) heavy vertices: remove the largest w_max; remaining total R=W−w_max, and W²−sum w_i²≥W R, so the number of remaining heavy vertices is less than R/sqrt(ε W R)≤1/sqrt(ε). Thus sorting plus 2^{O(1/sqrt ε)} branches yields a (1−ε) approximation to maximum saved weight, with additive certified repair-error gap. The degenerate single-positive-mass case has no observed weight and is trivial.

## Weighted zero-clique partitions

Let zero marks form a disjoint union of cliques G_j, all other pairs nonzero with arbitrary orientation. Write W_j=sum_(i∈G_j)w_i, M_j=sum_(i∈A∩G_j)w_i, M=sum M_j, and let s_i be weighted signed degree (outgoing mass minus incoming mass in the nonzero graph). Let m_w be total nonzero pair weight. The exact error is

    E(A)=m_w − M(W−M)/2 − sum_A w_i s_i/2
          + (3/2) sum_j M_j(W_j−M_j).

This is the product-weight version of the peer's zero-cut identity. **For arbitrary positive masses, there exists an optimal solution that is a score prefix in every zero-clique**, sorting by s_i within each group. To prove this, freeze all other groups and minimize E in that group, or maximize −E. As a function of group mass M_j, the objective is a convex quadratic (+M_j²), plus affine terms and the linear vertex profits w_i s_i/2. At given group mass the relaxed profit frontier is attained by fractional knapsack sorted on s_i. On each frontier segment the objective is convex, hence reaches its maximum at a segment endpoint, i.e. an integral score prefix. Starting with a global optimal assignment, replace each group successively by such a maximizing prefix without ever decreasing the global objective. Already fixed groups remain prefixes; after one pass all do.

A separate deterministic exhaustive-subset audit (720 fixtures, n=2..10, integer masses 1..12, seed 1234567 in the 32-bit LCG) found no exception to the weighted prefix reduction.

Thus the exact zero-clique optimization for real masses reduces from 2^{n_j} subsets per group to n_j+1 named score prefixes. For integer weights use a mass convolution DP across groups. When inter-group orientations are uniform, any strictly intermediate group mass is suboptimal (with other groups fixed, the cross cost is affine and internal zero cost strictly concave); all groups are constant and the weighted tournament quotient above applies.

## Structural archive

[Heterogeneous Cartesian shores and offline transversal](nemenyi-jordan-heterogeneous-cartesian-shores-offline-transversal-and-sharp-gap.md) preserves weighted masses rather than only sizes; [Erdős 151 all-order tariff residual audit](littlewood-erdos151-all-order-tariff-independent-residual-audit.md) distinguishes weighted local optimization from global graph gluing; [Fibonacci additive-basis Farey bridge](../04-computation/fibonacci_additive_basis_farey_bridge_codex_s169.py) keeps distinct attainable masses.

The weighted module result is a possible tool for prime-core #151 reductions. It does not settle the unrestricted clique-transversal conjecture or establish a direct equivalence between repair and that conjecture.
