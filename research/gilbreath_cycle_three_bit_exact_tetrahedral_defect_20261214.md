# Three-bit cycle cut deficit: one optimally completed cubic mark

The [Lucas cycle matching theorem](https://github.com/eliottcassidy2000/math/blob/d497d00d2c826934c06852d6ca451444e26abd27/research/gilbreath_lucas_cycle_cut_gap_simplex_sharp_20261214.md) converts the integral cut price to maximum perfect matching in the metric of the low prefix words. The [unbalanced width bound](https://github.com/eliottcassidy2000/abstract-structures/blob/6bce8164e910a88a17707dd7a9055ade213da966/cards/marked-ray-escape/lucas-cycle-unbalanced-width-bound.md) gives a lower bound. For up to three active bits we give the **exact** price, allowing arbitrary imbalances and positive unequal weights.

## Balanced completion, exactly, not as a perturbation

Let N be even, let k_j be each bit's minority count, and let w_j>0 be its price. The median bill is M = sum_j w_j k_j. Write C for maximum perfect matching weight in weighted Hamming distance. In coordinate j mark the minority +, and complete it to exactly N/2 plus signs by choosing additional vertices; choose these independently across coordinates. (In a tie no padding is needed.) For a completed array let M'=N sum_j w_j/2 and let C' be its maximum perfect matching weight. Then

    M - C = min_over_balanced_completions (M' - C').

Proof. In any given matching the loss from M in coordinate j is 2 w_j times the number of edges with two original minority endpoints. Every such edge still has two plus endpoints in any completion, proving one inequality for every matching and completion.

For the converse, fix a matching. Suppose a edges have two minority endpoints; k_j-2a edges are mixed; N/2-k_j+a edges have no minority endpoint. Need N/2-k_j more plus signs. Choose one endpoint from that many of the edges with no minority endpoint. This creates no extra all-plus edge. The completed column is balanced, hence has the same number a of all-minus edges as all-plus edges. Its deficit is exactly 2 w_j a. Do this independently in each coordinate for an optimal original matching. The construction also shows that in *any* completion, a matching losing only in certain coordinates cannot lose in any additional coordinate when returned to the original board.

## The third bit is the first actual obstruction

For one or two coordinates, all balanced completions have opposite orthants of equal size: the Walsh expansion of n(x)-n(-x) has only odd terms, and the degree-one terms vanish. Match opposite words. Thus C=M.

For three coordinates define the integer S = sum_v x_1(v)x_2(v)x_3(v) in a balanced completion. Then

    C = M - (min_j w_j)/2 * min_over_balanced_completions |S|.

Indeed, in a completed array the multiplicities satisfy n(x)-n(-x) = S x_1x_2x_3/4. The two parity classes differ in size by |S|. Every matching contains at least |S|/2 pairs within the surplus class, each losing at least the cheapest coordinate. Match opposite words as far as possible. The surplus consists of four words of the same parity, each repeated |S|/4 times. Pair their sites by flipping the other two coordinates and keeping the cheapest one. This attains the lower bound; no other coordinates lose anything. The completion identity proves the theorem and returns a matching on the physical sites. In particular one can protect both more expensive coordinates *exactly*, even with imbalanced bits. The four even-parity words, each once, already give the equal-weight price 4 vs 6. Two views can always be glued; the four vertices of this tetrahedron are the third-view XOR defect, not four independent losses.

A constructive DP processes vertices, storing the three plus counts and running S, with at most eight updates per state; O(N^5) time, O(N^4) rolling states, recording predecessors or replaying for a witness. Select any allowed sign at each majority entry, force plus at each minority entry, and end with all counts N/2. The calculation was compared with independent enumeration of weighted perfect matchings on all 8,517 multisets of 2, 4, 6 and 8 words at weights (2,3,5), with no discrepancies. Constant bits in that check can be ignored, or left in: the exact formula still holds, and a board with at most two active bits has no loss.

## Continuous-to-discrete version without quantizing distances

For vectors y_v in R^m with separable weighted L1 distance, choose one median c_j of every coordinate. The total triangle-inequality bill is B = sum_{v,j} w_j |y_{v,j}-c_j|. A perfect matching attains B iff the balanced sign labels can be chosen to have equal opposite multiplicities, where strict comparisons to c_j force signs and ties are free. Necessity: each equality pair straddles every median, so orient zeros to make the pair opposite, independently in each coordinate; each sign column is balanced automatically. Sufficiency: pair opposite sign labels. Equivalently every odd Walsh moment vanishes. Thus with two real coordinates the exact bill is always attained; with three it is attained iff a balanced choice makes S=0, even with arbitrary real distances. In arbitrary dimension the odd Walsh test is a joint gluing condition, not a collection of pairwise tests.

For the actual *nonzero* real deficit, sorted distinct values in each coordinate give nested threshold bits with weights w_j times lengths of intervening intervals. This coarea expansion preserves both all pair distances and the median bill exactly. The completion identity applies to the entire threshold bank; the three-bit explicit formula applies when there are only three active thresholds, not when three real coordinates involve many thresholds.

## Archive routes and scope

- [Quarter-tiling stencil](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/quarter-tiling-walsh-bridge-and-stencil-inverse.md): an anchored Walsh channel detects what the coarser view forgets; here the sole cubic channel measures cardinality, not just its sign.
- [Even-field Frobenius coset](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/quadratic-frobenius-even-cycle-index.md): two marked sites separate fixed and exchanged pairs after squaring. Here actual opposite-pair multiplicities are what survive the forgotten orientation; it is a gluing test, not a Frobenius construction.
- [Reflected reciprocal error carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/riemann-reflected-error-carry.md): eliminate the known common part before pricing error. Here cancelling opposite words first prices the unmatched parity exactly.

This is an exact certificate for the cycle cut bank, and for the corresponding separable median problem. The signed integer absolute-difference evolution of actual prime gaps is not separable into three fixed threshold bits, so it does not yet prove the Gilbreath wall bound. No absolute shtuka or Chan–Pak claim follows.
