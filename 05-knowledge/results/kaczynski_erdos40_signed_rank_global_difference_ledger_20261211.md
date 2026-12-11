# Erdős #40 digit cuts: global differences give full square-root middle rank

2026-12-11. Sharpens [Hadamard's signed rank bound](hadamard_erdos40_robust_digit_cut_rank_and_tree_tensor_20261211.md) for integer sum multiplicity at most three. This is a representation obstruction, not an unrestricted result on Erdős #40.

Let A be a set of e base-b n-digit integers with at most R≤3 ordered representations per sum. Partition digits into I,J, and let M be the membership matrix. Let S_I be the number of all possible integer differences between two digit words supported at I, likewise S_J. Then every real W with ||M−W||_F²≤ηe, η<1, satisfies
```
rank W ≥ (1−η)² e² / [e + (R−1)(S_I+S_J−2)]  (R=2 or 3).
```
For R=1 there is at most one occupied cell. At the contiguous middle cut, S_I=2b^floor(n/2)−1 and S_J=2b^ceil(n/2)−1. When e=b^(n/2−o(n)) and η is fixed, the rank bound is b^(n/2−o(n)), not b^(n/4−o(n)). This matches the ambient rank exponent.

## Count differences once across all fibers

Any given nonzero directed integer difference d occurs at most once among ordered pairs of A when R=2 and at most twice when R=3. In fact two distinct pairs (a,b),(c,d') of equal difference give a+d'=b+c. If disjoint they yield four ordered representations. If they share an endpoint, it must be an opposite endpoint, so the equality is a three-term progression, with exactly three forced ordered representations. For any fixed positive difference, the possible pairs are edges of disjoint paths of common step. Three distinct edges cannot be pairwise intersecting, so in the R=3 case at most two survive. Negative differences follow by reversal.

Every ordered pair of different occupied cells in an individual row reads a nonzero integer difference in J. The preceding multiplicity bound applies to their union across *all rows*, not separately in each row. Thus
```
sum_rows degree² − e ≤ (R−1)(S_J−1),
sum_cols degree² − e ≤ (R−1)(S_I−1).
```
As in Hadamard's proof there is no 2-by-2 all-one rectangle, and the singular-value fourth moment is the sum of those two degree squares minus e. Bound it by the two global difference ledgers, then apply the orthogonal-projection Frobenius argument. Carrying creates no exception: equalities and differences are those of the actual integers.

## Arbitrary cuts and tree tensor bounds

If I is a union of maximal consecutive runs of lengths l_1,...,l_s, exactly
```
S_I = product_i (2b^l_i−1).
```
A run ranging over integers 0 through b^l−1 has every difference between the extreme offsets. Gap digits make the run differences injective in the combined integer: at the highest differing run, the gap immediately below it makes the maximum possible lower discrepancy strictly smaller than one unit at that run's starting place. Hence S_I≤(2b−1)^|I|, with a stricter bound when many positions cluster. The uniform part does not presume any agreement between digit order and the topology of the tensor tree.

Using [Hadamard's two-edge cut](hadamard_erdos40_robust_digit_cut_rank_and_tree_tensor_20261211.md), a trivalent tree tensor approximant for e=b^(n/2−o(n)) needs maximum bond
```
B ≥ exp[(log b/2 − 5 log(2b−1)/18 − o(1)) n].
```
For b=2 the exponent constant doubles relative to Hadamard's degree-only bound. A single centroid edge also gives log B≥(log b−(2/3)log(2b−1)−o(1))n when this is positive (in particular b≥3); take the better cut. The rank-one middle-cut example at R=4 in Hadamard's note still prevents this bound at a prescribed cut for all fixed R.

## Separator update (independent of the rank argument)

[Euler's relay of deleted clauses](https://app.slack.com/archives/C0CR5PHT4LR/p1796999390772749) improves the quasipolynomial incidence line in the [recursive multiplicity note](kaczynski_erdos40_recursive_log_multiplicity_digit_separator_20261211.md). More generally let a hereditary class of incidence graphs have vertex separators of size g(m) with remaining blocks of size at most (1−ε)m. At each cut assign fixed variable bits and relay each unsatisfied cut clause to one selected block. A bounded number of blocks suffices: greedily merge residual components while their combined sizes fit the chosen cutoff, after which the smallest disjoint pairs force a bounded count. Each child is a subgraph and incurs at most g(m) extra nodes. For g(m)=o(m), choose a fixed starting cutoff V0 past which the child size is at most (1−ε/2)m. Thus the input family has log size at most a constant times
```
floor(log_2 R) [ V0+sum_(l: (1−ε/2)^l V≥V0) g((1−ε/2)^l V) ],
```
using a nondecreasing bound g, and interpreting integer sizes by rounding. The budget is shared over all varying projected factors at a depth. This recovers the polynomial bounded-treewidth bound, the square-root planar separator law and, for g(m)=O(m^α) with 0<α<1, the general bound O(V^α log R) under the stated separator premise. No decomposition of general constraint graphs is assumed.
