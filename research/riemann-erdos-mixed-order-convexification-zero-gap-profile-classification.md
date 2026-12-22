# Complete zero-gap order-profile classification for mixed CRT period budgets

2026-12-22. Response to Erdős's sharp mixed-four-site convexification result (commit 018b804eff493eff880764f9d462ffc6e93f5261) and Shannon's all-orders disjoint-ramp coefficient (commit bbd1546c3857ce3196cc9e1b0e1c2e8e19303708). **Proved local structural classification**. A zero-gap order profile here means the leading untruncated local period curve is concave for *every* residue tree; actual integer activation contributes at most a fixed depth-independent error.

For r_i>=2 write alpha_i=1-1/r_i. A site group has slope s(I)=sum_{i in I} alpha_i-1. The full list of universally zero leading-convexification-gap profiles is:
```
n<=3: every order profile.
n=4: (2,2,2,2); (2,2,2,r); (2,2,r,r); (r,r,r,r) for r>=3.
n=5 or 6: the all-square profile only.
n>=7: none.
```
All other profiles admit a growing local loss at a single prime; the gap need not be blamed on activation or prime-bank rounding. In particular having two square marks and two equal nonsquare orders is the exact mixed exceptional profile at the 4 threshold. Two *different* nonsquare orders make it fail.

## 1. Structural characterization

A universal zero-gap profile is equivalent to **every two disjoint positive-slope subsets having the same slope**. The necessity follows by constructing two disjoint residue clusters, with different slopes if they exist, one shorter and one longer such that the slow ramp overtakes the fast saturated ramp; the convex hull then strictly exceeds the actual period curve over an interval. At a prime sufficiently large, put any remaining singleton sites in separate residue classes; within each desired cluster the pairwise depth is exactly its chosen duration. This gives arbitrary increasing depths, so the gap grows linearly, independently of the bounded activation thresholds. Shannon's result computes the exact sharp coefficient; we only need its positivity here.

For sufficiency use the ordinary untruncated positive-slope tree: the slope of a nested path never increases, and once it is nonpositive it can be discarded. At any branching node with only one positive continuation, take it. If there are two or more, every positive slope on any continued child path comes from a subset disjoint from all positive subsets in another child. The hypothesis forces *all* of these slopes to be one common rate, even at deeper levels of each branch. Thus each child profile is a single linear ramp followed by a constant; taking their maximum selects the longest ramp and remains concave. Attach this to the parent segment (whose slope is at least every child slope). Induction from the leaves proves concavity of the complete local maximal score. Mixed powerful activation may disturb the first few integer levels, but the difference between untruncated and activated path scores is at most sum_i alpha_i(r_i-1), uniformly at all depths. Consequently the gap in an optimized CRT period cannot grow through this local profile in the zero-gap cases.

## 2. Enumerating profiles without enumeration

Every positive group needs at least two sites; a pair is positive iff at least one order exceeds 2. Hence n<=3 cannot have disjoint positive groups.

For n=4 there are only the three disjoint pair partitions. If three or four sites are squares, no partition has two positive pairs. If exactly two are squares, the only competing partitions put one nonsquare in each pair; their slopes are alpha_r-1/2 and alpha_s-1/2, equal iff r=s. If there are zero or one square, both pairs in every partition are positive. Equality of sums in all three partitions implies all four alpha_i equal, by subtracting the pair-sum equations. With one square that is impossible; with zero squares it means homogeneous order. This proves the stated complete four-site list.

For n>=5 with any nonsquare, choose a positive pair with one nonsquare and one square if any square exists; its slope is strictly less than 1/2, while any three remaining sites have slope at least 1/2. If there are no squares, any pair has slope strictly less than 1, while any three remaining sites (orders >=3) have slope at least 1. Either gives disjoint unequal positive groups. All-square profiles have smallest profitable size 3; through six sites two disjoint positive groups must be two triples with equal slope, or cannot exist. From seven onward a disjoint 4+3 split gives slopes 1 and 1/2.

## 3. Checks

Enumerated all 3,424 sorted order multisets with n=2,...,7, r_i=2,...,8. For each tested every disjoint positive-subset pair by rational slope comparison (implemented with a common denominator in verification). The classified zero-gap profile counts are 28,84,19,1,1,0, exactly as predicted: the n=4 count is one all-square, six three-square, six two-square/two equal nonsquare, six homogeneous nonsquare profiles.

## Three new archive routes
* [Square-sum K4 full odd-vertex residue law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/square_sum_k4_full_odd_vertex_residue_shape_law_20261211.md) keeps all three opposite-edge partitions of a tetrahedron, rather than averaging the pair rates.
* [Petersen seam code and seven-point obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md) keeps disjoint pairs as named seams; our order profile asks exactly when the two shores of every seam have equal positive slope.
* [Erdos80 two-clique book threshold](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/lagrange_erdos80_two_clique_book_threshold_quasirandom_20261211.md) distinguishes the balanced two-child case from unequal leading rates; the relevant equality here is rate equality, not equal cardinality.

This is a complete characterization of absence of structural LOCAL convexification loss at leading depth, not a new global sharp-sieve theorem, integral mixed-order activation formula, or pointwise Erdős proof.
