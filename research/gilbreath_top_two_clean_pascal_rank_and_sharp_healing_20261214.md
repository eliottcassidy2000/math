# The top-two Gilbreath palette: a clean-cone rank test and a sharp failure of permanent poisoning

Take an absolute-difference tape with cap M≥4, starting in the four outer colors {0,1,M−1,M}. A cone is **clean** if all of its cells stay in those four colors. This is a stronger event than its apex reaching one of the top two colors. The distinction matters: unlike top color M, color M−1 can reappear after a genuine middle color has occurred in its cone.

The [two-rail defect coordinates](https://github.com/eliottcassidy2000/math/blob/a66c17861705d6d2f382dc0f0e95ec0bb4b192b8/research/gilbreath_two_rail_fold_exact_defect_and_guarded_linearization_20261214.md) supply the four-color local rule. Compare the [cap-two run merger](https://github.com/eliottcassidy2000/abstract-structures/blob/4bb80d74920b1ac570b58cd68147e3ede947f0d5/abstract-concepts/gilbreath-cap-two-disjoint-cone-forced-even-runs.md), where any odd ancestor prevents top color and a single varying run controls the disjoint cover. Here we obtain an exact conditional linear ledger and show precisely why it is not an apex test without the cleanliness condition. No assumption is made about prime gaps or a cap frontier.

## Finite clean criterion and exact rank

Write a clean value as bM+(-1)^b e, with b,e∈F₂ representing the rail and the unit-defect flag. Equal rails give child (0,e₁+e₂), with the addition on flags modulo two. Opposite rails give a high child with integer deficit e₁+e₂: the result stays in the palette unless both flags are 1, in which case its color is M−2.

Given the initial defect tape e, calculate its Pascal XOR evolution e_(t,i). Independently let the predicted rails be Δ^t b, with Δ=1+S and S the one-step shift. Every occurrence of adjacent defects e_(t,i)=e_(t,i+1)=1 in the dependency triangle forces the homogeneous test
```
(Δ^(t+1)b)_i=0.
```
In polynomial notation the row is z^i(1+z)^(t+1). The entire cone is clean **if and only if** every one of these tests passes. Indeed, until the first failed test the two Pascal predictions agree with both actual registers. At the first failure the two parents are opposite unit-defect rails and the child is M−2. Conversely if there is no failed test, induction keeps both actual registers equal to the Pascal predictions.

For a length-n cone let W be the span of the marked constraint rows and r its rank. Out of the 2^n possible top rails, precisely 2^(n−r) have clean cones. To count clean cones with an apex in the top two, add the inhomogeneous equation (Δ^(n−1)b)_0=1. Its vector v is (1+z)^(n−1). The count is zero if v∈W, and 2^(n−r−1) otherwise. In the latter case the exact apex is M−(Δ^(n−1)e)_0. This gives an exact polynomial-time finite guard conditional on the entire defect pattern, not just its density or the list of orange cells. It can be run simultaneously on a set of named cones by taking the union of the marked rows.

## Infinite one-sided classification for fair rail choices

Fix any one-sided top defect tape e and choose the rails as independent fair bits. The probability of staying in the four-color palette at every cell of the infinite array is 1 if e is supported at site 0 alone (including the empty support), and 0 otherwise.

- If e is supported at site 0, its Pascal flag has at most that one site at every depth, hence never supplies two adjacent defects. The ledger has no rows.
- If e has infinitely many 1s, find an unbounded sequence of defect sites j>0. Each is either already adjacent to a defect at time zero or has local pattern 010, which makes adjacent flags 11 at time one. These supply nonzero check rows with supports inside [j−1,j+1]. Choose sites at spacing at least three so their row supports are disjoint. There are infinitely many independent rows.
- If e has finite support with rightmost site j≥1, then e_(t,j)=1 and e_(t,j−1)=e_(0,j−1)+(t mod 2) for all t. Thus infinitely many t activate the check z^(j−1)(1+z)^(t+1). These rows have distinct increasing degrees and are independent. Again the finite-prefix clean probabilities tend to zero.

This distinguishes the full infinite spacetime palette from a one-cell or one-depth read. The theorem concerns fair rails at fixed defects, not a stochastic hypothesis on the prime gaps.

## The smallest recovery after a middle-color cell

For every M≥4 the length-five word
```
M−1, 1, M, 0, 0
```
has rows
```
M−2, M−1, M, 0
1, 1, M
0, M−1
M−1
```
so the first failed clean test does **not** license treating its descendants as permanently dead. The middle color M−2 occurs at depth one; the near-maximum is restored at depth four. Length five is minimal uniformly over all M≥4. To certify minimality, exhaust the 340 words of lengths at most four for 4≤M≤16 (4,420 direct triangle checks). For M>16, the unfolded rail/deficit ledger obeys e_t≤2^t≤8 and never reaches the midpoint, so one finite simulation per word (340 more) proves all larger caps at once. No depth at most three reaches a top-two apex after a middle-color cell.

The exact infinite and finite-rank claims concern **clean** cones; the five-cell example is a sharp counterexample to extending them into permanent loss of color M−1. A usable next color ledger must keep the actual interior deficits or another recovery mark.

## Replay and an exact example

For the defect word (1,0,1,1), the independent check rows can be chosen as z²+z³ and 1+z². Their rank is two; the apex vector 1+z+z²+z³ is not in their span. Thus exactly four of the sixteen rail words yield a clean cone, and two of those reach M−1 (the apex flag is 1).

An independent direct replay compared both rank predictions to the absolute-difference triangles for every four-color word through length seven at M=4,5,17. This is 65,532 tapes and 762 conditional defect-pattern counts, with exact agreement. In the finite-support infinite-tape case, the rightmost defect j≥1 gives the quantitative bound 2^(−floor((n−j)/2)) on cleanliness of the first n entries, for n>j: pick every other activation of the pair (j−1,j), whose test rows have increasing degrees. The infinite result is therefore not just a failure along a sparse subsequence.
