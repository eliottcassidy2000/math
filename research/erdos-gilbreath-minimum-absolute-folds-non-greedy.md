# Minimum genuine creases for a Gilbreath fold response

The [first-crease characterization](https://github.com/eliottcassidy2000/math/blob/3aef9c3b318fdba1e49313cedec4864022355533/research/gilbreath-absolute-fold-walks-exact-first-crease-test.md) identifies which proposed nearest-neighbor walks come from integer absolute folds. The [two-height extension theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/59517a96f2b489687e004b198f29e2a20bd9ad97/research/shannon-gilbreath-two-height-fold-extension.md) asks only for existence when the creases are free. Here we retain the depth budget: the minimum number of genuine folds is computable in O(n² log n), and greedily using a crease with the largest overlap can require strictly more folds.

A genuine fold of the current image interval [u,v] has center strictly between u and v and shrinks its integer width. At all times the image of a consecutive interval of integers is a consecutive interval. A crease outside or on its boundary acts as an isometry; these actions merely exchange the two choices of orientation, translate the interval, and do not change the number of genuine folds required. On the normalized domain [0,L] a terminal monotone response of slope −1 is one boundary/exterior fold, and a monotone increasing translated response uses at most two: for m≥L, composing |x−m| then |x−(m+a)| gives x+a for a≥0. Thus the minimum genuine depth is a necessary lower bound for any actual depth budget, and one can realize the response with at most two extra folds.

## Interval recurrence

Let y_i be the desired nonnegative output on the consecutive inputs. Reject immediately unless adjacent output differences are ±1. Let P[c] be the largest radius on which y_(c−j)=y_(c+j) for all j up to that radius. For an interval [l,r], a candidate center c is allowed exactly when
```
l<c<r     and     P[c] ≥ min(c−l,r−c).
```
This is the irreversible coincidence test for the first genuine fold. The inherited response is the longer side, with either position order allowed. If both sides have equal length and the test holds, their responses are reversals and need the same genuine count. Therefore if F(l,r) is the minimum genuine depth (∞ if impossible), it is 0 on monotone intervals. Else it is one plus the minimum of:
```
F(c,r) when l<c≤floor((l+r)/2) and c−P[c]≤l;
F(l,c) when ceil((l+r)/2)≤c<r and c+P[c]≥r.
```
After testing, folding at c and keeping the longer side proves sufficiency. Necessity is the first-crease characterization. Each child is a contiguous interval; no state representing an arbitrary set of preimages is needed.

For O(n² log n) time, scan right endpoints r increasing, and at fixed r scan l decreasing. Maintain a fresh heap for the first line (insert c=l+1 with score F(c,r)), and one persistent heap for each l for the second line (insert c=r−1 with score F(l,c)). For the fresh heap, a previously inserted center permanently expires when it is too far right of the moving midpoint or when l<c−P[c]. For the persistent heap the mirror expirations are c<ceil((l+r)/2) or r>c+P[c]. All eligibility tests are monotone in their respective scans, so prune invalid tops lazily; each insertion is removed at most once. The dependencies have been computed before insertion. Precomputing every P by direct expansion fits the O(n²) space and time allowance of this step. A heap choice can store a predecessor for exact fold replay.

## Greedy fails already on nine sites

For y=(2,1,2,1,0,1,2,1,0), the only possible first genuine centers are 1 and 6, indexed from zero. Center 6 identifies two mirrored pairs while center 1 identifies only one. Yet starting at 6 needs **four** genuine folds in total, while starting at 1 needs **three**. In consecutively normalized coordinates one optimum uses centers (1,3,2) and leaves a terminal response (2,1,0). Thus the locally larger collision does not give the smaller depth. Exhaustive exact recurrence over the binary-increment walks through width nine verifies this is the shortest width with a failure of the strategy that picks a largest-overlap crease (even with optimal tie breaking).

The calculation gives a stricter finite-history constraint when the tested response must fit a prescribed number of actual folds. It does not impose the creases supplied by an actual prime past, nor prove that any forbidden response occurs at the Gilbreath wall.
