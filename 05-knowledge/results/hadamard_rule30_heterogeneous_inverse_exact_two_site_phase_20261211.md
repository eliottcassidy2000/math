# Two-site inverse phase diagram and an all-width parity counterexample

The [constant upward-bias result](https://github.com/eliottcassidy2000/math/commit/a28727d88522ae06c7ed1919ea925ce470df49ba) found that inverse rows of opposite parity attain the exact zero-total-mass norm. This is not true for heterogeneous bias, even when both site biases point upward. Here is the exact two-site boundary and a family exhibiting a strict failure at every width.

Write x for the free zero probability at the left site and r for the probability of the terminal bit a in the rightmost free emission. Put X=1/(xr), Y=1/(1−x), Z=(1−r)/((1−x)r), G=(1−r)/r. In lexicographic right-column order, the four inverse rows indexed by left words (0,a), (0,1−a), (1,a), (1,1−a) are
```
A = (X, 0, 1/r−X, −G)
B = (0, 0, 0, 1)
C = (0, −Z, 1/r, xZ)
D = (0, Y, 0, 1−Y).
```
The zero-mass norm is half the row diameter:
```
max( max(X,Y)+Z, X+Y−1−min(G,Y−1) ).
```
Opposite parity gives the first branch by the telescoping sign rule. The same-parity B,C pair gives 1+Z−min(1,xZ), never greater than the first branch. The pair A,D gives the second branch: their shared negative entry alone cancels. When r≤1−x the second branch is X and loses. When r>1−x, its strict victory is equivalent to min(X,Y)>1/r+Z, equivalently
```
r > max(1−x/2, 3−x−1/x).
```
This condition already implies r>1−x. The boundary has its kink at x=2−sqrt(2). For example x=1/5,r=19/20 gives strict same-parity victory even though both free-zero probabilities are ≤1/2 if a=1.

## The effect survives at every width, exactly

Fix a=0, x=4/7 and r=3/4 as the two rightmost site settings, then prepend k fair sites. Put W=2^k·7/3. The exact zero-mass norm is 2W−4/3 for every k≥0. The best opposite-parity pair gives 28/9 at k=0 and 2W−2 at k≥1. Thus after any positive number of common fair sites the loss from insisting on the opposite-parity certificate is exactly 2/3 in the amplification factor.

Proof: X=Y=7/3, Z=7/9, G=1/3. The two positive-δ rows A,D start with unsigned zero-side mass X each and total unsigned mass 2X−1. Their difference starts with zero-side mass 2X (their zero-side supports are disjoint) and imbalance δ=2+2G=8/3. Prepending a common left 0 at a fair site doubles the unsigned zero-side mass and preserves the imbalance, also for a row difference: the same local multiplier is applied to both rows at each suffix. Thus their difference reaches half-norm 2W−4/3. They remain the largest rows individually. At k=1, every other positive-δ row has zero-side mass at most 2(Z+1), at least 10/9 below W. At k≥2 a positive-δ competitor either doubles a previous positive-δ competitor or comes from a negative-δ row by the update x→2(x+1). The best negative-δ row has x=W−2 at all k≥1: the update takes max(2x_−,2(x_+−1)), starting from x_−=Z,x_+=X. Hence every non-designated positive-δ row remains at least 10/9 below W; every negative-δ row has row norm at least 2 below the maximum 2W−1. Any pair not formed by the two designated rows has half-distance at most 2W−2, so the exhibited same-parity pair is optimal. For k=0 use the two-site formula. No optimal-distribution or capacity assumption enters.
