# Outside-point parity survives integral meeting partitions

The [52-mover marked block hole](https://github.com/eliottcassidy2000/math/blob/44546234eaa0f5f29dd5f9d121a61738540f7499/research/weil-moore-marked-block-parity-hole-in-first-pin-budget.md) blocks parity at a marked mover. Here every marked mover's partition can be fixed **integrally and without collisions**. The remaining fully named fractional pair equations still have a solution, but outside-point parity rules out every integral design with the same profile. This tests the overlap-design relaxation only, not any stronger degree-57 constraints or the graph's existence.

## The outside-point parity law

Fix a marked block L of size t among n movers and put s=n−t. Any other block meets L at most once. An outside point x must lie in one meeting block for each marked mover. A meeting block of size k through x spends k−2 of x's outside pairs; a disjoint block of size k through x spends k−1. If s is odd, the total s−1 is even. Therefore the XOR of the outside supports of the odd-sized meeting blocks and the even-sized disjoint blocks is zero, with one bit per outside label.

In particular, if all meeting blocks are even-sized and exactly one kind of even disjoint block is allowed, of size e, then either no such block appears or at least e+1 appear. Each point on one such block needs another even block through it; another block can cover at most one of these points by pair uniqueness. At the minimum e+1, every two even blocks meet once, with the e intersections in each block all distinct. Hence the even subdesign is canonically the stars of edges on K_(e+1), with one point per edge. At e=4 the first allowed even subdesign is five four-point blocks on ten pair addresses. This is the same type of named-capacity check as the [positive self-node Ferrers packing test](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/research/determinant-cover-positive-packing-with-self-node-visits.md), not an identification of the two carriers.

## An explicit 52-mover separation

Mark a seven-point block L. Use 63 meeting blocks of size 6, and disjoint blocks consisting of one size 4, six size 7 and 76 size 3. The cross pairs number 63·5=315=7·45. The outside pairs number
```
63·10 + 6 + 6·21 + 76·3 = 990 = binom(45,2).
```
All other block sizes are at most seven.

Construct the integral meeting partitions on the 45 outside labels (x,y)∈D×F₉ with D any five distinct field elements. Assign the seven marked movers distinct slopes a in F₉. Through each such marked mover take the nine graphs y=ax+b for b∈F₉ and append the mover. These graphs partition the outside labels for that mover. Different slopes have at most one common point; all 315 cross pairs and 630 distinct outside pairs are thus covered, using honest integral blocks.

The uncovered outside pair graph decomposes into five K₉s (the fibers x=constant) and eighteen K₅s (the nine graphs at each of the two unused slopes). Indeed pairs with equal x lie in a fiber; any pair with distinct x has one slope. Now distribute total weight six uniformly over the size-7 subsets in the five K₉s, covering each of their edges to weight 126/180=7/10. Complete those edges by uniform triangle weights of total 18. Distribute weight one uniformly over the size-4 subsets of the eighteen K₅s, covering each of their edges to weight 6/180=1/30. Complete those edges by uniform triangle weights of total 58. This is a labeled fractional completion with exactly the required block totals, no fractional choices in the marked partitions.

No integral completion is possible, for **any** meeting realization of this profile: the meeting blocks are all even, the outside ground set has odd cardinality, and the only even disjoint block is the single size-4 block. Each of its four points sees an odd outside-degree contribution. The fractional assignment averages the violation away over its candidate supports. No assertion is made that this profile survives the host graph's spectral or endpoint tests.
