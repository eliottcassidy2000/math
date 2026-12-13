# Pairwise cooling does not give one common order, even with no swap budget

[Euclid's common-order example](https://github.com/eliottcassidy2000/abstract-structures/blob/4a2f6f802bbb07dcf32e5a72b21e7d253bfc3424/abstract-concepts/gilbreath-uniform-shelf-chronology-versus-pointwise.md) separates individual and simultaneous repair at a fixed swap budget. The gap persists after deleting the budget and **even when every pair of entrances has a common successful order**.

The entrance shelf is {1,3,5}. Use one copy of each driver 2,3,4. Here is the complete table under arbitrary permutation:
```
driver order     from 1   from 3   from 5
2,3,4              2        2        4
2,4,3              0        0        2
3,2,4              4        2        4
3,4,2              0        2        0
4,2,3              2        2        2
4,3,2              2        0        0
```
All final values have the same even parity, so binary success is exactly zero. The successful order sets for the three entrances have all pairwise intersections nonempty, but empty triple intersection. In particular, the order cooling the two endpoints 1 and 5 leaves the marked middle entrance 3 at height 2, and no other order resolves all three. This is a failure of the pairwise intersection criterion (Helly number at least three for common cooling), not of the [signed-partition criterion for one entrance](https://github.com/eliottcassidy2000/abstract-structures/commit/c6210e646aba2e72982a585c38b1ba7bca20f637).

Three driver events are necessary for this *pairwise but not common* phenomenon, regardless of cap: with at most two driver events there are at most two orders; pairwise intersecting sets of feasible orders on a two-element universe always intersect globally. Multiplying everything by a positive integer g gives the same obstruction on the normalized three-height shelf when the target is [0,g]. The unscaled case is a full integer parity shelf, without any suppressed interior even-step entrances. These are abstract ordered folds, not a prime cone.
