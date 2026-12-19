# When a finite absolute-fold schedule reaches full capacity

Extends the [single-target fold budget](gilbreath-fold-budget-and-multilevel-boundary-obstruction.md) and [two-height sharp width](https://github.com/eliottcassidy2000/abstract-structures/blob/e090cef7ed511ca2d2862330fd12ce1e16fdfa00/abstract-concepts/gilbreath-fold-depth-two-height-preimage-sharp-width.md). Unlike normalizing away rigid moves, a fold here always counts as one literal row.

Let S be a nonempty finite set of nonnegative integer target heights, W=max S, and use k≥1 folds x→|x−c_i| at nonnegative integral creases, in order c_1,...,c_k. Put s±={±s:s∈S}. The maximum number of nonnegative integer inputs hitting S is 2^(k−1)|s±|. Full capacity holds if and only if

```
c_1 ≥ W + c_2 + ... + c_k,
c_i > W + c_(i+1) + ... + c_k   (2≤i≤k).
```

For k=1 use only the first condition. In the full case the actual input set, with named labels, is the signed exponent box

```
c_1 + {±c_2} + ... + {±c_k} + s± .
```

All sign addresses in this display are distinct (zero in s± is one address, not two). The target label of a point is the magnitude of its s± address.

Proof: pull S back from the last fold. That inverse has at most two preimages per positive target and one for zero. To obtain every branch it must be wide enough that c_k≥W. At each earlier inverse every target value y must be strictly positive and at most the crease, or its inverse fails to double. Thus all stages after the first must have strictly positive inverse minima; this strengthens c_k≥W to c_k>W unless k=1, and gives the corresponding strict conditions upstream. The two reflected copies are disjoint, their maximum increases by the crease, and their minimum is the crease minus the old maximum. This proves the test and the signed-address representation. It also proves necessity even if some very large centers are allowed: a lost branch can never be restored by a later inverse.

The sharp input span is 2^k(W+1)−2. In a minimum-span packet each proper suffix crease c_i with i≥2 is exactly 2^(k−i)(W+1), and the entrance c_1 is at least 2^(k−1)(W+1)−1. Consequently a fixed first gap g in a physical triangle cannot furnish full capacity unless g≥2^(k−1)(W+1)−1. This test uses one actual gap, not just a list of relative target distances.

There is a unique schedule for a given full-size input set known to saturate. The first center is the mean of its extrema; reflect and identify paired points, then repeat. At the last fold the center is again the mean of the extrema unless W=0, in which case it is the sole remaining point. Thus one exterior symmetry never certifies all rows. For example the eight even inputs (0,2,4,10,14,20,22,24) are reflection-symmetric. But the first crease would have to be 12, leaving (2,8,10,12), which is not centrally symmetric. Four folds cannot send all eight to zero despite the cardinality bound being eight.

When S={0,d}, the s± factor is the true three-point block {−d,0,d}; each older row doubles it. This is a literal Ferrers product of one ternary and several binary axes. It neither shifts the physical prime wall nor proves that the required crease schedule can occur on consecutive primes.
