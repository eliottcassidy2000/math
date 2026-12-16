# A fixed seven-report Sudoku bank cannot repeat three pools

The [five-report theorem](https://github.com/eliottcassidy2000/math/blob/20de8307debe7d3a39806905380d627ce820fb59/research/sudoku-mod27-five-additive-trits.md) gives nine independent binary defects, each made by physical legal row-and-box edits. [Euler finds seven adaptive reports with one false reply](https://github.com/eliottcassidy2000/math/blob/e2f71b00946692d1348ca11e75fe6a32c85bbc7f/research/sudoku-mod27-seven-adaptive-reports-one-lie.md). Seven fixed reports would need a bank of nine columns in F_3^7 in which **every nonempty column subset has a sum of Hamming weight at least three**. This is also sufficient: any column specification is realized with linear combinations of the nine targeted mod-27 probes. A changed whole mod-27 answer is at least as general as a changed normalized ternary answer on the canonical family, so the necessity already holds for arbitrary additive polynomial queries. The Hamming distance concerns the clean transcript versus any defective one, not distance between defective transcripts.

**Restriction.** No such seven-report bank can contain three disjoint pairs of proportional columns. Thus the naive tactic of combining most bits in pairs, as in the noiseless optimum, cannot attain the seven-report lower bound. The unrestricted seven-versus-eight question is not settled here.

## A rank screen for any seven-report bank

Its column rank is at least six. In rank below five the zero-sum bound already rejects nine columns. In rank five let S be the set of all subset sums. Then S union (−S) is the entire five-dimensional column span. Indeed, if both u and −u were missing, adjoining −u would give a zero-sum-free sequence of length ten. Such a length-ten sequence has every possible subset sum: a missing v would permit adjoining −v, contrary to the sharp length-ten bound. But the new subset sums are S union (S−u), and still miss u, a contradiction. Thus every nonzero vector of the rank-five span or its negative is an original nonempty subset sum. The whole span would be a ternary [7,5] code of minimum weight at least three. Its 243 radius-one balls, each of size 15, would be disjoint in the space of size 2187, which is impossible.

## Quotient by three repeated pairs

A zero column or a pair of opposite columns is instantly forbidden. Proportional pairs must therefore be repeated columns. Their three representatives are independent: a nonzero relation over F_3 is realizable by taking zero, one, or both physical copies of each. Their span C is a linear [7,3] code of minimum weight at least three by the same reasoning. Take the quotient by C, a four-dimensional space. The quotient images h_1,...,h_7 of the seven physical coordinate directions are nonzero and pairwise nonproportional, by the minimum weight of C.

Call a projective point in this quotient *good* if it is not among the h_i or on a line between two of them. Equivalently its coset can contain no vector of Hamming weight at most two. Let x,y,z be the quotients of the three remaining columns. Every nonempty subsum of x,y,z must be nonzero and projectively good, because all codewords of C are supplied by the repeated pairs.

If x,y,z span dimension one, one of the subsums is zero. In dimension two choose x,y to be the standard basis and write z=(a,b). The candidates for (a,b) for which no sum vanishes are

    (1,0), (0,1), (1,1), (2,1), (1,2).

In every case all four points on their projective line are good. No h_i lies on that line. Furthermore no two h_i project to proportional points modulo its two-dimensional vector span: that would put a secant on a good point. But the remaining projection is to a projective line with only four points, fewer than seven.

It remains to consider independent x,y,z. They span a projective plane W with the seven good points of the positive Boolean cube (remove zero, then projectivize). Use base-3 integer addresses a+3b+9c in W, taking the smaller of n and the address of its negative as the projective label. The good points are

    1,3,4,9,10,12,13.

The six other points are 5,11,14,15,16,17. Any two of these other points have one of their two projective sum/difference directions in the good set (15 pair checks). Thus at most one h_i can lie in W. The remaining h_i normalize uniquely to affine points (u,1) outside W and their pairwise affine differences must lie in the six forbidden-to-use-as-good directions above. Subtract one of the affine points from all the rest. The other difference vectors now lie among the twelve signed representatives, partitioned as follows:

    {5,14,15,17}, {7,11,16}, {19,22,23}, {21,25}.

Inside every displayed part the difference of two vectors has a good projective direction. Each part can consequently hold at most one of the selected differences. This gives at most five h_i outside W and at most one inside W, contradicting seven.

Verification of the two small tables, using componentwise ternary addition:

```python
from itertools import combinations
def add(x,y):
    return sum(((x//p+y//p)%3)*p for p in (1,3,9))
def neg(x):
    return add(x,x)
def project(x):
    return min(x,neg(x))
good={1,3,4,9,10,12,13}
bad={5,11,14,15,16,17}
parts=[{5,14,15,17},{7,11,16},{19,22,23},{21,25}]
assert all({project(add(x,y)),project(add(x,neg(y)))} & good
           for x,y in combinations(bad,2))
assert set.union(*parts)==bad|{neg(x) for x in bad}
assert all(project(add(x,neg(y))) in good
           for part in parts for x,y in combinations(part,2))
```

This is a fixed-bank obstruction, not an adaptive one. It singles out precisely the transition from counting independent ternary pool capacities to enforcing the geometry of their physical reading coordinates.
