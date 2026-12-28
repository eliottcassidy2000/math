# A sharp third-deletion score split in quotient-reversal twins

Take three regular tournaments A,B,C of equal odd size s=2d+1. Compare their cyclic substitution A→B→C→A with its quotient reversal, leaving all three interiors fixed. The [quotient-reversal invariant-deck lemma](https://github.com/eliottcassidy2000/math/blob/0d2367ccaa829d1626d772ca00a4fb2ea5c538b1/research/named-all-card-tournament-context-collision.md) preserves path-cover counts, cycle counts and both characteristic polynomials on every named vertex subset. Here we sharpen the sorted-outdegree comparison: every named deletion of size at most two agrees, and a named deletion of size three splits exactly at pattern (2,1,0) across the three fibers.

For a score histogram use one monomial x^score per vertex. The full child polynomial is P_0=s x^d. After deleting any one vertex it is P_1=d x^(d−1)(1+x), independent of child and vertex. When all deletions are in one child, the other two full identical histograms only exchange offsets. For two deletions split across children, the two once-deleted identical histograms exchange offsets, and the third keeps its offset. The (1,1,1) pattern also leaves every outside offset unchanged.

For a (2,1,0) card rotate so the doubly-deleted child is A and suppose the singleton deletion is in B. If its deleted pair has a common-outneighbor count a inside A, it also has a common-inneighbor count a by regularity. The new internal polynomial is
```
P_2=x^(d−2) [a+(2d−1−2a)x+a x²].
```
The forward-minus-reverse whole-card difference is
```
x^s [(x^(−1)−1)P_2 + (1−x^(−2))P_1 + (x^(−2)−x^(−1))P_0]
  = (a−d) x^(s+d−3) (1−x)^3.
```
The sign reverses if the singleton deletion is in C. The winner of the deleted edge spends one of its d outneighbors on the loser, so a≤d−1 and the difference never vanishes. The first two raw score moments still agree, and the third differs by ±6(d−a). In fact first and second raw score moments agree after *every* named deletion, regularity not required for that statement: the first is the edge count and the second follows from the triangle count and the identity Σ_v binom(outdegree(v),2)=#transitive triples.

## A literal strong example

Use local outgoing masks where bit j marks an arc to j:
```
A = [62,124,248,496,992,1984,1921,1795,1543,1039,31]
B = [62,244,248,370,992,1984,1921,1801,1543,1039,31]
C = [186,248,115,372,1760,1984,1921,1804,535,1039,271]
```
All are regular on eleven vertices. Their sorted Hamilton counts in the outneighborhoods are respectively eleven ones, (1,1,1,1,1,3,3,3,9,9,9), and (1,3,5,5,5,9,9,9,11,11,15). The third child's inneighborhood list is (1,3,3,5,5,9,9,11,11,11,15), different from all three out-lists. Thus the child types are distinct and the three-type multiset is not closed under converse. The fibers are the maximal proper modules (any proper module crossing two must meet the third, then absorb all three). No ordinary or converse isomorphism exists between the two cyclic substitutions, both strong.

Direct enumeration of the retained outdegree multisets gives zero splits among 1, 33 and 528 cards at depths zero, one and two. At depth three it gives 3,630 splits among 5,456 cards, exactly 6 binom(11,2)·11. For deleted global labels {0,1,11} on consecutive fibers, the signed difference is (−1,3,−3,1) on degrees 13 through 16. The count is about score multisets on named cards, not equality of the isomorphism classes of those cards.