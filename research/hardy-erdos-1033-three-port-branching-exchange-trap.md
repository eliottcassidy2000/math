# A three-port obstruction to balancing with the groups frozen

The [covered two-port exchange proof](https://github.com/eliottcassidy2000/math/blob/f0a9554165baa1077259a79767f67c6d49b86913/research/hardy-erdos600-1033-two-port-joint-optimum.md)
uses alternating color paths. Three ports already break the frozen-group
version of that argument.

Take B={x_i,y_i,z_i : i=1,2,3}, C={red,blue}, and eight A-rows taking
three neighbors in B and one in C. Complete B×C. The B-neighborhood groups
with their numbers of A-rows are
```
{x1,x2,x3}: 1
{xi,yi,zi}: 1 for each i
{y1,y2,y3}: 2
{z1,z2,z3}: 2.
```
Require the last two groups to contribute one of each color, i.e. fix
their remainder to zero.

The BC edges at x_i are covered iff leaf i and the central row use
opposite colors. Thus the four nonzero remainders form a conflict
claw, with only the two possible color placements; swapping its whole
alternating component merely flips the imbalance. B-degrees are
already balanced (three of degree two, six of degree three into A),
and coverage holds with optimal book cap 3 (AC edges have three pages,
and the BC entries are at most two). But C-degrees into A are 3 and 5.
Because of coverage, the largest triangle degree sum of this fill is
23, versus the smallest theoretically possible value 22.

This is not an obstruction in the full shared-class host. Even with the
B groups unchanged, allowing a baseline group to use the central row's
color twice gives C-degrees (4,4), covers every edge and keeps cap 3.
There is also a repair that preserves local cyclic balance: regroup B
into three disjoint triples with group sizes 3,3,2. Give the triple
groups red/blue counts (2,1), (1,2), (1,1). This achieves the same book
cap and balanced degrees (4,4) on C, hence triangle degree sum 22.
So a three-port proof cannot keep both this grouping and the local floor/ceiling remainder rule; this does not refute simultaneous optimality.
