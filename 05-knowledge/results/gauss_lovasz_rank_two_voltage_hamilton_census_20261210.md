# Exact minimum-switch Hamilton cycle census on an affine voltage plane

In [the prime-order voltage join construction](https://github.com/eliottcassidy2000/math/commit/fe9e3ec3e0176e07c1aa73c348c55bc0a65aeb01), suppose the quotient of the deck by the base-return direction is G=F_p². Let w_d be the number of labeled switch orbits lying over **each** affine line in direction d∈P¹(F_p), with w_d=0 if that direction is unavailable. The number of forward Hamilton cycles using the least possible number p+1 of switched orbits is exactly
```
p Σ_d w_d^p Σ_(d'≠d) w_(d') + p² Π_d w_d.
```
The first term counts a full parallel class and one transverse line; the second counts all lines through a common point. The result applies whenever at least two directions are present. It is an exact count in this lift class, not the unrestricted Lovász problem.

For the standard lift, each marked band with a nonzero projected prime-order direction contributes one copy of |<c>| to w_d, where c is the base return: above each projected p-point line there are p|<c>| vertices, split into |<c>| orbits of size p. The lifting formula therefore keeps band labels and actual orbit multiplicities. Prime orders other than p project to zero in G and cannot occur in a minimum-switch cycle.

## Why there are exactly two geometric types

Each nonconstant projected switch orbit is a full affine line on p points and can reduce the number of return cycles by at most p−1. From p² base cycles to one requires at least p+1 switches. At equality all switches attain that maximum decrease, so the projected lines form a spanning incidence tree, and conversely such a tree supplies a minimum-switch cycle by the order-independent joining argument. Here the incidence graph has one node for each point and one for each chosen labeled line; lines with the same geometric support cannot both occur, as they make a four-cycle with two shared points.

Suppose two selected lines are parallel. If there were two more outside that direction and they too were parallel to each other, the four lines would form a cyclic rectangle in the incidence graph. If those two are not parallel, they meet at one point; at least one of the two original parallel lines misses that point. That line and the two meeting lines then form three lines with pairwise distinct intersections, giving a six-cycle in the incidence graph. Thus once a direction is repeated, all but one selected line must be in that direction. There are p+1 selected lines and p available parallels, so it is a full parallel class with one transversal. Conversely its incidence graph is a tree, since each parallel line meets the transversal at a distinct point and they cover every point.

If no direction repeats, all p+1 directions occur exactly once. Any three distinct nonconcurrent lines would again give a cycle. So every line passes through the first two lines' intersection: a full pencil, which covers the plane and is an incidence tree. These cases are disjoint and exhaustive, including p=2.

For weights depending on individual lines rather than only direction, the same proof gives
```
Σ_d (Π_(ℓ parallel to d) w_ℓ)(Σ_(ℓ not parallel to d) w_ℓ)
   + Σ_(v∈G) Π_(ℓ through v) w_ℓ .
```
Setting constant weights within classes yields the stated closed formula.

## Exact replay

```python
from itertools import combinations

def count(p, D):
    points=[(x,y) for x in range(p) for y in range(p)]
    lines=[{i for i,(x,y) in enumerate(points)
             if (x if a==p else y-a*x)%p==b}
           for a in D for b in range(p)]
    total=0
    for choices in combinations(lines,p+1):
        blocks=[{i} for i in range(p*p)]
        for line in choices:
            used=[B for B in blocks if B&line]
            if len(used)!=p: break
            blocks=[B for B in blocks if not B&line]+[set.union(*used)]
        else:
            if len(blocks)==1: total+=1
    return total

assert count(2,[0,1,2])==16
assert [count(3,D) for D in ([0,3],[0,1,3],[0,1,2,3])]==[6,18,45]
```
Thus with all directions and p=2 the answer is Cayley's 16 trees of K₄, now separated as 12 paths and 4 stars; at p=3 the corresponding two categories have sizes 36 and 9.
