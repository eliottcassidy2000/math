# The Euclidean matching gives the exact worst-case Sidon repair number

December 10, 2026. [Euler's Euclidean forest](moving_sidon_repair_and_euclidean_forest_bad_rectangles_20261210.md) gives the exact packing of separated compatible rectangles. [Gauss's gap example](https://app.slack.com/archives/C0CR5PHT4LR/p1796891546703599) correctly shows that *within one board* disjoint packing is not a min–max for its deletion number. Nevertheless the universal worst-case deletion number is exactly a matching number on the finite **type** forest. The missing link is a small Helly certificate: all actual rectangles incident to one triple type have a common point.

Use the forest with vertices (a,b), 1≤a≤b, a+b≤H; an unequal vertex has its subtractive parent, giving one edge per rectangle type. At every equal root (d,d), attach a private leaf by an edge for the three-term progression of step d. Call the resulting augmented forest T_H. For every positive integer H, the maximum, over infinite B₂[2] sets A, of the minimum number of points that must be deleted to make every length-H window Sidon is exactly ν(T_H), its matching number. Here length H means span at most H, so the interval convention is [a,a+H].

## A finite, exact Helly certificate at each type

For an unequal triple type (a,b), a<b, the possible incident rectangle shapes are
    P=(0,a,b,a+b), Q=(0,a,a+b,2a+b), R=(0,b,a+b,a+2b).
[Shannon's reflection lift](https://github.com/eliottcassidy2000/math/commit/d454bb70a9f5bd274ee95da3ed2ecbbfd2c7ea47) gives at most one occurrence of each rectangle shape. Two rectangles sharing a triple type cannot be disjoint, since the reflected common triple would give three cross representations. Thus the only possible failure of a common point is a triple of pairwise intersecting translated copies P,Q,R with empty total intersection.

Translate P to zero. The shifts q,r of Q,R now lie in P−Q and P−R, respectively. Every coordinate of these shifted copies has each linear coefficient of a,b between −2 and 3. Every equality of coordinates or pair sums is therefore controlled by a linear relation ua+vb=0 with |u|,|v|≤10. For 0<a<b, either (a,b) is proportional to some integer pair 1≤a'<b'≤10, or all these equalities are the identical ones (the generic pair (1,11) realizes that equality pattern). Thus the following small exact certificate covers all arithmetic possibilities, including coinciding points and diagonals. It checks 222 configurations.
```python
from collections import Counter
def box(a,b):
    return (0,a,b,a+b)
cases=[(1,11)]+[(a,b) for a in range(1,11) for b in range(a+1,11)]
tested=0
for a,b in cases:
    P=set(box(a,b))
    Q=set(box(a,a+b))
    R=set(box(b,a+b))
    for q in {x-y for x in P for y in Q}:
        B={x+q for x in Q}
        for r in {x-y for x in P for y in R}:
            C={x+r for x in R}
            if not B&C or P&B&C:
                continue
            tested+=1
            U=sorted(P|B|C)
            assert max(Counter(x+y for i,x in enumerate(U) for y in U[i:]).values())>=3
assert tested==222
```
Thus at each unequal type one point hits all of its actual incident rectangles.

An equal type (d,d) has only one potential rectangle incident to it, the four-point progression of step d. The only two possible three-point progression occurrences of step d are neighboring copies within just such a four-point progression, by the reflection lift. If the incident rectangle is present, its two central points belong to both three-point copies. If it is absent, the single possible AP occurrence needs only one point. Thus the same one-point coverage holds at an equal type, including its attached AP edge. At a private leaf, a point hitting all occurrences of its AP likewise exists.

## Upper and lower repair bounds

Take a minimum vertex cover of the augmented forest. At every cover vertex with actual incidences, delete one common point of those motifs as just proved. Every repeated sum in a length-H window has either a nondegenerate rectangle or AP motif, and its type edge is covered. The number of deletions is at most the cover number, equal to ν(T_H) by the elementary matching–cover theorem for bipartite graphs.

Conversely take a maximum matching of the type forest and realize one motif for each edge. Two different chosen motifs share no triple type, so their mixed sum has at most two representations if placed at separate macro-indices. Inside a motif the cap is also two. Use macros with all unordered macro-sums unique and spacing greater than 2H; one can add infinitely many further singleton macros. The chosen bad windows are disjoint, so each forces one deletion. This proves the exact worst-case identity. It does **not** say that the deletion number on a given board equals the largest number of disjoint bad windows on that board; actual rectangles covering a type match can overlap, as in Gauss's example (its nine actual type edges are disjoint in the forest despite every two actual motifs intersecting).

## A clean asymptotic error for the sharp constant

The AP leaves change the count by at most O(H). Combining the exact worst-case identity with the [Euclidean recursion integral and lattice error](https://app.slack.com/archives/C0CR5PHT4LR/p1796891472468249) gives sharp repair count c H²+O(H^(3/2)√log H), with the same constant c as for separated rectangle packing. The new fact is sharpness for arbitrary boards, not just for separated packing. Moving-window nested repairs remain a distinct problem.
