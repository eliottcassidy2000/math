# Mixed winner rows: reversible integral coordinates, but nonmonotone cost

The atlas's [directed Ferrers integration](https://github.com/eliottcassidy2000/abstract-structures/blob/0fbfa82b7f8df9249bb465e55f3c0341256fbf39/abstract-concepts/gilbreath-endpoint-mask-integral-cones.md) assigns one positive endpoint value per row to the constant-row winner words. For an arbitrary strict mask the reversible coordinate survives, but the endpoint must become a minimum **value**, possibly attained in the interior. The span can then go down when one coordinate goes up.

Take n positive integer gaps. At depth r prescribe the sign vector s_r of the next-minus-current comparisons, using ±1 only. Write Y_r for the height row. Set a_r=min(Y_r) for each of the n rows including the final singleton. Recover the entire triangle backwards. If y=Y_(r+1), use the partial sums
```
S_0=0;  S_j=Σ_{i<j} s_r(i) y_i;
Y_r(j)=a_r+S_j−min_i S_i.
```
Every choice of n positive integer marks works: the reconstruction is positive and its signed differences are exactly the prescribed ±y_i. Conversely, actual absolute differences and row minima recover the marks, so the correspondence is bijective. In particular **every strict mask is realizable**, without scale separation. For each choice of a minimizing slot in every row the inverse is integral and linear; fixing the least slot in case of multiple minima partitions mark space into finitely many homogeneous polyhedral regions. On each region the change of coordinates is unimodular: at each level, signed neighboring differences together with the value at one fixed slot give an integer inverse by telescoping. The global map is piecewise linear, unlike the constant-row case.

## A five-gap exact minimum where all-one marks lose

Use rows LLLL / RLL / LL / L, counted downward from the input gaps. Let the marks from top to bottom be a,b,c,d,e≥1. The bottom three rows, read upward, are
```
[e],                 [d+e,d],                 [c+2d+e,c+d,c].
```
The partial sums above the third of these are (0,c+2d+e,d+e,d+e−c). Put t=max(0,c−d−e). Then the length-four row is
```
(b+t, b+t+c+2d+e, b+t+d+e, b+t+d+e−c).
```
The final upward all-left integration weights these entries by 1,2,3,4 in the sum of the top gap row. Thus the span is
```
5a+10b+11d+9e−2c+10·max(0,c−d−e).
```
For fixed a,b,d,e it is strictly decreasing up to c=d+e and strictly increasing thereafter. The exact global minimum is 31 at (a,b,c,d,e)=(1,1,2,1,1), producing (12,11,5,2,1). The all-one marks give (12,11,6,3,1), span 33. Both yield the same strict mask; increasing the interior mark shortens the span by changing the contribution of the signed partial sums. Direct integer replay checks both masks and all 5^5 mark vectors in [1,5]^5 against the formula and minimum. The optimization argument is independent of that finite check.

This is an inverse coordinate system for arbitrary **strict** masks, not a law for prime gaps. A tie means that the next-row output at that location is zero; a single positive mark per row no longer encodes its constraints. For tied masks the [tie-rank cone](https://github.com/eliottcassidy2000/math/commit/5633789c4c3835ba5f5c2a7f9415bb46442f735b) keeps those equalities explicitly.
