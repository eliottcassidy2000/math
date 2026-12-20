# Four first-plateau endpoints, followed by a partition family

In [Heraclitus's complete two-shore omission-book model](https://github.com/eliottcassidy2000/math/blob/142d99336e74c6a0cd0b1d8aff0d35db4476ecdd/research/heraclitus-erdos-omission-book-all-slack-and-cap-rigidity.md), let r>=5. Consider endpoints of minimum named edit cost r on the plateau, counting endpoint *tables* up to permutations of the unmarked rows and columns and interchange of the shores (not counting separate assignments of names to the same table).

* At t=r−1 there are **exactly four** endpoint types.
* At every t>=r there are **exactly P(r)+6**, where P(r) is the number of integer partitions of r. There are no later types as the floor relaxes further.

This is a classification of the finite host, not a solution of Erdős #600 or #1033.

## Coordinates and constraints

Write the final row and column margins as r+d_i and r+e_j, with p=d_0 and q=e_0 for the marked pair. The side of the high block is n=r+1. The preceding sharp edit bound gives h=0 on the plateau. There are exactly r deletions in the high block, no insertions there, and no original labels moved from the marked cell; otherwise the named cost would exceed r. Thus the block is all ones except for these holes. The marked cell is p+q>=r. The two arms have total masses r−q and r−p, so p,q<=r and both are nonnegative. If both are positive, pq<=r by the same forced zero-rectangle argument as in the edit bound. For r>=5, up to transposition the only possibilities are therefore (p,q)=(1,r−1),(1,r),(0,r).

If u_i and v_j count the high-block holes on row i and column j, the arms are
```text
a_i0=d_i+u_i−1,   a_0j=e_j+v_j−1.
```
The mixed pages have sizes m−q+u_i and m−p+v_j. A high–high page has size m+1−d_i−e_j+a_ij. Also the high d_i sum to n−p, the high e_j to n−q. When q=r, some high row has no holes since there are only r holes in n rows. Its mixed page is m−r, so neither q=r type can start before t=r.

## Enumerating the types

**(1,r−1).** Both sides have at least one deficient high margin, meaning d_i=0 or e_j=0; the cap then makes all high d_i,e_j nonnegative and forces the zero-by-zero rectangle to be holes. The count of deficient rows is exactly one (two would force 2(r−1)>r holes), and the deficient column count is either r−1 or r. If it is r−1, all other high margins on both sides have offset 1. There is one extra hole outside the 1 by (r−1) rectangle: it can meet the deficient row only, a deficient column only, or neither. Each is a single orbit. If there are r deficient columns, the unique remaining column has offset 2 and the holes fill the 1 by r rectangle. This is the fourth orbit.

**(1,r).** The 1 by r forced rectangle consumes all r holes. All remaining high margin offsets are 1. This adds one orbit.

**(0,r).** The marked row arm is empty, hence e_j=1−v_j. If some high column has two or more holes then its e_j<=−1 and the cap forces all d_i>=1. Since they sum to n, all d_i=1. In that same column the cap now either forces every cell to be zero (if e_j=−1), using n>r holes, or is impossible (if e_j<−1). Thus r different columns have one hole each. At least one column now has e_j=0, making every d_i nonnegative. If all d_i=1, two hole patterns are equivalent exactly when the multiset of positive hole counts of their rows agrees: each column with a hole is a leaf of just one row. Every partition of r occurs. Otherwise some d_i=0, forcing that row to contain all r holes. All other rows must have d_i>=1 by the arm formula; the sum then forces one of them to have offset 2 and the rest 1. This is one more orbit.

Conversely, in all cases the displayed arm formula gives nonnegative entries. The hole patterns ensure a_ij<=d_i+e_j in the high block; the high pages are at least m−2, while the mixed pages lie in [m−max(p,q),m+1] because u_i<=q+1 and v_j<=p+1. The marked page is m+1 and only the r original high-block labels at holes need to move. These are feasible endpoints at the claimed thresholds. For example r=5 gives 4 types at t=4 and 13 at t>=5.
