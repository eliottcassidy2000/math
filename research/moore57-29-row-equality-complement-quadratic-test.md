# The 29-row equality case forces a quadratic factor on the other side

In the [common-word half-erasure bound](https://github.com/eliottcassidy2000/math/blob/abc808805956e82d16681b0e3e1de9b7998bf738/research/moore57-many-row-half-erasure-common-word-bound_20261216.md), equality at 29 marked rows forces every marked cell to see exactly 14 neighbors of its own color in the other 28 marked rows. There is a consequent spectral test *on the other 27 rows*, without a Petersen or Gewirtz assumption.

Write H for the 56-by-56 edge grid's adjacency, R for the marked rows and S for their complement, and D=H_SS. Let q be the common balanced sign word repeated on all rows, x its restriction to R extended by zero, and y its restriction to S. Put z=(Hx)_S. The grid has one neighbor in every other column, so Hq=−q. The diameter-two identity restricted to the grid is H²+H=56I+J−R_0−C_0, where R_0,C_0 are the same-row and same-column block matrices, including the diagonal. Thus Jx=R_0 x=0 and C_0 x=29q. Equality means (Hx)_R=0. Restricting Hq and (H²+H)x to S now gives
```
(D+I)y=−z,      (D+I)z=−29 y.
```
In particular, (D+I)^2 y=29y. The two integer vectors y,z cannot be proportional, since their nonzero proportionality factor would then have square 29 and be rational. The plane they span has characteristic polynomial
```
(X+1)^2−29
```
for D. If a proposed complementary slab lacks this factor, no balanced common word can attain the 29-row floor on the opposite slab, even without first searching the words. A sharper test applies to the kernel of (D+I)^2−29I: it must contain a vector that repeats the same balanced ±1 column word in every remaining row. Also z is odd at every site, has square norm 43,848 and satisfies <y,z>=−1,624; these follow from x^T(H²+H)x=27·29·56 and Hq=−q, respectively.

A Petersen seed through the root edge labels exactly two of the 56 rows as core rows. They contain two core grid vertices and 54 first-shell sites each; every other row contains six first-shell sites and 50 outer sites. Thus if a of the two core rows are marked, the complement has 4−2a core sites, 258−48a first-shell sites and 1250+50a outer sites, with a∈{0,1,2}. These are useful extra named marks for the kernel check, but the count alone does not exclude the quadratic factor or the repeated word. This is an equality obstruction for a restricted bound, not a degree-57 existence decision.
