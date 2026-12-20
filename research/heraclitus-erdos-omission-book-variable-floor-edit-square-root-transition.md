# Variable floor slack gives a sharp square-root transition in omission repairs

The [one-page repair theorem](https://github.com/eliottcassidy2000/math/blob/93643b7933d4ef61e7d6dd009438c4e32c2c15ab/research/heraclitus-erdos-omission-book-sharp-labeled-repair.md) concerns a two-sided omission host for Erdős #600/#1033. Keep the same host: both outside shores have d=r+2 vertices, a=d(d−1)−1 vertices each omit one neighbor in each shore, and the host spine is complete. An edit changes the omitted pair of one named vertex. Start from any maximum-floor book, floor m=(d−1)(d−2). The goal is endpoint page range contained in [m−t,m+1], since m+1 is the globally best cap. For **1≤t and 2t<r**, the exact minimum edits are
```
2r − t − min(t,floor(r/t)).
```
The linear gain of two edits per page lasts through t²≤r. Beyond that square-root threshold one cannot balance both edited arms at full slack. This is still the reference complete host, not an unrestricted Erdős theorem. It does not claim the same formula once 2t≥r.

## Lower bound with arbitrary endpoint margins

At maximum floor the old matrix, with its low row and column marked 0, has one in every high–high cell, zero on the mixed arms, and r in (0,0) (the prior note proves uniqueness up to labels). For an endpoint write R_0=r+p, C_0=r+q, and x=x_00. The required cap says R_0+C_0−x=2r+h with integer h≥0; thus x=p+q−h. The floor row-sum bound gives both p,q≤t+1. Moreover, if p=t+1 or q=t+1, the entire row/column's available surplus above m−t is t, so its (0,0) value is at most m and h≥1. Therefore x≤2t+1≤r.

At least r+h old high–high omissions must move out of their block (its total loss), and at least r−x old marked (0,0) omissions must move. These are separate labels, giving cost ≥2r+2h−p−q. If p,q>0, some high row and high column have quota ≤r. The cap on their spines forces all high row and column quotas ≥r (every such pair of quotas sums to at least 2r). There are at least p high rows and q high columns of quota exactly r, since the old high total lost p or q. Every intersection of those deficient rows and columns must have zero omissions by the cap. Hence p q≤r+h.

Let M be the largest p′+q′ for 0≤p′,q′≤t and p′q′≤r. If p or q is nonpositive, then p+q−2h≤t≤M. If h=0 both quotas are already feasible for M. If h≥1 and both are positive, clamp p,q at t. With no clamping we can cut the remaining product excess over r by decreasing one coordinate by at most h. With clamping, at most two units were removed and the product has already dropped at least one, so at most h−1 further unit decreases are needed. In either case the original sum falls by at most 2h. Thus p+q−2h≤M and the cost is ≥2r−M. At a fixed sum s≥t the smallest product in the square [0,t]² is t(s−t) at an endpoint, so M=t+min(t,floor(r/t)).

## Construction: one rectangle and a matching

Set P=t, Q=min(t,floor(r/t)), so P,Q≥1 and PQ≤r. Among the r+1 high rows and columns delete the entire P×Q rectangle of old omissions, then delete r−PQ further omissions along a matching outside it. Such a matching exists: the cyclic permutation shifting columns by Q avoids the forbidden rectangle since P+Q≤2t<r+1. Mark the chosen P high rows and Q high columns as deficient.

For each high row, place the number of deletions on that row minus its deficiency flag into the (row,0) arm. Similarly fill the (0,column) arm. These are nonnegative because every deficient row or column hits the removed rectangle. Leave x=P+Q old omissions at (0,0), and assign the r removed high–high labels and r−P−Q excess old (0,0) labels to those arms. The low margins are now r+P, r+Q; high margins are r for deficient rows/columns and r+1 otherwise. At a deficient crossing the square cell is zero. The other high–high pages are within [m−1,m+1]. At a deficient high row the arm multiplicity is Q−1 or Q, giving [m,m+1]; at a regular high row it is zero or one, giving [m−Q,m−Q+1]. The column calculation exchanges P and Q. The (0,0) page count is m+1. Thus the whole spine meets the endpoint constraints, with exactly 2r−P−Q edits.

Example: r=20,t=8 gives 30 changes, not the 24 predicted by extending the near-floor linear formula. Direct construction replay checked 4,830 pairs with 3≤r≤140 and 2t<r (49,851,235 page counts), plus nonnegativity, total omission quota, and edit cost for each.
