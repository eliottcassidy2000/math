# The same Gilbreath seam has quotient width 11, but replacement width 9

For [the 14-state cutoff-2909 seam](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md), identify prefix words with equal reachability profile A and suffix words with equal support profile B. Their compatibility is the binary matrix M_ij=[A_i intersects B_j]. Identification of old states is optimally width 11 by that note. Arbitrary replacement at this *one cut* is instead optimally width **9**.

Every new cut state contributes a rectangle of prefix/suffix pairs, which must contain only ones. Conversely a cover by 1-rectangles gives a replacement using those Cartesian products as states. To implement at the cut one can determinize the two shores toward the cut to read their masks, then route into the new states whose rectangles include each mask. This optimizes the interface size only: neighboring layers may grow. Collapsing duplicate profiles does not change the minimum, since a cover of representatives extends by identical copies.

Rows of M, little-endian column masks: [253,367,287,19,15,511,264,36,391,1,12,12,257].

A nine-rectangle cover, entries (row set, column mask):
```
[[0,1,5,7],36]
[[0,1,2,3,4,5,8,9,12],1]
[[0,1,5],109]
[[0,5,8],133]
[[1,2,3,4,5,8],3]
[[0,2,3,5],17]
[[0,1,2,4,5,6,10,11],8]
[[1,2,5,6,8,12],256]
[[0,1,2,4,5,7,8,10,11],4]
```
OR the masks assigned to a row to recover exactly its original mask; no zero entry is added. The nine positions
```
(0,4) (1,6) (2,1) (6,3) (7,5) (8,7) (9,0) (10,2) (12,8)
```
are all ones and for any two at least one crossed entry is zero, so no 1-rectangle can cover two of them. This proves exact optimality without relying on the search used to find the cover. Thus quotient and refactor really are different operations on the same arithmetic witness. This statement is local and does not establish a lower global sieve cutoff.
