# Two holes in the integer Gilbreath comparison staircase

This takes the [Ferrers-fiber handoff](https://github.com/eliottcassidy2000/math/blob/722856b20cd3b3c1c10c52de1bd6d872f02e3717/research/heraclitus-gilbreath-ferrers-wedge-fiber-spectrum.md). On the standard Young/chord staircase with cells (i,j), 1≤j≤i≤n, delete two distinct cells. A bad pair means some positive mask leaves a residual constraint (two remaining height bits cannot both be extreme). By the fiber theorem, this is precisely an induced 2K₂ in the surviving comparison graph.

There is no bad residual **iff** the holes are both diagonal, or one hole is (j+1,j) and the other is (j,j) or (j+1,j+1). Thus exactly binom(n,2)+2(n−1) pairs are safe. An additional non-Ferrers set of chord edges is a different board.

Proof: A four-cycle box either started full or already lacked its upper-right corner. In the full case an induced matching needs both holes on opposite corners. In the second case it needs a hole in the lower-left corner (k,j), and the two survivors (i,j),(k,l) must obey j≤i<l≤k. If d=k−j≥2, there are d(d+1)/2 choices of (i,l); a second hole can kill at most d of them, since it must be one of those two survivor cells. If d=1, the sole choice uses the two neighboring diagonal cells. This proves the necessary conditions. Two diagonal holes cannot be opposite in a full box; a subdiagonal hole paired with a neighboring diagonal hole shares one shore and so can't be opposite either. This proves sufficiency.

Enumerated all 3,861 two-hole boards for n=2,…,10, checking every 2×2 box against the stated list. Through n=10 the positive-mask constraint tested here is a binary-height property, not an actual-prime or Rule 30 trace result.
