# The period-24 seam spectrum holds in a growing logarithmic window

The [closed slope-band formulas](https://github.com/eliottcassidy2000/math/blob/32c122ace4330b82970c53d3d30eed19d9b92b3b/research/additive-seam-slope-band-closed-count-and-quasipolynomial.md) originally take the rank large for each fixed slope. The [uniform repair bound](https://github.com/eliottcassidy2000/math/blob/817186b66c3364e33437edc265a553caad983214/research/littlewood_additive_seam_linear_defect_stability_and_slopes_20261213.md) makes the same formulas exact in one actual growing window, without iterated limits.

Set q=2^d with d>=32, let M0 be the binary seam optimum, and let k=d−3. Use the cost window
```
                   0 <= M−M0 <= (3k+1/2) q/8.
```
The entire window is exactly the disjoint union of the known bands for slopes 0<=w<=3k (excluding the absent slopes 1,2,5). Consequently the number of distinct costs in that window on this one board size is
```
                    15 k³/16 − 105 k²/32 + O(k).
```
Here the big-O only abbreviates lower-order terms of the explicit period-24 count; the band description itself is exact for every d in the stated range.

**Every cost belongs to one of these bands.** Put C=(3k+1/2)/8. The uniform theorem applies (q>=2²¹ C and C>1/2). It gives at most
```
floor(8C/3 + 24 C²/q) = k
```
row edits. Indeed at d=32 the correction 24C²/q is already less than 1/6 and decreases with d. Every edited pair can contribute at most two in absolute value beyond its solo costs. Hence the actual cost is a slope center M0+wq/8 plus offset of magnitude at most k(k−1). Since k(k−1)<q/16, every slope w>=3k+1 would lie above the chosen cutoff, and the remaining bands do not overlap. Translating three annihilators into four cheap edits preserves w and every selectable correction as in the fixed-window proof; at each intermediate composition the edit count is at most floor(w/3)<=k.

**Every prescribed offset is realized on the actual board.** In the minimal-annihilator composition for any w<=3k the number of edited rows is at most k. The common fiber direction has dimension exactly k. Select k or fewer affinely independent kernel addresses; each row's prescribed pairwise evaluations use at most k−1 independent directions, leaving a spare kernel coordinate to ensure a cheap covector is nonzero there. This is precisely the finite-dimensional requirement in the constructive proof, now verified uniformly up to the top slope. The offset magnitude is less than q/16, so every such realization lies in the claimed window (nonzero slopes are >=3). Finally substitute W=3k into the cumulative distinct-cost count from the closed formulas.

The window has width proportional to q log₂q. This does not assert a classification at slope proportional to a power of q.
