# Dense optimal banks four below a triangular shore size

The [triangular optimizer classification](https://github.com/eliottcassidy2000/math/blob/d02e3cf6a6a2f3b11cb5901dcc16f859222e063a/research/gilbreath-first-cross-rung-triangular-optimizers-and-label-count.md) has only s crosses at s=k(k+1), and only s or s+2 at s=k(k+1)−2 (k≥4). At **s=k(k+1)−4**, there is a different optimal family with
```
X=2s+(k−2)(k−1)=3s−4k+6
```
crosses, even though an optimal bank with s crosses still exists. This is a construction, not a full classification at s=k(k+1)−4. At s=16 the dense bank has 38 crosses and 252 total reads; at s=26 it has 64 crosses and 668 total reads.

**Correction:** The hubs must not be adjacent internally. Keeping that edge adds one read and is not optimal. See the [complete optimizer classification](https://github.com/eliottcassidy2000/math/blob/adc60928fb0711017458c29f850666df637a145b/research/gilbreath-first-rung-four-below-complete-optimizer-classification.md).

## Construction

Put b=k−2, L=s−b and Z=b(k+1). A contains two hubs x,y and an ordinary clique of s−2 sites partitioned into groups P,Q,W of sizes b,b,Z. Omit xy; join x internally only to P and y internally only to Q. B is a complete shore with the clique on a marked set C of b vertices omitted. Across the seam:

* Each B vertex outside C joins both x and y.
* Split W into b named groups of k+1 vertices, one for each c in C. Join each w to its assigned c.
* No other cross reads.

There are 2L+Z cross reads and 2(s−2−b)+1+binom(b,2) internal omissions. The total is therefore s²−(binom(k,2)−2). By the [unrestricted value formula](https://github.com/eliottcassidy2000/math/blob/beee2be8f0e98dd3590f6c84212a133bf54f370b/research/gilbreath-first-balanced-cross-rung-unrestricted-exact.md) this is optimal: the two candidate savings at k−1 and k have maximum binom(k,2)−2 for k≥4.

## All odd–odd cuts

Write c for cross degree, u for internal omission degree. For the two-site cuts the net degrees c−u are 1 at the hubs, −1 on all ordinary A sites, 2 on B outside C and 4 on C. Every mixed pair sums to ≥1, and each queried cross pair sums to ≥3. For the opposite singleton orientation, the cross count is X−c(a)−c(b')+2·1_(ab' queried). To pass it suffices that X≥(c+u)(a)+(c+u)(b')+1. The maxima of c+u on the two shores are 2s−2k+3 and 2k−2, and X≥2s+2.

If B splits with at least three on each side, its internal cuts alone have ≥3(s−3)−binom(b,2)≥2s−1 edges. Otherwise its internal contribution is ≥s−b. Let w be the number of ordinary A sites on the chosen side of the cut. If 2≤w≤s−4, their clique contributes at least 2(s−4), which together with B suffices. By complementation the remaining cases have w=0 or w=1. These are the singleton cases already treated, except when both hubs and exactly one ordinary vertex are chosen on A. Then A contributes at least (s−3)+2b−1 internal edges. With B the total is at least 2s+b−4, sufficient for b≥3. If b=2, one extra cross suffices: if B chooses a singleton, a chosen hub joins a B-outside-C vertex on the other side; if B chooses a cosingleton, at least one chosen C vertex has an unchosen W leaf. This proves the full cut demand.

The change is from a minimal star cover to a two-hub cover on one shore coupled to named stars on the other. The graph result concerns optimal pair-read layouts, not actual prime gaps.
