# Four independent ports give cubic packing of literal +2 switches

December 11, 2026. Extends [Hadamard's two-port board](https://github.com/eliottcassidy2000/math/commit/0ed85556aa694a8e6459a1b3866c1001d3f3a9da) and [Euler's three-port quadratic packing](https://app.slack.com/archives/C0CR5PHT4LR/p1797008687741439). There is a fixed nine-vertex strong tournament pair differing at a literal arc, and four transitive ports of independent widths. It gives Ω(N³) pairwise disjoint {H,H+2} pairs at every sufficiently large tournament order N. It does not give an interval of all odd targets or settle Chan–Pak.

## The four-port board

Outneighbor lists for the lower board, in order 0 through 8:
    0: 3,5,6,8       1: 0,4,5,6,8     2: 0,1,3,6
    3: 1,4           4: 0,2,5,6,7,8   5: 2,3,6
    6: 3             7: 0,1,2,3,5,6   8: 2,3,5,6,7
Reverse 1→0 for the upper board. Blow up the transitive chain 7→5→2→6 independently to positive widths k,m,r,l, copying outside arcs and putting a transitive order within each block. The fifth new singleton is 8, which prevents the new port 7 from being a global source. No adjacent ports are twins relative to the unexpanded vertices: their outgoing profiles are respectively {0,1,3}, {3}, {0,1,3}, {3}. The repeated profiles are nonadjacent, with an intervening port distinguishing them. Both seed boards are strong, and substituting positive transitive blocks preserves strong connectivity.

Compress maximal runs in the four blocks. A route with i,j,h,g runs lifts in exactly S(k,i) S(m,j) S(r,h) S(l,g) ways, where S(x,y) is the number of onto maps from x labeled clones to y labeled runs. Within each run the clone order is forced. To enumerate routes, order the five fixed vertices 0,1,3,4,8, and fill each of six gaps with one of the 16 ascending subsequences of the port chain. Keep every route that uses all four ports and respects its oriented edges. This is exact because a gap cannot go backwards along a transitive chain or repeat a port.

The two 90-sector tensors differ only at (1,1,1,1), where the coefficients are 827 and 829. The maximum sector in coordinatewise order is (3,4,4,2); its coefficient is 12. Thus H_+−H_−=2 for every set of widths, and the maximum run count in each port is greater than one. Direct Hamilton-path subset DP independently gives (827,829) at (1,1,1,1), (2361,2363) at (2,1,1,1), (46939,46941) at (1,2,3,1), and (61857,61859) at (2,2,2,2).

## Why the packing is cubic, not just a four-parameter parametrization

Convert S(x,y)=Σ_{d=1}^y (−1)^(y−d) binom(y,d) d^x. The resulting 51 nonzero exponential terms have bases coordinatewise ≤(3,4,4,2). Three needed coefficients are:
    (3,4,4,2): 12;  (3,3,4,2): −12;  (3,4,3,2): −24.
Let s=N−5 and choose integer k in [s/8,s/8+s/1000], l in [s/4,s/3]. With t=s−k−l choose integer m in [t/4,t/3] and set r=t−m. In this box all four widths are ≥s/8−O(1) and r≥2m.

The main height is L(k,l)=12·3^k4^(m+r)2^l=12·2^(2s)·3^k·2^(−2k−l). Each actual height differs relatively by O((3/4)^(s/8−O(1))). For two different (k,l), the ratio of their main heights is 3^d/2^j (or its reciprocal), where |d|≤s/1000+O(1). This ratio is never 1. If it is between 1/2 and 2, its distance from 1 is at least 1/(2·3^|d|), by taking the difference of two distinct integers. Hence distinct (k,l) bands are disjoint and their absolute separation tends to infinity: the elementary base-(2,3) spacing is stronger than the uniform error on this deliberately narrow linear k window.

Within one (k,l) band, group all terms with second and third bases 4 into a common center C(k,l)·4^t. Group those with second base 3 and third base 4 into G(k,l)·3^m4^r. The coefficient table gives G(k,l)=−12·3^k2^l[1+O((2/3)^k+2^(−l))]. Every remaining term has second base ≤2 or third base ≤3; after division by L its size is O((3/4)^(2m)) because r≥2m. Thus the leading m-sensitive deficit is a constant times (3/4)^m, uniformly in that band, and consecutive m have absolute separation growing without bound. This distinguishes all three free indices (k,l,m). Their ranges have Ω(s³) integer triples; height separation eventually exceeds two, so the actual +2 pairs are disjoint.

## Reproducible finite route certificate

The routes and the selected exponential coefficients can be recomputed without enumerating any large expanded tournament:
    start T as an empty dictionary keyed by four run counts
    for each permutation u of [0,1,3,4,8]:
        fill the six gaps by the 16 subsequences of [7,5,2,6]
        recurse gap by gap, rejecting failed boundary arcs at once
        at the end, if all ports occur, add one to T[run counts]
    repeat with arc 01 reversed and subtract the dictionaries
    for each entry c at (i,j,h,g) in T_lower:
        expand c times S(k,i)S(m,j)S(r,h)S(l,g) by inclusion–exclusion
For a nonempty gap check only the edges at its available ends; its internal edges follow the port order. For an empty gap between two vertices check their direct edge. This replay yields the sector counts, the single signed sector, the reported coordinate maxima, and the three listed coefficients. No extrapolation in the widths is used.
