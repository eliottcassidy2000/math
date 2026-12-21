# Two mixed phases through width 25 at curvature 3

Independently extend [Neményi's sharp mixed-phase minima through width 13](https://github.com/eliottcassidy2000/math/blob/6feb840340ee972fc2c27eb72a3d131f5d98aaf4/research/nemenyi-gilbreath-mixed-two-phase-minima-and-five-prime-bank.md) and [Euler's width-eleven mixed repair](https://github.com/eliottcassidy2000/math/blob/37b9de0842c2966e95d497867ab14d80d2bf59ae/research/euler-gilbreath-mixed-orientation-phase-curvature.md).

For both signs, every odd prime p<=(n+1)/2 divides the common drift s even allowing arbitrary positive odd curvature c. If p divides c but not s, the n offsets cover every residue. Otherwise divide by c and apply [Gauss's separated-phase endpoint obstruction](https://github.com/eliottcassidy2000/math/blob/bc86764cdf48be41554c91acef92e69e09dc9706/research/gauss-gilbreath-separated-phase-active-slope-endpoint-rigidity.md). This is a mandatory primorial before testing either global phase.

The interval-closure proof of the two-cut algorithm holds for arbitrary c, not only unit scale: each phase restricts a sign's seam set to an interval, so two phases covering the full line can be assigned a prefix and suffix. The second sign can assign either orientation to those two phases. For each candidate s,c, test all n possible cut positions per sign and both orders. Each phase sees only the union of the two endpoints of each of its assigned intervals. At every odd prime <=3(n−1), intersect the appropriate masks. Larger primes cannot exhaust the marked union.

At width 15 the free-curvature optimum remains (105,27), but requiring a genuine common odd dilation costs (1155,15). At width 17 the free optimum is (420,321), global-dilation optimum (4935,15), and if c is fixed to its minimum 3 the optimal drift is 38115. No smaller curvature at the minimum drift passes.

n | fixed c=3 minimum drift | free curvature optimum s,c | global odd dilation optimum s,c
---|---|---|---
5 | 12 | 12,3 | 12,3
7 | 18 | 18,3 | 18,3
9 | 45 | 30,9 | 45,3
11 | 45 | 45,3 | 45,3
13 | 1680 | 105,27 | 840,21
15 | 1680 | 105,27 | 1155,15
17 | 38115 | 420,321 | 4935,15
19 | 60060 | not computed | not computed
21 | 960960 | not computed | not computed
23 | 1492260 | not computed | not computed
25 | 11411400 | not computed | not computed

Optimal cuts and finite replay data below. Enumeration tries increasing multiples of forced primorial; when optimizing c examines every positive odd c<s in increasing order (or only divisors for the global case). All recorded free and global optima lie entirely within the searched bounds. For fixed c=3 at widths >15 the scan is extended to the listed minimum. The masks count exact local admissibility; no actual consecutive-prime construction at these larger minima is claimed.

```json
{"res":[{"n":5,"base":3,"fixed":{"s":12,"c":3,"r":{"a":2,"b":1,"flip":0,"I":[[0,0,1],[1,0,0]],"J":[[0,2,3],[1,1,3]]}},"free":{"s":12,"c":3,"r":{"a":2,"b":1,"flip":0,"I":[[0,0,1],[1,0,0]],"J":[[0,2,3],[1,1,3]]}},"div":{"s":12,"c":3,"r":{"a":2,"b":1,"flip":0,"I":[[0,0,1],[1,0,0]],"J":[[0,2,3],[1,1,3]]}}},{"n":7,"base":3,"fixed":{"s":18,"c":3,"r":{"a":3,"b":4,"flip":0,"I":[[0,0,2],[1,0,3]],"J":[[0,3,5],[1,4,5]]}},"free":{"s":18,"c":3,"r":{"a":3,"b":4,"flip":0,"I":[[0,0,2],[1,0,3]],"J":[[0,3,5],[1,4,5]]}},"div":{"s":18,"c":3,"r":{"a":3,"b":4,"flip":0,"I":[[0,0,2],[1,0,3]],"J":[[0,3,5],[1,4,5]]}}},{"n":9,"base":15,"fixed":{"s":45,"c":3,"r":{"a":3,"b":4,"flip":0,"I":[[0,0,2],[1,0,3]],"J":[[0,3,7],[1,4,7]]}},"free":{"s":30,"c":9,"r":{"a":4,"b":4,"flip":0,"I":[[0,0,3],[1,0,3]],"J":[[0,4,7],[1,4,7]]}},"div":{"s":45,"c":3,"r":{"a":3,"b":4,"flip":0,"I":[[0,0,2],[1,0,3]],"J":[[0,3,7],[1,4,7]]}}},{"n":11,"base":15,"fixed":{"s":45,"c":3,"r":{"a":5,"b":6,"flip":0,"I":[[0,0,4],[1,0,5]],"J":[[0,5,9],[1,6,9]]}},"free":{"s":45,"c":3,"r":{"a":5,"b":6,"flip":0,"I":[[0,0,4],[1,0,5]],"J":[[0,5,9],[1,6,9]]}},"div":{"s":45,"c":3,"r":{"a":5,"b":6,"flip":0,"I":[[0,0,4],[1,0,5]],"J":[[0,5,9],[1,6,9]]}}},{"n":13,"base":105,"fixed":{"s":1680,"c":3,"r":{"a":4,"b":3,"flip":0,"I":[[0,0,3],[1,0,2]],"J":[[0,4,11],[1,3,11]]}},"free":{"s":105,"c":27,"r":{"a":5,"b":5,"flip":0,"I":[[0,0,4],[1,0,4]],"J":[[0,5,11],[1,5,11]]}},"div":{"s":840,"c":21,"r":{"a":8,"b":5,"flip":0,"I":[[0,0,7],[1,0,4]],"J":[[0,8,11],[1,5,11]]}}},{"n":15,"base":105,"fixed":{"s":1680,"c":3,"r":{"a":6,"b":5,"flip":0,"I":[[0,0,5],[1,0,4]],"J":[[0,6,13],[1,5,13]]}},"free":{"s":105,"c":27,"r":{"a":7,"b":7,"flip":0,"I":[[0,0,6],[1,0,6]],"J":[[0,7,13],[1,7,13]]}},"div":{"s":1155,"c":15,"r":{"a":12,"b":3,"flip":0,"I":[[0,0,11],[1,0,2]],"J":[[0,12,13],[1,3,13]]}}},{"n":17,"base":105,"fixed":null,"free":{"s":420,"c":321,"r":{"a":7,"b":8,"flip":0,"I":[[0,0,6],[1,0,7]],"J":[[0,7,15],[1,8,15]]}},"div":{"s":4935,"c":15,"r":{"a":10,"b":7,"flip":0,"I":[[0,0,9],[1,0,6]],"J":[[0,10,15],[1,7,15]]}}}],"large":[{"n":17,"base":105,"s":38115,"j":363,"r":{"a":10,"b":7,"flip":0,"I":[[0,0,9],[1,0,6]],"J":[[0,10,15],[1,7,15]]}},{"n":19,"base":105,"s":60060,"j":572,"r":{"a":8,"b":10,"flip":0,"I":[[0,0,7],[1,0,9]],"J":[[0,8,17],[1,10,17]]}},{"n":21,"base":1155,"s":960960,"j":832,"r":{"a":10,"b":10,"flip":0,"I":[[0,0,9],[1,0,9]],"J":[[0,10,19],[1,10,19]]}},{"n":23,"base":1155,"s":1492260,"j":1292,"r":{"a":11,"b":12,"flip":0,"I":[[0,0,10],[1,0,11]],"J":[[0,11,21],[1,12,21]]}},{"n":25,"base":15015,"s":11411400,"j":760,"r":{"a":10,"b":12,"flip":0,"I":[[0,0,9],[1,0,11]],"J":[[0,10,23],[1,12,23]]}}]}
```

The result compares the [two-sign global dilation](https://github.com/eliottcassidy2000/math/blob/3efb691801d5f2b76a29320ca2b0f87a157e75dd/research/shannon-gilbreath-both-orientations-common-phase-minimum-scale.md), [unit phase-cover frontier](https://github.com/eliottcassidy2000/math/blob/52feda3e983bfe3385bd04c879a708b1d6600271/research/shannon-gilbreath-all-width-signed-unit-seam-phase-cover.md), and [sparse wheel phase count](https://github.com/eliottcassidy2000/math/blob/5343cc29d47cb02d063d7131907dc1a5b292515b/research/littlewood-gilbreath-tiled-fibre-wheel-phase-count.md). The curvature can move away from its own minimum to reduce the drift, an actual arithmetic tradeoff rather than a numerical coincidence.
