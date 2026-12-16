# Ordinary Latin readouts at distance two and three: seven and nine

This corrects the small-distance values in the [ordinary-count fault note](https://github.com/eliottcassidy2000/math/commit/aaefac28) and its [all-distance extension](https://github.com/eliottcassidy2000/math/commit/30ceb73c). Same model: the six named orientation bits fall in three families of two, the owners and outside contributions are supplied, and each read is an ordinary sum of chosen literals on two different families. Each read yields 0, 1 or 2. Further reports of the same position may be taken and counted separately. This is a local readout, not a graph existence result.

The exact minimum fixed bank size is **six for distance one, seven for distance two, and \(3d\) at every distance \(d\ge3\)**. In particular one wrong ordinary count requires **nine** fixed reads, not ten. A monochromatic (both ordinary) double query is not being used: on a doubled pair our two queries have opposite transport signs.

## Key distance law with parallel edges retained

For bits that change on a subset \(S\), each crossing edge changes its answer. On an edge both of whose endpoints change, exactly one of the two opposite-polarity queries changes. This follows immediately by comparing \(x+y\) to \(2-x-y\), and \(x+(1-y)\) to \((1-x)+y\). Therefore a double edge with opposite polarities contributes **one** for an internal flip and **two** for a cut. In particular a small two-vertex cut through two *single* edges is not an exclusion at distance three if the interior edge is doubled with opposite polarities. This is the missing case in the cubic simplicity argument. Conversely, two complementary queries alone on a pair do not give distance two under a double endpoint flip: only one changes.

For distance two the singleton lower bound requires at least six queries. Equality would make the underlying multigraph 2-regular. On any one connected cycle, including a pair of vertices joined by parallel edges, flip the entire component. At most one edge relation needs to be violated (first satisfy a spanning path), so the resulting distance is at most one. Thus six does not suffice.

For seven, use unsigned queries on two disjoint cross-family triangles, plus a single cross-family bridge between them. A proper difference set that partially cuts a triangle crosses at least two edges. A difference set equal to one full triangle crosses the bridge and changes at least one internal ordinary sum, since among three bits two agree. A global flip changes at least one sum in each triangle. This gives distance two.

## Nine-query distance-three bank

Take the cycle \(0,5,3,1,2,4,0\), where the three families are \(\{0,1\},\{2,3\},\{4,5\}\). Double alternating edges \(05,13,24\), giving one ordinary and one complemented-second read on each; the remaining three edges \(35,12,04\) carry one ordinary read. There are exactly nine reports. Any nonempty proper difference set crosses at least two cycle edges. If the weighted cut has size two, both crossing edges are single, so the change set includes a whole doubled pair. Its two opposite signs supply the missing one. All other proper sets already contribute three or more in the cut. The global flip changes one report on each of the three doubled pairs. This is distance exactly three, since every singleton changes three reports. The degree bound rules out fewer than nine. The doubled pair queries have different polarities and can be placed at different actual anchors of the full Latin table.

## All larger distances

Use the [12-count distance-four bank and 15-count distance-five bank](https://github.com/eliottcassidy2000/math/commit/3a630a3a) together with the nine-count distance-three bank. These generate every \(d\ge3\) by concatenation, and distance adds as a lower bound under concatenation. Singleton flips require \(3d\) reports at every distance, so equality follows. At distance one, six ordinary counts are optimal by the [affine-adversary argument](https://github.com/eliottcassidy2000/math/commit/d29971b8). Recovery under \(e\) wrong and \(s\) missing reports uses distance \(2e+s+1\). This claims neither carry-only nor physical edge-fault distance.

### Direct replay for the corrected low distances

```js
function dist(Q){const W=Array.from({length:64},(_,x)=>Q.map(([i,j,s])=>(x>>i&1)+((x>>j&1)^s)));let d=Q.length;for(let i=0;i<64;i++)for(let j=0;j<i;j++)d=Math.min(d,W[i].filter((v,k)=>v!==W[j][k]).length);return d;}
const seven=[[0,2,0],[2,4,0],[4,0,0],[1,3,0],[3,5,0],[5,1,0],[0,3,0]];
const nine=[[0,4,0],[0,5,0],[0,5,1],[1,2,0],[1,3,0],[1,3,1],[2,4,0],[2,4,1],[3,5,0]];
if(dist(seven)!==2||dist(nine)!==3)throw Error("ordinary Latin distance");
```
