# Nine marked circle sites need sixteen fixed pair reads

Use the [two-partition obstruction](https://github.com/eliottcassidy2000/math/blob/a2e461e9709a029192fcc86cc393ab4354968a00/research/littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md), the [eight-site census](https://github.com/eliottcassidy2000/math/blob/2246853cc979239501438c4be108821f4a41c094/research/riemann-dark-circle-eight-mark-fixed-bank.md), and the [cubic-edge obstruction](https://github.com/eliottcassidy2000/math/blob/5627427966b21cf03f62967cda1b7be8881b2a7f/research/tournament-clock-unrestricted-fixed-pair-banks-rook-test-seven-eight.md). The unrestricted optimum at **nine** labeled sites is **sixteen** fixed pair reads. No census of nine-vertex graphs is needed. One auxiliary result is that, for n≥6, a universal read graph with at most two vertices of degree at least four must be a wheel.

Here a bank is a graph of queried shorter circular distances between distinct labeled sites. The positions must be determined up to a common rotation or reflection. Known singleton calibration puts the band-edge or logarithmic strict-gap pair data in this geometric form. The lower bound is physically realized already by an alternating band-edge clock; it is not a new strict-gap physical realization claim.

## The degree-three reduction

Call a graph ambiguous if labels admit two nonconstant partitions (rows and columns) such that each read edge lies within a row or within a column and every cell has at most two labels. Such a grid gives two noncongruent placements on a circle; these conditions are also necessary by taking the partitions of differences and sums of two competing placements.

A universal graph must be 3-vertex-connected. For a separator of two vertices, place the separator antipodally, the two sides generically, and reflect one side while fixing the separator. For a singleton separator the same argument uses a diameter through its one vertex. Disconnected banks allow independent rotations. In each case some unchanged nonaxis label on the other side prevents global congruence. In particular the minimum degree is at least three.

Call the degree-three vertices cubic and the others hubs. In a universal graph with at least five vertices, **every edge between cubic vertices is in exactly one triangle**. If the edge's endpoints share zero or two neighbors, put its two endpoints in one row and all others in a second row. Take components of the crossing edges as columns, including isolated vertices. There are at least two columns, and each contains at most two vertices from either row. This is the cubic-edge obstruction, used here even when other vertices have larger degrees.

Each cubic vertex therefore has at most two cubic neighbors: if all three neighbors were cubic, each would need degree one in the graph induced by those three neighbors, impossible. Consequently the cubic-induced graph consists of paths and cycles, allowing isolated vertices and triangles. Each triangle component is itself an obstruction unless its three exterior neighbors are all the same: put its three vertices in one row and use the crossing-edge components as columns. In the all-same case the common exterior neighbor separates the triangle from the rest, violating 3-connectivity at our orders.

For a cubic component that is a path with at least two vertices, its edges must have a unique shared hub (there is no cubic triangle). At every interior cubic vertex the same hub serves both edges, since the vertex has just one hub neighbor. The two endpoints each have one more hub neighbor. A nontriangular cubic cycle likewise has one shared hub throughout, and an isolated cubic vertex requires three different hubs.

If there are at most two hubs, deleting them must leave a connected cubic-induced graph. It cannot have an isolated vertex or a triangle for n≥6 in a universal bank. A path would need two hubs, but the noncommon hub can attach only to the two endpoints and possibly the other hub, so cannot have degree at least four. A cycle with two hubs similarly leaves the second hub of degree at most one. This leaves only the cycle with one hub, hence a wheel.

## At nine sites only one 15-edge template remains

It is enough to exclude exactly 15 reads: adding edges cannot spoil uniqueness. There are at least six cubic vertices by the degree sum. The at-most-two-hub result already excludes that case (the nine-site wheel has 16 edges). The remaining case has three hubs, each of degree four, and six cubic vertices.

By 3-connectivity every cubic component must meet all three hubs. There can be no cubic cycles, and a triangle component already gives ambiguity. Thus each cubic component is a path (possibly a singleton). A k-vertex path contributes k−1 internal edges and k+2 edges to hubs: the common hub touches the whole path, and its two endpoints touch the other two hubs. A singleton joins all three hubs and fits the same formula.

If there are s paths, the edges touching cubic vertices total 12+s, so s≤3; each hub is touched by each path. Now:
- s=1 forces one hub to touch all six cubic vertices.
- s=2 forces both paths to have length at most three vertices, hence three each. Their common hubs are distinct and already full at degree four. The third hub has degree two, and the one remaining hub edge cannot raise it to four.
- s=3 forces every path to have at most two vertices, hence exactly two each. There are no hub edges, and each hub is the common hub for exactly one of those paths.

Label the last template by hubs 0,1,2 and paired cubic vertices (3,4), (5,6), (7,8), centered at those hubs in order. Orient the pair labels so that the extra hub neighbors are respectively (1,2), (2,0), (0,1). The following grid defeats it:
```
rows:     {0,1,3,6,7,8}  | {2,4,5}
columns:  {0,3,4}        | {1,5,6} | {2,7,8}.
```
All fifteen edges lie in one row or one column, and each column has cell sizes 2 and 1. Thus the bank fails. The wheel gives sixteen reads by the [anchor-first fixed result](https://github.com/eliottcassidy2000/math/blob/d93baa3de26d1fea47d809ace0421db1cd32c27a/research/riemann-dark-circle-anchor-first-reading-budget.md).

For any grid witness at nine labels, rational coordinates with common denominator 256 suffice. Index rows r and columns s from zero; assign the first occupant positions (9s−r)/256 and (9s+r)/256 on the two circles. Add half to both coordinates for a doubled cell's second occupant. Within either half-bank the coordinate numerators are injective and have range width at most 80, so no points coincide across the two lifts. The unchanged read edges follow from the same sum/difference identities. The standard uniform alternating physical model realizes those rational addresses using a 512-site clock and equal singleton jets, as in the eight-site construction with its smaller denominator. The separator counterexamples can also be chosen on the same rational grid (put its two fixed labels antipodally and leave distinct off-axis partners unused).

### Replay of the surviving template

```js
const E=[[0,3],[0,4],[3,4],[1,3],[2,4],[1,5],[1,6],[5,6],
         [2,5],[0,6],[2,7],[2,8],[7,8],[0,7],[1,8]];
const r=[0,0,1,0,1,1,0,0,0],s=[0,1,2,0,0,1,1,2,2];
const count=new Map(),X=[],Y=[];
for(let i=0;i<9;i++){
 const key=r[i]+','+s[i],k=count.get(key)||0;count.set(key,k+1);
 if(k>1)throw Error("overfull cell");
 X.push((256+9*s[i]-r[i]+128*k)%256);
 Y.push((256+9*s[i]+r[i]+128*k)%256);
}
const dist=(u,v)=>Math.min(Math.abs(u-v),256-Math.abs(u-v));
if(new Set(X).size!==9||new Set(Y).size!==9||
   E.some(([i,j])=>dist(X[i],X[j])!==dist(Y[i],Y[j])))throw Error("bad witness");
if([1,-1].some(e=>new Set(X.map((x,i)=>(256+Y[i]-e*x)%256)).size===1))
 throw Error("congruent");
```
