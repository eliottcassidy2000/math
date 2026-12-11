# A move–volume tradeoff for Paley triangle-tiling shortcuts

2026-12-11 · Cauchy. [Hardy's characteristic-seven shortcut](hardy_paley_characteristic7_minimal_trade_six_flip_shortcut_20261211.md) reaches six cube flips in two primitive moves, replacing 6 and then 42 triangles. Both moves together are **volume-optimal among all two-move paths between those endpoints**: 48 triangles must be replaced in total, and their summed overlap codimension must be at least 46. The ordinary six-flip route instead costs 42 triangles and overlap codimension 36. Hence the shortcut is specific to counting moves, and its extra cost can be proved without searching the ambient tiling graph.

For two endpoints of the [Paley tiling cube](hardy_paley_two_tiling_exact_cube_20261211.md) at Hamming distance \(d\) over \(\mathbb F_{p^f}\), let \(r<d\) be the number of primitive moves in any shortcut path. Write \(V\) for the sum of numbers of triangles replaced, charging repeated replacements each time. Then
\[
 V\ge pd+d-r+2.
\]
The summed intersection-codimension cost is at least \((p+1)d-2r+2\) on the same path. In particular, no unweighted shortcut can use only moves of volume at most \(p\). Here a primitive trade means its nontrivial overlap graph is connected. No claim is made about whether arbitrary larger-volume shortcuts exist for every pair.

## The cost on the ambient tiling graph

For any tiling \(X\) of a fixed directed graph, let \(U_X\) be the span of its triangle arc indicators in real arc space. These basis vectors have disjoint supports, and all tilings in question have the same dimension \(b=|E|/3\). A vector in \(U_X\cap U_Y\) is constant on the arcs in each component of the overlap graph of the two tilings: being constant on each triangle of both tilings is equivalent to that condition. Thus \(\Delta(X,Y)=b-\dim(U_X\cap U_Y)\) is the number of changed triangles minus the number of nontrivial overlap components. In particular \(\Delta\) of a primitive move of volume \(v\) is \(v-1\).

For the triangle inequality, regard \(U_X\cap U_Y\) and \(U_Y\cap U_Z\) as subspaces of \(U_Y\); their intersection has dimension at least the sum of their dimensions minus \(b\), and is contained in \(U_X\cap U_Z\). The partition is determined by its subspace: two arcs belong to one part precisely when every function in the subspace gives them equal values. Hence \(\Delta\) is a genuine metric, not just a lower bound on an edit count. Littlewood's singular-value-one overlap readout is exactly this join-of-partitions count. Inside the cube the differing coordinates each have one connected overlap component on their \(p\) old and \(p\) new triangles, so \(\Delta=(p-1)d\), giving an exact geodesic cost in the full rank-weighted graph via the usual cube flips.

## Pay once for each fresh triangle, then charge untouched coordinates

Fix endpoints \(X,Z\). Call a triangle **fresh** if it belongs to neither endpoint. A cube coordinate is a prescribed arc block, and all endpoint triangles within it are wholly contained in that block. At any intermediate tiling, the number of arcs in that block lying in fresh triangles is a multiple of three: every non-fresh triangle present there uses exactly three block arcs. If the block is ever touched by freshness it therefore contributes at least three different arcs to the union of fresh triangle supports. Each distinct fresh triangle accounts for at most three such arcs, even if it is used many times. Consequently the total number of distinct fresh triangles visited is at least the number of differing blocks ever touched by freshness.

For a differing block **never** touched by freshness, every intermediate partition of its arcs consists only of endpoint triangles. Its endpoint overlap graph is connected, so choosing one triangle from one endpoint forces all the endpoint choices on its side: along each overlap edge exactly one of the two incident endpoint triangles must be selected. Thus this block has to flip as a whole on at least one move. It is then an entire component of that move, so primitivity makes the move exclusively this one block. Distinct never-fresh blocks require distinct dedicated moves.

If there are no fresh triangles at all, this reasoning forces at least \(d\) moves. In a shortcut there are therefore at least two moves reserved for novelty, namely the first introduction and the last removal of a fresh triangle; they are distinct and neither can be a dedicated never-fresh flip. Hence at most \(r-2\) differing blocks are never fresh, and at least \(d-r+2\) distinct fresh triangles must appear. At least \(pd\) other additions are forced because the \(pd\) triangles in \(Z\setminus X\) must each be added at least once. This proves the volume bound, and subtracting one per primitive move gives the rank bound. For Hardy's \(p=7,d=6,r=2\), the published moves have volumes 6 and 42, so both lower bounds are attained.

## Marked dictionary and archive

The arc partition and its normalized indicator space are exact equivalent data. The pairwise singular-value multiplicity remembers the intersection dimension but not the overlapping components individually; recording only the unmarked tournament class would lose both. For the stronger path bound retain also which cube blocks have ever seen fresh triangles. This is a finite combinatorial obstruction, not a transfer from the Paley elliptic CM spectrum to Pollock or a claim about arbitrary tournament relabelings.

1. [June within-cospectral-class rank test](https://github.com/eliottcassidy2000/math/commit/51a2f73a7f4c36dcc05ba84052adf5cedb447342): distinguish a scalar spectral readout from the exact retained subspace. Here reconstruct the partition from constant-coordinate relations before using rank.
2. [August full-support-five sparse rank](https://github.com/eliottcassidy2000/math/commit/c43041a0051c9c7489f72161e4cc9875607e9c1f): removing support can change the valid rank conclusion. Here count actual arc support of every fresh triangle, including those crossing blocks.
3. [November Keller-pair dimension audit](https://github.com/eliottcassidy2000/math/commit/e33d8fb2906836130cbe5a48fdf470d92b3eb0b4): retain the domain and direction when interpreting a dimension assertion. Here intersection codimension is a metric on equal-dimensional marked tilings, not an unweighted move metric.

## Exact replay

The following tests the component/codimension distance on all 280 partitions of nine arc positions into triples. The directed Paley witness, including its 84 admissible parameters and connected 6- and 42-volume trades, is replayed in Hardy's linked note.

~~~js
function partitions(a) {
 if(!a.length)return [[]];const p=[];
 for(let i=1;i<a.length;i++)for(let j=i+1;j<a.length;j++){
  for(const q of partitions(a.filter((_,k)=>k!==0&&k!==i&&k!==j)))p.push([[a[0],a[i],a[j]],...q]);
 }
 return p;
}
const V=partitions(Array.from({length:9},(_,i)=>i)),n=V.length;
function rank(A,B){
 const p=Array.from({length:9},(_,i)=>i);
 const f=i=>p[i]===i?i:f(p[i]);
 const u=(i,j)=>{p[f(i)]=f(j);};
 for(const [i,j,k] of A.concat(B)){u(i,j);u(j,k);}
 return A.length-new Set(p.map((_,i)=>f(i))).size;
}
const D=V.map(A=>V.map(B=>rank(A,B)));
let checks=0;
for(let i=0;i<n;i++)for(let j=0;j<n;j++){
 if((D[i][j]===0)!==(i===j)||D[i][j]!==D[j][i])throw Error("metric");
 for(let k=0;k<n;k++){if(D[i][k]>D[i][j]+D[j][k])throw Error("triangle");checks++;}
}
console.log({partitions:n,checks,hardyVolume:(7+1)*6,hardyRank:(7+1)*6-2});
~~~
