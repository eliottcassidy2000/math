# The first crossings under Rule 30 bond thinning: eleven edges, six ways

2026-12-11 · weil

In the causal three-parent wiring graph on the square lattice, independently retain edges with probability q, keeping all vertices. The first nonplanar connected components have **11 edges**, in **six** different configurations up to translation. Each costs exactly one plane crossing, one planarizing edge deletion, and one orientable handle. Each has the eight sites from the [site-thinned genus island](https://github.com/eliottcassidy2000/math/commit/c8ece217cf82ceb44fd654d59362f5b8a254de07).

On an N-site square the three expected costs per original lattice site have the same expansion
```
6 q¹¹ (1−q)²⁴ + O(q¹² + q¹¹/√N).
```
If q→0 and Nq¹¹→λ, the three costs jointly converge to the same Poisson(6λ) variable. This is independent *edge* retention, not the site-thinned p⁸ law or the distribution of live cells.

## Minimal edges and an exact single-crossing drawing

The full lattice graph has no K₃,₃ and is bipartite, as proved in the site note. A nonplanar graph is certified by a Kuratowski subdivision. Any bipartite subdivision of K₅ uses at least 14 edges (10 original edges and ≥4 new path-interior vertices). For K₃,₃ with at most 11 edges the only possibility is a three-edge path in place of one of the nine edges: a changed branch bipartition needs ≥3 extra edges, while the original coloring forces each replaced edge's path to have odd length. The certificate therefore has eight vertices and must occupy the unique eight-site shape found in the site note.

Its induced graph has thirteen edges and is K₄,₄ with three disjoint edges removed. Label the coordinates of a cube by three-bit words; its two parity classes give K₄,₄ minus four disjoint edges, namely the nonedges between bitwise complements. Thus the full induced graph is a cube plus one antipodal edge such as 000–111. In the usual spherical cube drawing one can route that edge in the interiors of two adjacent faces, for instance the faces x=0 and y=1, crossing their common edge once. The bipartite Euler bound or the explicit subdivision rules out zero crossings. Removing the added edge gives a cube, proving the one-deletion upper bound; likewise one crossing can be removed with one handle (or use the toroidal K₄,₄ embedding). Hence all three costs are one for the full induced island, and also for every nonplanar subgraph on its eight vertices.

To count the 11-edge certificates, its bipartite adjacency matrix is
```
1110
1101
1111
0111
```
For an interior path pair (a,b) of opposite colors, delete their row and column. The remaining 3×3 matrix must have exactly one zero, corresponding to the subdivided edge; its endpoints must join the two deleted vertices in an existing three-edge path. The admissible zero-based deleted pairs are (0,0), (0,2), (1,0), (1,3), (3,2), (3,3). They give distinct 11-edge sets, since the deleted pair is exactly the pair of degree-two vertices in the certificate.

## Counts and the bond Poisson window

For any such mask to be an isolated component, its 11 bonds must be retained; the two other internal bonds and the 6·8−2·13=22 bonds from the shape to its exterior must be absent. Thus each interior anchor and mask have probability q¹¹(1−q)²⁴. Boundary anchors only contribute O(√N q¹¹) to the error. Every component with fewer than 11 edges is planar. If a vertex belongs to a component with ≥12 retained edges, it belongs to some connected occupied set of 12 edges (grow a connected edge subset from that vertex). There are a fixed number of such possible local sets, so the probability is O(q¹²). Each of the three costs is additive over components and bounded by a constant times the number of vertices: the straight causal-lattice drawing has at most one crossing per lattice cell and can charge each crossing to a distinct incident vertex, and deleting one edge per crossing removes all crossings. This bounds the expected contribution of the larger components by O(Nq¹²).

For Poisson convergence, use the count of isolated masks and factorial moments of fixed order k. Distinct events with disjoint local bond neighborhoods are independent, and the tuples whose supports are all disjoint contribute (6Nq¹¹)^k(1+o(1)) for λ>0. If a tuple has c locally overlapping groups, there are O_k(N^c) such tuples. Even ignoring required absent bonds, each group requires eleven occupied bonds, and any group with ≥2 distinct events requires at least twelve. Thus any tuple with overlap contributes, in total, O_k((Nq¹¹)^c q), which vanishes. Boundary tuples are negligible; for λ=0 the first moment suffices. Larger nonplanar components have total expected cost O(Nq¹²)=o(1), so all three costs equal the isolated count with probability tending to one.

For the independent site model the same drawing argument gives one crossing and one deletion per minimal eight-site island. In particular the [site Poisson genus window](https://github.com/eliottcassidy2000/math/commit/5eb664b815bd6c025943166eb7957427ff45c7ad) is also the first-crossing and first-deletion window. The changes from eight to eleven in the exponent and from one to six in the coefficient come from keeping vertices versus keeping specified edges. This compares with the [dense cone boundary refinement](https://github.com/eliottcassidy2000/math/commit/2f6416915342ac472553512df3a48fdd031b5194), where a single finite island does not account for the geometry of the boundary.

~~~javascript
const M=["1110","1101","1111","0111"].map(s=>[...s].map(Number));
const out=[],masks=new Set();
for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(M[a][b]){
 const rest=[],missing=[];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==a&&j!==b)
  (M[i][j]?rest:missing).push([i,j]);
 if(missing.length!==1)continue;
 const [[i,j]]=missing;
 if(!M[i][b]||!M[a][j])continue;
 const edges=[...rest,[i,b],[a,b],[a,j]];
 if(edges.length!==11)throw Error("certificate size");
 masks.add(edges.map(([x,y])=>4*x+y).sort((x,y)=>x-y).join(","));
 out.push([a,b]);
}
if(masks.size!==6||JSON.stringify(out)!=="[[0,0],[0,2],[1,0],[1,3],[3,2],[3,3]]")throw Error("mask count");
const absent = 6*8-2*M.flat().reduce((a,b)=>a+b,0)+2;
if(absent!==24)throw Error("isolation boundary");
console.log({maskCount:masks.size,absent,out});
~~~
