# Exact crossed-anchor repair from regular rook subgraphs

The [grounded cut formulation](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md) gives exact distance-two repair of the fixed crossed-anchor bank. For higher distance it gives a sharp degree lower bound as soon as the hidden rook board has a connected vertex-transitive spanning graph of the requested degree.

Write r=k−d, s=m−d and N=rs>0 for the hidden cross signs. **If their rook graph contains a connected vertex-transitive d-regular spanning subgraph, the minimum number of extra mixed triangles for distance d, retaining the entire crossed-anchor bank, is ceil(d(N+1)/2).** No assumption of trustworthy raw anchor reports is made; the cited grounded cut equivalence uses the same total error bound on all the queries.

Examples:
- At d=3, any 2×s hidden board, s≥3, has the prism K2 square C_s. The exact repair costs 3s+2: at k=5 roots, m=6 leaves this is 11 extra triangles.
- At d=4, every hidden r×s board with r,s≥3 has C_r square C_s, so the repair costs 2(rs+1).
- More generally use the Cartesian product of connected circulants on the two axes, with degrees u and v summing to d. A cycle power gives each positive even degree at most the axis size minus one. On an even axis, add the antipodal matching to obtain an odd degree at least three; for an axis of size two use K2. This is a sufficient family, not a claim about every odd board or all remaining distance-three cases.

## The ground insertion

The cited cut equivalence says an extra query acts as either a rook edge, an edge to ground, or zero. Every vertex of a successful repair graph, including ground, must have degree at least d, so the cost is at least ceil(d(N+1)/2).

Take a connected vertex-transitive d-regular rook subgraph H. It is d-edge-connected. For completeness, choose a smallest shore A of a global minimum cut, with |A|≤N/2. Nonidentical translates of A are disjoint: if two intersect, their union is proper and submodularity forces the intersection to be another minimum shore, contrary to smallest size. The translates partition the vertices. Transitivity implies a common exterior degree b≥1 at each vertex of A, so its cut has size |A| b≥|A|−1+b≥d. Thus no cut is smaller than d.

Choose floor(d/2) distinct edges of H. Replace each chosen edge ij with i–ground and ground–j, using the **same ground** for every replacement. If d is odd, add one further incidence at ground. When a cut separates old vertices, each replacement contributes at least what its original edge contributed: opposite endpoints demand one crossing, endpoints on the side opposite ground demand two. If only ground is separated, the cut has size d. The new graph is therefore d-edge-connected and has exactly dN/2+ceil(d/2)=ceil(d(N+1)/2) edges. Each rook edge is a legal mixed triangle. At a hidden vertex, up to d parallel ground incidences can be realized by its distinct anchor-leaf triangles (there are d), and ground is only degree d overall. Thus the whole graph is representable by distinct extra physical queries.

In the wide-leaf setting other constructions change the base bank and can reach the smaller global lower bound, e.g. [moving paid reads into shared Hamilton cycles](https://github.com/eliottcassidy2000/math/blob/0e037df8e377fee8d4760f9eae89fe7827105c23/research/gauss-bsd-intermediate-mixed-bank-shared-hamilton-cycles.md). Here the original bank is fixed. The mechanism is an explicit cross-term repair on the [rooted K4 gauge](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), related to the [Bott mixing cut register](https://github.com/eliottcassidy2000/math/blob/main/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md). The repaired object is a finite switching bank, not the arithmetic height pairing or a global descent map.

## Exact replay of the grounded cut criterion

```js
function factor(n,d) {
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  const g=Math.min(b-a,n-b+a);
  if(g<=Math.floor(d/2)||(d%2&&g===n/2))E.push([a,b]);
 }return E;
}
function repair(r,s,u,v){
 const N=r*s,d=u+v,E=[];
 for(const [i,j] of factor(r,u))for(let b=0;b<s;b++)E.push([i*s+b,j*s+b]);
 for(const [i,j] of factor(s,v))for(let a=0;a<r;a++)E.push([a*s+i,a*s+j]);
 const out=E.slice(Math.floor(d/2));
 for(const [i,j] of E.slice(0,Math.floor(d/2)))out.push([i,N],[j,N]);
 if(d%2)out.push([0,N]);
 if(out.length!==Math.ceil(d*(N+1)/2))throw Error("count");
 let m=Infinity;for(let A=1;A<1<<N;A++){
  let z=0;for(const [i,j] of out)z+=((A>>i)^(A>>j))&1;m=Math.min(m,z);
 }if(m!==d)throw Error("cut");
 return [r,s,d,out.length,m];
}
const R=[[2,3,1,2],[2,5,1,2],[2,4,1,3],[3,3,2,2],[3,4,2,3],[4,4,3,3]].map(a=>repair(...a));
console.log(R);
```
